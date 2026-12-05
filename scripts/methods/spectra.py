"""Adapt the pinned peak algorithms to portable, typed acquisition records."""
from collections import defaultdict
from hashlib import sha256
from math import isfinite
from pathlib import Path
import sys

import numpy as np

from canonical import digest, stable_id

# The embedded release keeps its original absolute intra-package imports and file hashes.
V4 = Path(__file__).parent / "v4" / "scripts"
sys.path.insert(0, str(V4))
from candidate_methods import RAW_SETTINGS, SHAPE_SETTINGS, shape_pick
from candidate_comparison import PAIR_RT, GROUP_RT, paired_peaks
from extract_features import pick
from track_features import assign_groups


def finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and isfinite(value)


def window(value):
    return isinstance(value, (list, tuple)) and len(value) == 2 and all(map(finite, value)) and value[0] < value[1]


def detector(curve):
    return {"UV": "uv", "PDA": "uv", "MS": "ms_eic", "EIC": "ms_eic"}.get(str(curve.get("detector")).upper(), curve.get("detector"))


def polarity(curve):
    return {"+": "positive", "-": "negative", "ES+": "positive", "ES-": "negative"}.get(curve.get("polarity"), curve.get("polarity"))


def physical(curve):
    return {k: curve.get(k) for k in ("channel_id", "function_id", "detector", "polarity", "actual_wavelength_nm",
                                      "center_mz", "extraction_window_mz", "transition", "unit")}


def identifier(inj):
    return inj.get("stable_injection_id") or inj["injection_id"]


def base(inj):
    return {"injection_id": identifier(inj), "sample_id": inj.get("stable_sample_id") or inj.get("sample_id"),
            "injection_label": inj["injection_id"], "sample_label": inj.get("sample_id"), "role": inj.get("role"),
            "plate_id": inj.get("plate_id"), "well_id": inj.get("well_id"),
            "condition_id": inj.get("stable_condition_id") or inj.get("condition_id"),
            "conditions": inj.get("conditions", {})}


def integrate_override(p, curve, record):
    bounds = record["boundaries"]
    axis = curve["rt_min"]
    coords = curve["coordinates"]
    unit = bounds.get("unit")
    def location(side):
        v = bounds[side]
        if isinstance(v, dict):
            unit_, v = v.get("kind"), v.get("value")
        else:
            unit_ = unit
        if unit_ == curve["coordinate_kind"]:
            return coords.index(v)
        if unit_ in ("min","s"):
            if unit_=="s":
                v/=60.
            # Off-grid requests select the first/last actual samples inside the interval.
            return int(np.searchsorted(axis, v, side="left" if side == "left" else "right")) - int(side == "right")
        raise ValueError("boundary coordinate kind differs from source")
    lo, hi = location("left"), location("right")
    ap = coords.index(p["apex_coordinate"]["value"])
    if not 0 <= lo < ap < hi < len(axis):
        raise ValueError("boundary does not enclose the observed apex")
    y, t = np.asarray(curve["intensity"]), np.asarray(axis)
    anchors = bounds.get("baseline_anchors")
    if anchors is not None:
        ia, ib = (coords.index(a["value"]) for a in anchors if a["kind"] == curve["coordinate_kind"])
        if not ia <= lo or not hi <= ib:
            raise ValueError("baseline anchors must bracket the integration interval")
    else:
        ia, ib = lo, hi
    span = slice(lo, hi + 1)
    baseline = np.interp(t[span], t[[ia, ib]], y[[ia, ib]])
    net = y[span] - baseline
    area = float(np.sum((net[1:] + net[:-1]) * .5 * np.diff(t[span])))
    p.update(left_rt_min=float(t[lo]), right_rt_min=float(t[hi]), left_coordinate=coords[lo],
             right_coordinate=coords[hi], left_baseline=float(baseline[0]), right_baseline=float(baseline[-1]),
             area=area if area > 0 else None, boundary_override=record)


class Spectra:
    def __init__(self, sheet, intake, curves):
        self.samples = [i for i in intake["injections"] if i.get("selected", True)]
        self.curves = curves
        self.sheet = sheet
        self.errors = intake.get("read_errors", {})
        self.cache = {}
        self.audit = []
        self.used_overrides = set()
        self.curve_hashes = {}
        self.prior = {r["cache_key"]:r for r in intake.get("prior_peak_extraction",[]) if "coverage" in r and r.get("cache_key")}

    def data_key(self, inj, channel, c):
        key=(identifier(inj),channel)
        if key not in self.curve_hashes:
            h=sha256()
            for name, dtype in (("coordinates",">u8"),("rt_min",">f8"),("intensity",">f8")):
                block=np.asarray(c[name],dtype=dtype)
                h.update(len(block).to_bytes(8,"big"))
                h.update(block.tobytes())
            for n in c["coordinates"] if c.get("pda_spectra") else ():
                row=c["pda_spectra"].get(str(n))
                if row is None:
                    h.update(b"0")
                else:
                    h.update(b"1")
                    for axis in (row.get("wavelength_nm",c.get("pda_axis_nm",[])),row["intensity"]):
                        block=np.asarray(axis,dtype=">f8")
                        h.update(len(block).to_bytes(8,"big"))
                        h.update(block.tobytes())
            self.curve_hashes[key]=h.hexdigest()
        return self.curve_hashes[key]

    def curve(self, inj, channel):
        return self.curves.get(inj["injection_id"], {}).get(channel)

    def find(self, inj, channel, family="raw", target=None, registered=False):
        key = (inj["injection_id"], channel, family, target, registered)
        if key in self.cache:
            return self.cache[key]
        c = self.curve(inj, channel)
        result = ([], "not_acquired")
        if inj["injection_id"] in self.errors:
            result = ([], "extraction_failed")
        if c:
            try:
                if c.get("read_error") or inj["injection_id"] in self.errors:
                    raise ValueError(str(c.get("read_error") or self.errors[inj["injection_id"]]))
                overrides=[(i,r) for i,r in enumerate(self.sheet.get("boundary_overrides",[]))
                           if r["scope"].get("injection_id") in (identifier(inj),inj["injection_id"])
                           and r["scope"].get("channel_id")==channel and r["scope"].get("target_id",target)==target
                           and r["scope"].get("method_family",family)==family]
                cache_key=digest("peak-extraction-cache",{"injection_id":identifier(inj),"trace":physical(c),
                    "array_digest":self.data_key(inj,channel,c),"coordinate_kind":c["coordinate_kind"],"target_id":target,
                    "family":family,"registered":registered,"overrides":[r for i,r in overrides],
                    "parameters":SHAPE_SETTINGS if family=="shape" else RAW_SETTINGS})
                if cache_key in self.prior:
                    previous=self.prior[cache_key]
                    self.audit.append(previous)
                    for i,rec in overrides:
                        if any(p.get("boundary_override")==rec for p in previous["peaks"]):
                            self.used_overrides.add(i)
                    self.cache[key]=previous["peaks"],"available"
                    return self.cache[key]
                meta = {"channel_id": channel, "detector": "MS" if detector(c) == "ms_eic" else "UV",
                        "polarity": {"positive": "+", "negative": "-"}.get(polarity(c), "unknown"),
                        "index_kind": c["coordinate_kind"]}
                picker = shape_pick if family == "shape" else pick
                pda = None
                if c.get("pda_spectra"):
                    spectra = [c["pda_spectra"].get(str(i)) for i in c["coordinates"]]
                    if all(spectra):
                        ax = spectra[0].get("wavelength_nm",c.get("pda_axis_nm"))
                        if not ax or not all(s.get("wavelength_nm",c.get("pda_axis_nm")) == ax and len(s["intensity"]) == len(ax) for s in spectra):
                            raise ValueError("PDA spectrum grids differ within trace")
                        pda = (np.asarray(ax), np.asarray([s["intensity"] for s in spectra]))
                coverage, peaks = picker(meta, c["coordinates"], c["rt_min"], c["intensity"], pda,
                                         RAW_SETTINGS, ["registered"] if registered else ())
                for p in peaks:
                    coord = {"kind": c["coordinate_kind"], "value": p["apex_" + c["coordinate_kind"]]}
                    peak_id = stable_id("peak_id", {"injection_id": identifier(inj), "function_id": c["function_id"],
                                        "trace_definition": physical(c), "apex_coordinate": coord,
                                        "detector_method_family": family})
                    p.update(peak_id=peak_id, observation_id=peak_id, apex_coordinate=coord,
                             left_coordinate=p["left_" + c["coordinate_kind"]], right_coordinate=p["right_" + c["coordinate_kind"]])
                    for idx, rec in overrides:
                        scope = rec["scope"]
                        if scope.get("injection_id") not in (inj["injection_id"], identifier(inj)) or scope.get("channel_id") != channel:
                            continue
                        if scope.get("target_id", target) != target or scope.get("peak_id", peak_id) != peak_id:
                            continue
                        if scope.get("method_family", family) != family:
                            continue
                        bounds = rec["boundaries"]
                        left,right=bounds["left"],bounds["right"]
                        kind=bounds.get("unit")
                        if isinstance(left,dict) and isinstance(right,dict):
                            kind,left,right=left["kind"],left["value"],right["value"]
                        v=p["rt_min"]*(60 if kind=="s" else 1) if kind in ("min","s") else coord["value"]
                        if finite(left) and finite(right) and not left < v < right:
                            continue
                        integrate_override(p, c, rec)
                        self.used_overrides.add(idx)
                result = (peaks, "available")
                self.audit.append({"injection_id": identifier(inj), "channel_id": channel, "family": family,
                                   "target_id": target, "cache_key":cache_key,"coverage": coverage, "peaks": peaks})
            except (ValueError, TypeError, KeyError, IndexError, FloatingPointError) as exc:
                result = ([], "extraction_failed")
                self.audit.append({"injection_id": identifier(inj), "channel_id": channel, "family": family,
                                   "target_id": target, "reason": str(exc)})
        self.cache[key] = result
        return result

    def in_window(self, inj, channel, rt, **kwargs):
        peaks, state = self.find(inj, channel, **kwargs)
        return [p for p in peaks if rt[0] <= p["rt_min"] <= rt[1]], state

    def covered(self, inj, channel, rt):
        c = self.curve(inj, channel)
        return bool(c and not c.get("read_error") and inj["injection_id"] not in self.errors and len(c["rt_min"]) >= 3 and finite(c["rt_min"][0]) and finite(c["rt_min"][-1])
                    and c["rt_min"][0] <= rt[0] < rt[1] <= c["rt_min"][-1])

    def panel(self, inj, channel, role, peaks=(), limits=None):
        c = self.curve(inj, channel)
        if not c or c.get("read_error") or inj["injection_id"] in self.errors:
            return {"role": role, "label": channel or role, "x": [], "y": [], "status": "extraction_failed" if inj["injection_id"] in self.errors or (c and c.get("read_error")) else "not_acquired", "peaks": []}
        return {"role": role, "label": channel, "x": c["rt_min"], "y": c["intensity"],
                "x_unit": "min", "y_unit": c.get("unit"), "peaks": list(peaks), "x_limits": limits,
                "function_id": c["function_id"], "trace_definition": physical(c), "status": "available"}

    def spectrum(self, inj, channel, role, peak, kind):
        c = self.curve(inj, channel) or {}
        value = c.get(kind,{}).get(str(peak["apex_coordinate"]["value"])) if peak else None
        if not value:
            return {"role":role,"label":channel or role,"x":[],"y":[],"status":"not_acquired","peaks":[]}
        return {"role":role,"label":channel,"x":value.get("mz",value.get("wavelength_nm",c.get("pda_axis_nm"))),"y":value["intensity"],
                "x_unit":"nm" if kind=="pda_spectra" else "m/z","y_unit":c.get("unit"),"peaks":[],
                "apex_coordinate":peak["apex_coordinate"],"rt_min":peak["rt_min"],"status":"available"}


def evidence(out, task, inj, panel_role, panels, details, subjects=()):
    ids = sorted(set([identifier(inj), *subjects]))
    eid = stable_id("evidence_id", {"task_id": task, "sorted_subject_ids": ids, "panel_role": panel_role,
                                 "stable_component_key": sorted({p["label"] for p in panels})})
    out["evidence"].append({"evidence_id": eid, "task_id": task, "injection_id": identifier(inj),
                            "title": str(inj["injection_id"]), "panel_role": panel_role, "subjects": ids,
                            "panels": panels, "details": details, "status": details.get("status"), "reason": details.get("reason")})
    return eid


def conclusion(out, task, section, kind, values, zh, en, refs=()):
    out["conclusions"].append({"task_id": task, "section": section, "kind": kind, "values": values,
                               "zh": zh, "en": en, "evidence_ids": sorted(set(refs))})
