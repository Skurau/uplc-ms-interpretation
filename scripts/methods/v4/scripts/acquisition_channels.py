"""Select reproducible screening channels from the registered acquisition."""
import csv
import json
import math
import re
from pathlib import Path

import numpy as np

from batch_sources import dac_source
from extract_features import profile_scans
from extraction_targets import analytical_targets
from mass_scope import representative_scope


PDA_PANEL_NM = (210, 220, 254, 270, 280, 300, 320, 360)
MS_PANEL_SIZE = 3


def native_candidate_plan(batch, sample):
    """Only ask DAC for nominal product/standard windows registered for this injection."""
    masses = {sign: registered_ions(batch, sample, sign) for sign in ("+", "-")}
    explicit = sample.get("functions", batch.get("functions"))
    return {"masses": masses, "functions": explicit,
            "mass_resolution": sample.get("mass_resolution", batch.get("mass_resolution"))}


def registered_ions(batch, sample, polarity):
    targets = list(batch.get("targets", []))
    reaction = batch.get("reactions", {}).get(sample.get("reaction_id"), {})
    targets.extend(reaction.get(k) for k in ("product", "internal_standard"))
    masses = set()
    for target in targets:
        if not isinstance(target, dict) or target.get("nominal_mz") is None:
            continue
        if target.get("method_id") not in (None, sample.get("method_id")):
            continue
        if target.get("injection_id") not in (None, sample.get("injection_id")) or target.get("sample_id") not in (None, sample.get("sample_id")):
            continue
        if "product_mz" in target or "precursor_mz" in target:
            continue
        if target.get("reaction_id") not in (None, sample.get("reaction_id")):
            continue
        if target.get("polarity") not in (None, polarity):
            continue
        mass = float(target["nominal_mz"])
        if not math.isfinite(mass) or not mass.is_integer() or not 1 <= mass <= 100000:
            raise ValueError("registered nominal_mz must be a positive integer <= 100000")
        masses.add(int(mass))
    masses.update(math.floor(t["mz"] + .5) for t in analytical_targets(batch, sample)
                  if t["polarity"] == polarity and "mz" in t and .5 <= t["mz"] < 100000.5)
    return sorted(masses)


def representative_ions(scans):
    """Only bins sampled at least twice can have an observed intensity range."""
    low, high = {}, {}
    for axis, signal in scans:
        bins = np.floor(axis.astype(float) + .5).astype(int)
        if not len(bins) or bins.min() < 0 or bins.max() > 100000:
            raise ValueError("invalid nominal mass axis")
        unique = np.unique(bins)
        total = np.bincount(bins, weights=signal)
        for mass in unique:
            value = total[mass]
            low[mass] = min(low.get(mass, value), value)
            high[mass] = max(high.get(mass, value), value)
    eligible = [m for m in low if m >= 1 and high[m] > low[m]]
    return sorted(int(m) for m in sorted(eligible, key=lambda m: (-(high[m] - low[m]), m))[:MS_PANEL_SIZE])


def auto_functions(metadata: Path, profile: Path | None, batch, sample, *, search_scopes=None):
    explicit = sample.get("functions", batch.get("functions"))
    if profile is None:
        doc = json.loads(Path(metadata).read_text(encoding="utf-8-sig"))
        if doc.get("format") == "waters-dac-candidate-eic-v1":
            # The reader has already intersected the registered masses with the acquired
            # scan ranges and explicit plan. Preserve directed SIR/MRM channel selection.
            specs = dac_source(doc)["functions"]
            if explicit is not None:
                selection = {spec["function"]: spec for spec in explicit}
                specs = [selection[s["function"]] if "channel_indices" in s else s
                         for s in specs if s["function"] in selection]
            return specs, doc["limitations"]
    if explicit is not None:
        if search_scopes is not None:
            search_scopes.extend(f["search_scope"] for f in explicit if f.get("search_scope"))
        return explicit, []
    if profile is None:
        source = dac_source(doc)
        return (source["functions"] if source else []), ["Only numeric channels in the supplied export were screened."]
    doc = json.loads(Path(metadata).read_text(encoding="utf-8-sig"))
    profile = Path(profile)
    sidecar = profile.with_suffix(profile.suffix + ".csv")
    flags = {}
    if sidecar.is_file():
        with sidecar.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream):
                flags.setdefault(int(row["function"]), {})[int(row["scan"])] = int(row["continuum"])
    metadata_by_fn = {int(fn["function"]): fn for fn in doc["functions"]}
    resolution = sample.get("mass_resolution", batch.get("mass_resolution", doc.get("mass_resolution")))
    instrument = str(doc.get("instrument") or doc.get("instrument_model") or "")
    low_resolution = (str(resolution).lower() in {"unit", "nominal", "low"} or
                      bool(re.search(r"\b(SQD[ -]?2|SQ Detector 2|ACQUITY QDa)\b", instrument, re.I)))
    uv_axes, ms_scans, requested, mz_ranges = {}, {}, {}, {}
    reasons = []
    targeted = []
    representative = sample.get("representative_ions_confirmed", batch.get("representative_ions_confirmed")) is True
    for f, fn in metadata_by_fn.items():
        typ = fn["type"].casefold()
        if typ in {"sir", "mrm"} and fn.get("chromatogram_channels"):
            from targeted_channels import targeted_spec
            targeted.append(targeted_spec(fn))
            reasons.append(f"F{f}: {fn['chromatogram_channels']} acquired {typ.upper()} chromatogram channels.")
        elif typ == "diode array":
            uv_axes[f] = None
        elif typ == "scan":
            polarity = fn.get("polarity", "unknown")
            registered = registered_ions(batch, sample, polarity)
            status = flags.get(f, {})
            verified = fn["scans"] > 0 and set(status) == set(range(1, fn["scans"] + 1)) and all(v == 1 for v in status.values())
            if verified and (registered or representative and low_resolution):
                requested[f] = registered
                ms_scans[f] = []
            else:
                reasons.append(f"F{f}: no eligible, declared nominal search for this acquisition.")
                if representative and search_scopes is not None:
                    search_scopes.append(representative_scope(f, None, []))
        else:
            reasons.append(f"F{f}: {fn['type']} has no automatic full-scan screening rule.")
    for f, scan, rt, axis, signal in profile_scans(profile, doc, set(uv_axes) | set(ms_scans)):
        if f in uv_axes:
            if uv_axes[f] is None:
                uv_axes[f] = axis
        else:
            if len(axis):
                low, high = mz_ranges.get(f, (math.inf, -math.inf))
                mz_ranges[f] = min(low, float(axis[0])), max(high, float(axis[-1]))
            if representative and low_resolution:
                ms_scans[f].append((axis, signal))
    chosen = targeted
    for f, axis in uv_axes.items():
        if axis is None or len(axis) == 0:
            reasons.append(f"F{f}: empty PDA acquisition axis.")
            continue
        lo, hi = float(axis[0]), float(axis[-1])
        wavelengths = sorted({max(lo, min(hi, nm)) for nm in PDA_PANEL_NM if lo - .5 <= nm <= hi + .5})
        if not wavelengths:
            wavelengths = [float(axis[len(axis) // 2])]
        chosen.append({"function": f, "detector": "UV", "wavelengths_nm": wavelengths,
                       "intensity_unit": metadata_by_fn[f].get("intensity_unit") or "native DAC PDA response"})
        reasons.append(f"F{f}: representative PDA panel {wavelengths} nm within acquired {lo:g}..{hi:g} nm.")
    for f, scans in ms_scans.items():
        panel = representative_ions(scans)
        masses = sorted(set(requested[f]) | set(panel))
        span = mz_ranges.get(f)
        panel_scope = None
        if representative and low_resolution:
            panel_scope = representative_scope(f, span, masses)
            panel_scope.update(representative_mz=panel, registered_mz=requested[f])
            if search_scopes is not None:
                search_scopes.append(panel_scope)
        if masses:
            fn = metadata_by_fn[f]
            polarity = fn.get("polarity")
            chosen.append({"function": f, "detector": "MS", "polarity": polarity if polarity in {"+", "-"} else "unknown",
                           "masses": masses, "intensity_unit": fn.get("intensity_unit") or "native DAC MS intensity"})
            if panel_scope:
                chosen[-1]["search_scope"] = panel_scope
        observed_range = f" Acquired m/z {span[0]:g}..{span[1]:g}." if span else ""
        if not panel_scope:
            reasons.append(f"F{f}: registered nominal ions {requested[f]}." + observed_range)
        else:
            reasons.append(f"F{f}: per-injection representative nominal ions {panel}, up to {MS_PANEL_SIZE} by "
                           f"descending between-scan intensity range, ties by lower m/z. Registered ions: {requested[f]}. "
                           "Only their union was peak-screened." + observed_range)
    return sorted(chosen, key=lambda item: item["function"]), reasons
