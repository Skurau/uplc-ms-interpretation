"""Extract independent chromatographic observations from numeric DAC exports or trace CSV."""
import argparse
import csv
import hashlib
import json
import math
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import scipy
from scipy.signal import find_peaks
from extraction_targets import analytical_targets, matching_targets
from targeted_channels import same_mass


def file_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def number(value):
    value = float(value)
    if not math.isfinite(value):
        raise ValueError("non-finite numeric input")
    return value


def interval(values):
    low, high = map(number, values)
    if low >= high:
        raise ValueError(f"invalid interval {values}")
    return low, high


def traces_csv(path):
    data = defaultdict(list)
    attributes = {}
    errors = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for line, row in enumerate(csv.DictReader(stream), start=2):
            channel = (row.get("channel_id") or "").strip()
            if not channel:
                raise ValueError(f"missing channel_id on CSV row {line}")
            if channel in errors:
                continue
            detector = (row.get("detector") or "").strip().upper()
            meta = {"channel_id": channel, "detector": detector, "index_kind": "scan" if row.get("scan") else "point_index",
                    "timebase": row.get("timebase") or channel, "source_type": "exported_trace",
                    "intensity_unit": (row.get("intensity_unit") or "").strip() or None}
            try:
                if detector == "MS":
                    meta["polarity"] = (row.get("polarity") or "unknown").strip()
                    acquisition = (row.get("acquisition_type") or "").strip().upper()
                    transition = any((row.get(k) or "").strip() for k in ("precursor_mz", "product_mz"))
                    if acquisition == "MRM" or transition:
                        if acquisition not in ("", "MRM"):
                            raise ValueError("transition coordinates conflict with acquisition_type")
                        meta["acquisition_type"] = "MRM"
                        q1, q3 = (number(row[k]) for k in ("precursor_mz", "product_mz"))
                        if min(q1, q3) <= 0 or (row.get("mz") and not same_mass(number(row["mz"]), q1)):
                            raise ValueError("invalid or conflicting MRM coordinates")
                        meta.update(precursor_mz=q1, product_mz=q3, mz=q1)
                    else:
                        meta["mz"] = number(row["mz"])
                        if acquisition == "SIR":
                            if meta["mz"] <= 0:
                                raise ValueError("invalid SIR mass")
                            meta["acquisition_type"] = acquisition
                elif detector == "UV":
                    meta["wavelength_nm"] = number(row["wavelength_nm"])
                else:
                    raise ValueError(f"unsupported detector {detector}")
                if attributes.setdefault(channel, meta) != meta:
                    raise ValueError(f"inconsistent channel metadata: {channel}")
                scan = int(row["scan"]) if row.get("scan") else len(data[channel]) + 1
                data[channel].append((scan, number(row["rt_min"]), number(row["intensity"])))
            except (KeyError, TypeError, ValueError) as error:
                attributes.setdefault(channel, meta)
                errors[channel] = f"CSV row {line}: {error}"
    for channel, meta in attributes.items():
        if channel in errors:
            yield {**meta, "error": errors[channel]}, None, None, None, None
        else:
            scans, times, values = zip(*data[channel])
            yield meta, scans, times, values, None


def profile_scans(path, manifest, selected):
    counts = Counter()
    declared = {int(entry["function"]): int(entry["scans"]) for entry in manifest["functions"]
                if not entry.get("chromatogram_channels")}
    with path.open("rb") as stream:
        while header := stream.read(16):
            if len(header) != 16:
                raise ValueError("truncated DAC scan header")
            fn, scan, rt, size = struct.unpack("<iifi", header)
            if fn not in declared or size < 0 or size > 10_000_000:
                raise ValueError("invalid function or axis length in DAC profile")
            raw = stream.read(size * 8)
            if len(raw) != size * 8:
                raise ValueError("truncated DAC scan")
            counts[fn] += 1
            if fn in selected:
                xy = np.frombuffer(raw, dtype="<f4").reshape(2, size)
                if not np.isfinite(xy).all() or not math.isfinite(rt):
                    raise ValueError(f"non-finite scan {fn}/{scan}")
                yield fn, scan, rt, xy[0], xy[1]
    if counts != declared:
        raise ValueError(f"DAC scan counts differ from manifest: {dict(counts)} / {declared}")


def channel_meta(fn, detector, value, polarity, source, unit):
    # Use the same scalar type during extraction and after a scientific JSON replay.
    value = float(value)
    numeric_label = str(value).removesuffix(".0")
    label = f"F{fn}:{detector}:{numeric_label}"
    if unit is not None and not isinstance(unit, str):
        raise ValueError(f"invalid intensity_unit in F{fn}")
    meta = {"detector": detector, "timebase": f"F{fn}:{detector}", "source_type": source,
            "intensity_unit": (unit or "").strip() or None}
    if detector == "MS":
        meta.update(mz=value, polarity=polarity)
        label += f":{polarity}"
    else:
        meta["wavelength_nm"] = value
    return {**meta, "channel_id": label}


def dac_traces(path, profile, specs):
    document = json.loads(path.read_text(encoding="utf-8-sig"))
    kinds = {int(f["function"]): f["type"].casefold() for f in document["functions"]}
    requested = {int(spec["function"]): spec for spec in specs}
    if not requested or len(requested) != len(specs):
        raise ValueError("declare each selected DAC function once")
    settings = {}
    from targeted_channels import targeted_traces
    functions = {int(f["function"]): f for f in document["functions"]}
    scan_metadata = profile.with_suffix(profile.suffix + ".csv") if profile else None
    profile_flags = defaultdict(dict)
    if scan_metadata and scan_metadata.is_file():
        with scan_metadata.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream):
                profile_flags[int(row["function"])][int(row["scan"])] = int(row["continuum"])
    for fn, spec in requested.items():
        if kinds.get(fn) in {"sir", "mrm"} and functions[fn].get("chromatogram_channels"):
            yield from targeted_traces(functions[fn], document["curves"], spec)
            continue
        if kinds.get(fn) == "sir" and profile is not None:
            raise ValueError(f"Missing acquired SIR chromatograms at F{fn}")
        detector = spec["detector"]
        if (detector == "UV" and kinds.get(fn) != "diode array" or
                detector == "MS" and kinds.get(fn) not in {"scan", "sir"} or
                detector not in {"MS", "UV"}):
            raise ValueError(f"detector/function mismatch for F{fn}: {detector}/{kinds.get(fn)}")
        key = "masses" if detector == "MS" else "wavelengths_nm"
        values = list(map(number, spec.get(key, [])))
        if "discover_nominal" in spec:
            if detector != "MS" or kinds[fn] != "scan" or profile is None:
                raise ValueError("nominal discovery requires an MS full-scan binary")
            lo, hi = map(number, spec["discover_nominal"])
            if lo != int(lo) or hi != int(hi) or not 1 <= lo <= hi <= 100000:
                raise ValueError("invalid nominal MS discovery range")
            values = sorted(set(values).union(range(int(lo), int(hi) + 1)))
        if (not values or len(values) != len(set(values)) or
                detector == "MS" and profile is not None and any(not 0 < v <= 100000 or v != int(v) for v in values)):
            raise ValueError(f"invalid channel list in F{fn}")
        polarity = spec.get("polarity")
        if detector == "MS":
            if polarity not in {"+", "-", "unknown"}:
                raise ValueError(f"specify the acquired polarity for F{fn}")
            measured = functions[fn].get("polarity")
            if measured in {"+", "-"}:
                if polarity in {"+", "-"} and polarity != measured:
                    raise ValueError(f"Polarity mismatch at F{fn}: declared {polarity}, acquired {measured}")
                polarity = measured
        if profile and detector == "MS" and not profile_flags.get(fn) and spec.get("representation") != "profile":
            raise ValueError(f"verify profile acquisition for F{fn} from DAC metadata or declare representation=profile")
        settings[fn] = (detector, np.array(values), polarity)

    if profile is None:
        for fn, (kind, channels, polarity) in settings.items():
            curves = defaultdict(list)
            for curve in document["curves"]:
                if curve["function"] == fn:
                    try:
                        coordinate = number(curve["channel"])
                    except (TypeError, ValueError):
                        continue  # Named vendor traces such as TIC are not mass/wavelength coordinates.
                    curves[coordinate].append(curve)
            for value in channels:
                meta = channel_meta(fn, kind, value, polarity, "exported_trace", requested[fn].get("intensity_unit"))
                matches = curves[value]
                if len(matches) != 1:
                    yield {**meta, "error": f"{len(matches)} exported traces match {meta['channel_id']}"}, None, None, None, None
                    continue
                curve = matches[0]
                if not isinstance(curve.get("times"), list) or not isinstance(curve.get("signal"), list):
                    yield {**meta, "error": "missing numeric times or signal"}, None, None, None, None
                    continue
                has_scans = curve.get("scans") is not None
                meta["index_kind"] = "scan" if has_scans else "point_index"
                indices = curve["scans"] if has_scans else range(1, len(curve["times"]) + 1)
                yield meta, indices, curve["times"], curve["signal"], None
        return

    rows = defaultdict(list)
    uv_axes = {}
    for fn, scan, rt, axis, signal in profile_scans(profile, document, settings):
        kind, values, _ = settings[fn]
        if len(axis) == 0 or np.any(np.diff(axis) < 0):
            raise ValueError(f"empty or unordered axis at F{fn}/{scan}")
        if kind == "UV":
            if fn not in uv_axes:
                uv_axes[fn] = axis.copy()
            elif not np.array_equal(uv_axes[fn], axis):
                raise ValueError("varying PDA axis requires a resampled numeric export")
            trace = signal
        else:
            # This is a nominal-mass profile adapter, not an HRMS peak picker.
            if fn in profile_flags and profile_flags[fn].get(scan) != 1:
                raise ValueError(f"centroid or unverified scan at F{fn}/{scan}")
            bins = np.floor(axis.astype(float) + .5).astype(int)
            if bins[0] < 0 or bins[-1] > 100000:
                raise ValueError("mass axis outside nominal reader range")
            masses = values.astype(int)
            first = np.searchsorted(bins, masses)
            present = (first < len(bins)) & (bins[np.minimum(first, len(bins)-1)] == masses)
            trace = np.bincount(bins, weights=signal, minlength=int(values.max()) + 1)[masses]
            trace[~present] = np.nan
        rows[fn].append((scan, rt, trace))
    for fn, (kind, values, polarity) in settings.items():
        scans, times, signals = zip(*rows[fn])
        matrix = np.asarray(signals)
        actual_uv = defaultdict(list)
        if kind == "UV":
            axis = uv_axes[fn].astype(float)
            for value in values:
                if axis[0] <= value <= axis[-1]:
                    actual_uv[int(np.argmin(np.abs(axis - value)))].append(value)
        for i, value in enumerate(values):
            meta = channel_meta(fn, kind, value, polarity, "full_scan_nominal" if kind == "MS" else "full_pda",
                                requested[fn].get("intensity_unit"))
            meta["index_kind"] = "scan"
            if kind == "UV":
                if not axis[0] <= value <= axis[-1]:
                    yield {**meta, "error": "wavelength outside acquired axis"}, None, None, None, None
                    continue
                i = int(np.argmin(np.abs(axis - value)))
                requests = sorted(actual_uv[i], key=lambda v: (abs(v - axis[i]), v))
                if value != requests[0]:
                    continue
                if len(requests) > 1:
                    meta["channel_aliases"] = [channel_meta(fn, kind, v, polarity, "full_pda", None)["channel_id"]
                                               for v in requests[1:]]
                meta["wavelength_nm"] = float(axis[i])
                yield meta, scans, times, matrix[:, i], (axis, matrix)
                continue
            trace = matrix[:, i]
            present = np.isfinite(trace)
            if present.all():
                yield meta, scans, times, trace, None
                continue
            boundaries = [0, *(np.flatnonzero(np.diff(present)) + 1), len(trace)]
            for start, end in zip(boundaries, boundaries[1:]):
                segment = {**meta, "trace_segment": int(start) + 1}
                if not present[start] or end - start < 3:
                    status = "channel_not_sampled" if not present[start] else "insufficient_points"
                    yield {**segment, "rt_min": times[start], "rt_max": times[end-1], "status": status,
                           "error": status}, None, None, None, None
                else:
                    yield segment, scans[start:end], times[start:end], trace[start:end], None


def trace_arrays(meta, scans, times, signal):
    y, t, scans = (np.asarray(values, dtype=float) for values in (signal, times, scans))
    if (any(v.ndim != 1 for v in (y, t, scans)) or len(y) != len(t) or len(scans) != len(t) or len(t) < 3
            or not np.isfinite(t).all() or not np.isfinite(y).all() or not np.isfinite(scans).all()
            or np.any(scans != np.floor(scans)) or np.any(scans < 0) or np.any(scans >= 2 ** 53) or
            (np.diff(t) <= 0).any() or (np.diff(scans) <= 0).any()):
        raise ValueError(f"invalid samples in {meta['channel_id']}")
    if meta["detector"] == "MS" and meta["polarity"] not in {"+", "-", "unknown"}:
        raise ValueError("invalid polarity")
    return y, t, scans


def pick(meta, scans, times, signal, pda, params, registered=()):
    y, t, scans = trace_arrays(meta, scans, times, signal)
    diff = np.diff(y)
    noise = float(1.4826 * np.median(np.abs(diff - np.median(diff))) / np.sqrt(2))
    terms = {"noise": float(params["noise_multiplier"] * noise)}
    if not registered:
        terms.update(absolute=params["min_prominence"], relative=float(params["relative_prominence"] * np.ptp(y)))
    threshold = max(terms.values())
    peaks, props = find_peaks(y, prominence=threshold, width=params["min_width_scans"])
    coverage = {**meta, "rt_min": float(t[0]), "rt_max": float(t[-1]), "status": "acquired",
                "scan_count": len(t), "noise": noise, "prominence_threshold": float(threshold),
                "threshold_terms": terms}
    observations = []
    for j, p in enumerate(peaks):
        # Limit by the nearest adjacent detected apex, then take the local valley.
        radius = params["max_half_width_min"]
        rounding = 2 * max(math.ulp(t[p]), math.ulp(radius))
        lo = max(props["left_bases"][j], np.searchsorted(t, t[p] - radius - rounding))
        hi = min(props["right_bases"][j], np.searchsorted(t, t[p] + radius + rounding, side="right") - 1)
        if j:
            lo = max(lo, peaks[j - 1])
        if j + 1 < len(peaks):
            hi = min(hi, peaks[j + 1])
        left = int(lo + np.argmin(y[lo:p + 1]))
        right = int(p + np.argmin(y[p:hi + 1]))
        area = None
        if left < p < right:
            sl = slice(left, right + 1)
            net = y[sl] - np.interp(t[sl], t[[left, right]], y[[left, right]])
            integral = float(np.sum((net[:-1] + net[1:]) * .5 * np.diff(t[sl])))
            if integral > 0:
                area = integral
        index_kind = meta["index_kind"]
        ob = {**meta, "rt_min": float(t[p]), "apex_" + index_kind: int(scans[p]),
              "left_" + index_kind: int(scans[left]), "right_" + index_kind: int(scans[right]),
              "left_rt_min": float(t[left]), "right_rt_min": float(t[right]),
              "left_baseline": float(y[left]), "right_baseline": float(y[right]),
              "peak_intensity": float(y[p]), "prominence": float(props["prominences"][j]),
              "width_scans": float(props["widths"][j]), "area": area, "status": "detected",
              "area_status": "provisional_region_area" if area is not None else "unquantifiable",
              "area_flags": []}
        for adjacent, valley in [(j - 1, left), (j + 1, right)]:
            if not 0 <= adjacent < len(peaks):
                continue
            neighbor = peaks[adjacent]
            outer_lo = props["left_bases"][min(j, adjacent)]
            outer_hi = props["right_bases"][max(j, adjacent)]
            reference_floor = max(y[outer_lo], y[outer_hi])
            height = min(y[p], y[neighbor]) - reference_floor
            a, b = sorted((p, neighbor))
            if (height > 0 and t[b] - t[a] <= 2 * params["max_half_width_min"]
                    and y[valley] <= np.min(y[a:b + 1]) and (y[valley] - reference_floor) > .2 * height):
                ob["area_flags"].append("neighboring_peaks_unresolved")
                if area is not None:
                    ob["area_status"] = "unresolved_region_area"
                break
        if pda is not None and left < p < right:
            axis, matrix = pda
            fraction = (t[p] - t[left]) / (t[right] - t[left])
            baseline = (1 - fraction) * matrix[left] + fraction * matrix[right]
            ob["uv_spectrum"] = {"wavelength_nm": axis.tolist(), "intensity": (matrix[p] - baseline).tolist()}
        observations.append(ob)
    return coverage, observations


def link(observations, specs):
    by_injection = defaultdict(list)
    for o in observations:
        by_injection[o["injection_id"]].append(o)
    calibrations, edges = [], []
    used = set()
    for spec in specs:
        ref = by_injection[spec["injection_id"]]
        anchors = []
        for kind in ("uv", "ms"):
            lo, hi = interval(spec[kind + "_window_min"])
            anchors.append([o for o in ref if spec[kind + "_channel_id"] in (o["channel_id"], *o.get("channel_aliases", []))
                            and o["detector"] == kind.upper() and lo <= o["rt_min"] <= hi])
        result = {**spec, "anchor_candidates": [[o["observation_id"] for o in group] for group in anchors]}
        tolerance = number(spec["tolerance_min"])
        if tolerance <= 0:
            raise ValueError("association tolerance must be positive")
        if any(len(group) != 1 for group in anchors):
            calibrations.append({**result, "status": "unresolved_reference"})
            continue
        uv, ms = (group[0] for group in anchors)
        delay = ms["rt_min"] - uv["rt_min"]
        families = (uv["method_id"], uv["timebase"], ms["timebase"], ms["polarity"])
        if families in used:
            raise ValueError("multiple reference shifts for the same method and timebases")
        used.add(families)
        calibrations.append({**result, "status": "measured", "delay_min": delay})
        for members in by_injection.values():
            if members[0]["method_id"] != uv["method_id"]:
                continue
            ions = sorted((o for o in members if o["detector"] == "MS" and o["timebase"] == ms["timebase"]
                           and o["polarity"] == ms["polarity"]), key=lambda o: o["rt_min"])
            ion_times = np.array([o["rt_min"] for o in ions])
            batch = []
            for u in members:
                if u["detector"] != "UV" or u["timebase"] != uv["timebase"]:
                    continue
                predicted = u["rt_min"] + delay
                rounding = 4 * max(math.ulp(predicted), math.ulp(tolerance), math.ulp(uv["rt_min"]), math.ulp(ms["rt_min"]))
                start = np.searchsorted(ion_times, predicted - tolerance - rounding)
                end = np.searchsorted(ion_times, predicted + tolerance + rounding, side="right")
                for ion in ions[start:end]:
                    batch.append({"uv_observation_id": u["observation_id"], "ms_observation_id": ion["observation_id"],
                                  "uv_channel_id": u["channel_id"], "residual_min": ion["rt_min"] - predicted,
                                  "calibration_reference": spec["injection_id"]})
            uv_counts = Counter(e["uv_observation_id"] for e in batch)
            ms_counts = Counter((e["ms_observation_id"], e["uv_channel_id"]) for e in batch)
            for edge in batch:
                ambiguous = uv_counts[edge["uv_observation_id"]] > 1 or ms_counts[(edge["ms_observation_id"], edge["uv_channel_id"])] > 1
                edges.append({**edge, "status": "ambiguous" if ambiguous else "time_compatible"})
    return calibrations, edges


def extract_injection(entry, plan, root, numeric_hashes, *, picker=pick):
    result = {"inputs": [], "coverage": [], "observations": [], "channel_failures": []}
    sample, method = entry["injection_id"], entry["method_id"]
    if not isinstance(method, str) or not method.strip():
        raise ValueError("missing method ID")
    input_path = entry.get("path") or entry.get("data_file")
    if not input_path:
        raise ValueError("missing numeric export path or data_file")
    path = (root / input_path).resolve()
    context = {"injection_id": sample, "method_id": method}
    source = {**context, "path": str(path), "sha256": numeric_hashes.get(path) or file_hash(path)}
    input_format = entry.get("format", plan.get("format"))
    if input_format == "dac":
        profile = (root / entry["profile"]).resolve() if entry.get("profile") else None
        if profile:
            source.update(profile=str(profile), profile_sha256=numeric_hashes[profile])
            sidecar = profile.with_suffix(profile.suffix + ".csv")
            if sidecar.is_file():
                source.update(scan_metadata=str(sidecar), scan_metadata_sha256=file_hash(sidecar))
        source["functions"] = entry.get("functions", plan.get("functions", []))
        if (not source["functions"] and profile is None and
                json.loads(path.read_text(encoding="utf-8-sig")).get("format") == "waters-dac-candidate-eic-v1"):
            # A completed vendor read may find no acquired function/window for this injection.
            # The candidate comparison records missing-channel evidence separately for each target.
            result["inputs"].append(source)
            return result
        traces = dac_traces(path, profile, source["functions"])
    elif input_format == "trace_csv":
        traces = traces_csv(path)
    else:
        raise ValueError(f"unknown numeric export format: {input_format}")
    result["inputs"].append(source)
    if input_format == "dac" and not source["functions"] and not profile:
        # The native reader can verify the acquisition while finding no registered window.
        # Retain it for the candidate comparator's missing-channel or reference status.
        if json.loads(path.read_text(encoding="utf-8-sig")).get("format") == "waters-dac-candidate-eic-v1":
            return result
    targets = analytical_targets(plan, entry)
    seen = set()
    for meta, scans, times, values, pda in traces:
        if meta["channel_id"] in seen and "trace_segment" not in meta:
            raise ValueError("duplicated channel in injection")
        seen.add(meta["channel_id"])
        registered = matching_targets(meta, targets)
        basis = {"threshold_basis": "registered_ion_noise_only" if registered else "max_absolute_noise_relative",
                 "registered_targets": registered}
        uncomputed = {**basis, "prominence_threshold": None, "threshold_terms": None, "noise": None}
        if "error" in meta:
            result["channel_failures"].append({**context, "status": "channel_processing_failed", **meta, **uncomputed})
            continue
        params = {"min_prominence": 0., "noise_multiplier": 6., "relative_prominence": .01,
                  "min_width_scans": 1., "max_half_width_min": .10}
        custom = plan.get("detection", {}).get(meta["detector"], {})
        if set(custom) - set(params):
            raise ValueError(f"unknown detection parameters: {set(custom) - set(params)}")
        params.update({k: number(v) for k, v in custom.items()})
        if min(params.values()) < 0 or not params["max_half_width_min"]:
            raise ValueError("invalid detection parameters")
        try:
            cov, peaks = picker({**context, **meta}, scans, times, values, pda, params, registered)
        except (TypeError, ValueError) as error:
            result["channel_failures"].append({**context, **meta, **uncomputed, "status": "channel_processing_failed",
                                               "error": str(error)})
            continue
        result["coverage"].append({"parameters": params, **basis, **cov})
        for ob in peaks:
            index = ob["apex_" + meta["index_kind"]]
            ob["observation_id"] = f"{sample}|{meta['channel_id']}|{index}"
            result["observations"].append(ob)
    result["coverage"].extend(result["channel_failures"])
    if not seen:
        raise ValueError(f"no acquired traces for {sample}")
    return result


def extract(plan, root, *, picker=pick):
    samples = plan["samples"]
    ids = [entry["injection_id"] for entry in samples]
    if not ids or len(set(ids)) != len(ids) or not all(isinstance(i, str) and i.strip() for i in ids):
        raise ValueError("the plan must contain distinct nonempty injection IDs")
    result = {"schema": "uplc-observations-v1", "inputs": [], "coverage": [], "observations": [],
              "failures": [], "channel_failures": [], "software": {"numpy": np.__version__, "scipy": scipy.__version__}}
    owners = defaultdict(set)
    numeric_hashes = {}
    for entry in samples:
        path = entry.get("path") or entry.get("data_file")
        if not path:
            continue
        header = (root / path).resolve()
        owners[("path", header)].add(entry["injection_id"])
        is_dac = entry.get("format", plan.get("format")) == "dac"
        numeric = (root / entry["profile"]).resolve() if is_dac and entry.get("profile") else header
        try:
            if numeric not in numeric_hashes:
                numeric_hashes[numeric] = file_hash(numeric)
        except OSError:
            continue
        identity = ("sha256", numeric_hashes[numeric])
        if is_dac and numeric != header:
            try:
                doc = json.loads(header.read_text(encoding="utf-8-sig"))
            except (OSError, ValueError):
                continue  # The ordinary source reader reports the failed injection.
            if isinstance(doc, dict) and any(fn.get("chromatogram_channels") for fn in doc.get("functions", [])):
                encoded = json.dumps(doc.get("curves", []), sort_keys=True, separators=(",", ":")).encode()
                identity += (hashlib.sha256(encoded).hexdigest(),)
        owners[identity].add(entry["injection_id"])
    conflicts = defaultdict(set)
    for group in owners.values():
        if len(group) > 1:
            for injection_id in group:
                conflicts[injection_id].update(group - {injection_id})
    for entry in samples:
        injection_id = entry["injection_id"]
        if injection_id in conflicts:
            result["failures"].append({"injection_id": injection_id, "method_id": entry.get("method_id"),
                                       "path": str(entry.get("path") or entry.get("data_file")),
                                       "status": "duplicate_export", "also_used_by": sorted(conflicts[injection_id]),
                                       "error": "injection IDs share a source path or byte-identical numeric export"})
            continue
        try:
            item = extract_injection(entry, plan, root, numeric_hashes, picker=picker)
        except (OSError, ValueError, KeyError, TypeError) as error:
            result["failures"].append({"injection_id": entry["injection_id"], "method_id": entry.get("method_id"),
                                       "path": str(entry.get("path") or entry.get("data_file") or ""), "status": "read_or_processing_failed",
                                       "error": str(error)})
            continue
        for key in ("inputs", "coverage", "observations", "channel_failures"):
            result[key].extend(item[key])
        if item["channel_failures"] and all(c["status"] != "acquired" for c in item["coverage"]):
            error = "; ".join(f"{f['channel_id']}: {f['error']}" for f in item["channel_failures"])
            result["failures"].append({"injection_id": injection_id, "method_id": entry.get("method_id"),
                                       "path": str(entry.get("path") or entry.get("data_file") or ""),
                                       "status": "read_or_processing_failed", "error": error})
    result["calibrations"], result["associations"] = link(result["observations"], plan.get("calibrations", []))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        data = extract(json.loads(args.plan.read_text(encoding="utf-8-sig")), args.plan.resolve().parent)
        encoded = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
        with args.out.open("x", encoding="utf-8") as stream:
            stream.write(encoded)
        acquired = sum(c["status"] == "acquired" for c in data["coverage"])
        print(f"{len(data['observations'])} observations, {acquired} acquired channels, "
              f"{len(data['channel_failures'])} failed channels, {len(data['failures'])} failed injections")
        if data["failures"] or data["channel_failures"]:
            sys.exit(2)
    except (OSError, ValueError, KeyError, TypeError) as error:
        sys.exit(str(error))


if __name__ == "__main__":
    main()
