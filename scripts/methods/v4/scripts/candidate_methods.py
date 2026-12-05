"""Fixed raw and shape-reviewed candidate processing on the same chromatograms."""
from collections import defaultdict
from copy import deepcopy
import json

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

from candidate_comparison import (FIXED_PROTOCOL, PAIR_RT, compare_candidates, matches_channel,
                                  registered_masses, registered_transitions, registration_applies)
from extract_features import extract, interval, pick, trace_arrays


PROTOCOL = FIXED_PROTOCOL
AGREEMENT_PROTOCOL = "same-injection-dual-method-v1"
RAW_SETTINGS = {"min_prominence": 0., "noise_multiplier": 6., "relative_prominence": .01,
                "min_width_scans": 3., "max_half_width_min": .10}
SHAPE_SETTINGS = {"smoothing_sigma_scans": 1., "smoothing_truncate": 3., "min_width_scans": 2.7,
                  "sideband_min": [.05, .12], "sideband_min_points": 8, "sideband_quantile": .9,
                  "positive_intensity_quantile": .15, "background_multiplier": 3.,
                  "consecutive_scans": 3, "apex_neighborhood_scans": 3,
                  "foot_fraction": .05, "max_half_width_min": .06, "unresolved_valley_fraction": .2,
                  "elevated_endpoint_fraction": .30}


def shape_pick(meta, scans, times, signal, pda, params, registered=()):
    if meta["detector"] != "MS":
        return pick(meta, scans, times, signal, pda, params, registered)
    y, t, scans = trace_arrays(meta, scans, times, signal)
    s = SHAPE_SETTINGS
    z = gaussian_filter1d(y, s["smoothing_sigma_scans"], mode="nearest", truncate=s["smoothing_truncate"])
    peaks, props = find_peaks(z, width=s["min_width_scans"], prominence=0)
    positive = y[y > 0]
    floor = float(np.quantile(positive, s["positive_intensity_quantile"])) if len(positive) else 0.
    chosen = []
    for j, p in enumerate(peaks):
        side = np.abs(t - t[p])
        sideband = y[(side >= s["sideband_min"][0]) & (side <= s["sideband_min"][1])]
        if len(sideband) < s["sideband_min_points"]:
            continue
        bg = float(np.quantile(sideband, s["sideband_quantile"]))
        median = float(np.median(sideband))
        scale = max(bg - median, floor)
        if min(props["prominences"][j], z[p] - median) < s["background_multiplier"] * scale:
            continue
        radius = s["apex_neighborhood_scans"]
        local = y[max(0, p-radius):p+radius+1] > max(bg, 0.)
        consecutive = s["consecutive_scans"]
        if len(local) >= consecutive and np.any(np.lib.stride_tricks.sliding_window_view(local, consecutive).all(axis=1)):
            chosen.append((p, j, bg, scale))

    observations = []
    for k, (p, j, bg, scale) in enumerate(chosen):
        lo, hi = props["left_bases"][j], props["right_bases"][j]
        if k:
            prev = chosen[k-1][0]
            lo = max(lo, prev + np.argmin(z[prev:p+1]))
        if k+1 < len(chosen):
            nxt = chosen[k+1][0]
            hi = min(hi, p + np.argmin(z[p:nxt+1]))
        half_width = s["max_half_width_min"]
        left = max(lo, np.searchsorted(t, t[p]-half_width))
        right = min(hi, np.searchsorted(t, t[p]+half_width, side="right")-1)
        base = max(z[left], z[right])
        foot = base + s["foot_fraction"] * (z[p] - base)
        left_foot = np.flatnonzero(z[left:p+1] <= foot)
        right_foot = np.flatnonzero(z[p:right+1] <= foot)
        if len(left_foot):
            left += left_foot[-1]
        if len(right_foot):
            right = p + right_foot[0]
        if not left < p < right:
            continue
        span = slice(left, right+1)
        baseline = np.interp(t[span], t[[left,right]], y[[left,right]])
        area = float(np.sum((y[span][1:] + y[span][:-1] - baseline[1:] - baseline[:-1]) * .5 * np.diff(t[span])))
        flags = set()
        for neighbor, valley in ((k-1, lo), (k+1, hi)):
            if 0 <= neighbor < len(chosen):
                other = chosen[neighbor][0]
                if abs(t[other]-t[p]) <= 2*half_width and z[valley] > s["unresolved_valley_fraction"] * min(z[p],z[other]):
                    flags.add("neighboring_peaks_unresolved")
        if max(y[left], y[right]) > s["elevated_endpoint_fraction"] * z[p]:
            flags.add("elevated_integration_endpoint")
        if area <= 0:
            flags.add("nonpositive_area")
        index = meta["index_kind"]
        observations.append({**meta, "status": "detected", "rt_min": float(t[p]), "apex_"+index: int(scans[p]),
                             "left_rt_min": float(t[left]), "right_rt_min": float(t[right]),
                             "left_"+index: int(scans[left]), "right_"+index: int(scans[right]),
                             "left_baseline": float(y[left]), "right_baseline": float(y[right]),
                             "peak_intensity": float(z[p]), "raw_apex_intensity": float(y[p]),
                             "prominence": float(props["prominences"][j]), "width_scans": float(props["widths"][j]),
                             "sideband_p90": bg, "background_scale": scale, "area": area if area > 0 else None,
                             "area_status": "unresolved_region_area" if flags else "provisional_region_area",
                             "area_flags": sorted(flags)})
    coverage = {**meta, "status": "acquired", "scan_count": len(t), "rt_min": float(t[0]), "rt_max": float(t[-1]),
                "parameters": s, "threshold_basis": "shape_local_sideband", "prominence_threshold": None,
                "threshold_terms": {"global_positive_floor": floor}, "noise": None}
    return coverage, observations


def apply_normalizers(batch, peaks, reviewed):
    """Select a per-method internal standard only for its registered ion/polarity."""
    by_injection = defaultdict(list)
    channels = defaultdict(dict)
    for obs in peaks["observations"]:
        by_injection[obs["injection_id"]].append(obs)
    for cov in peaks["coverage"]:
        if cov["status"] == "acquired" and cov["detector"] == "MS":
            channels[cov["injection_id"]][cov["channel_id"]] = cov
    decisions = []
    for sample in batch["samples"]:
        inj = sample["injection_id"]
        reaction = batch.get("reactions", {}).get(sample.get("reaction_id"), {})
        standard = reaction.get("internal_standard") or {}
        if standard.get("status") == "none" or not registration_applies(standard, sample):
            continue
        products = registered_masses(batch, sample)
        product_transitions = registered_transitions(batch, sample)
        for sign, field in (("+", "mz_positive"), ("-", "mz_negative")):
            mass = standard.get(field)
            if mass is None and standard.get("polarity") == sign:
                mass = standard.get("theoretical_mz", standard.get("nominal_mz"))
            transitions = [standard] if standard.get("polarity") == sign and "product_mz" in standard else []
            if transitions:
                mass = standard.get("precursor_mz")
            if mass is None:
                continue
            sc = channels[inj]
            refs = [cid for cid, cov in sc.items() if cov.get("polarity") == sign
                    and matches_channel(cov, mass, transitions)]
            # A target and its standard may share a nominal ion: carry the
            # reference into response() so that overlapping peaks are rejected.
            target_channels = [cid for cid, cov in sc.items() if cov.get("polarity") == sign
                               and any(matches_channel(cov, mz, product_transitions[target])
                                       for target, ions in products.items() for mz in ions.get(sign, ()))]
            if not target_channels:
                continue
            window = standard.get("rt_window_min")
            normalizers = sample.setdefault("normalizers", {})
            eligible = []
            if window is not None:
                lo, hi = interval(window)
                eligible = sorted((o for o in by_injection[inj] if o["channel_id"] in refs and lo <= o["rt_min"] <= hi),
                                  key=lambda o:(-o["peak_intensity"], o["observation_id"]))
            for channel in target_channels:
                old = normalizers.get(channel, {})
                if window is None:
                    eligible = [o for o in by_injection[inj] if o["channel_id"] in refs
                                and o["observation_id"] == old.get("observation_id")]
                ref = eligible[0] if eligible else {}
                unique = len(eligible) == 1 or (reviewed and len(eligible) > 1
                                               and ref["peak_intensity"] >= 3 * eligible[1]["peak_intensity"])
                accepted = len(refs) == 1 and unique and not ref.get("area_flags") and (ref.get("area") or 0) > 0
                std_id = standard.get("standard_id") or old.get("standard_id") or standard.get("name") or standard.get("smiles")
                addition = standard.get("addition_id") or old.get("addition_id")
                if not addition:
                    amount = sample.get("conditions", {}).get("internal_standard (mmol)")
                    if isinstance(amount, (int,float)) and amount > 0:
                        addition = f"{amount:g} mmol"
                accepted = bool(accepted and std_id and addition)
                oid = ref.get("observation_id") if accepted else None
                normalizers[channel] = {**old, "standard_id": std_id, "addition_id": addition, "observation_id": oid}
                decisions.append({"method": "reviewed" if reviewed else "raw", "injection_id": inj,
                                  "channel_id": channel, "standard_id": std_id, "addition_id": addition,
                                  "candidate_observation_ids": [o["observation_id"] for o in eligible],
                                  "observation_id": oid, "eligible": accepted})
    return decisions


def summarize_agreement(raw_comparison, raw_observations, reviewed_comparison, reviewed_observations):
    raw_by_id = {o["observation_id"]: o for o in raw_observations}
    reviewed_by_id = {o["observation_id"]: o for o in reviewed_observations}
    by_injection = {s["injection_id"]: s for s in reviewed_comparison["samples"]}
    substrate_for = {}
    substrates = {}
    unassigned = 0
    for inj, row in by_injection.items():
        if row["status"] == "not_reaction":
            continue
        substrate = row["conditions"].get("substrate_id")
        # Multi-component substrate registrations may be lists/dicts.
        key = json.dumps(substrate, ensure_ascii=False, sort_keys=True)
        substrate_for[inj] = key
        if substrate not in (None, "", [], {}):
            substrates.setdefault(key, {"substrate_id": substrate, "raw_paired": False, "reviewed_paired": False})
        else:
            unassigned += 1
    raw = defaultdict(list)
    for group in raw_comparison["groups"]:
        for m in group["members"]:
            inj = m["injection_id"]
            raw[inj,group["target_id"]].append((group,m))
            if substrate_for[inj] in substrates:
                substrates[substrate_for[inj]]["raw_paired"] = True
    matches = []
    concordant = set()
    for group in reviewed_comparison["groups"]:
        for m in group["members"]:
            inj, target = m["injection_id"], group["target_id"]
            key = substrate_for[inj]
            if key in substrates:
                substrates[key]["reviewed_paired"] = True
            for raw_group, rm in raw[inj,target]:
                corresponding = [(raw_by_id[rm[side+"_observation_id"]], reviewed_by_id[m[side+"_observation_id"]])
                                 for side in ("positive", "negative")]
                if not all(a["channel_id"] == b["channel_id"] and abs(a["rt_min"] - b["rt_min"]) <= PAIR_RT
                           for a, b in corresponding):
                    continue
                matches.append({"injection_id": inj, "reaction_id": group["reaction_id"], "target_id": target,
                                "raw_group_id": raw_group["group_id"], "reviewed_group_id": group["group_id"],
                                **{method+"_"+side+"_observation_id": member[side+"_observation_id"]
                                   for method,member in (("raw",rm),("reviewed",m)) for side in ("positive","negative")}})
                if key in substrates:
                    concordant.add(key)
    for key,row in substrates.items():
        row["status"] = ("concordant" if key in concordant else "reviewed_only_or_discordant" if row["reviewed_paired"]
                         else "raw_only" if row["raw_paired"] else "no_pair")
    ordered = [substrates[k] for k in sorted(substrates)]
    return {"matches": matches, "substrates": ordered,
            "summary": {"substrates": len(ordered), "raw_substrates": sum(row["raw_paired"] for row in ordered),
                        "unassigned_substrate_injections": unassigned,
                        "reviewed_substrates": sum(row["reviewed_paired"] for row in ordered),
                        "concordant_substrates": len(concordant),
                        "reviewed_condition_pairs": sum(len(g["comparisons"]) for g in reviewed_comparison["groups"])}}


def run_candidate_methods(working, root):
    """Return reviewed observations/comparisons and retain the raw-method audit in the agreement record."""
    plan = deepcopy(working)
    plan.setdefault("detection", {})["MS"] = dict(RAW_SETTINGS)
    raw_peaks = extract(plan, root)
    raw_plan = {**plan, "samples": deepcopy(plan["samples"])}
    raw_ref = apply_normalizers(raw_plan, raw_peaks, False)
    raw = compare_candidates(raw_peaks, raw_plan)
    reviewed_peaks = extract(plan, root, picker=shape_pick)
    reviewed_ref = apply_normalizers(plan, reviewed_peaks, True)
    comparison = compare_candidates(reviewed_peaks, plan)
    comparison["protocol"] = PROTOCOL
    comparison["method_agreement"] = {
        "protocol": AGREEMENT_PROTOCOL, "parameters": {"raw": RAW_SETTINGS, "reviewed": SHAPE_SETTINGS,
                                                       "between_method_rt_min": PAIR_RT},
        "raw_observations": raw_peaks["observations"], "raw_comparison": raw,
        "raw_coverage": raw_peaks["coverage"],
        "raw_failures": [{k: v for k, v in row.items() if k != "path"}
                         for row in raw_peaks["failures"] + raw_peaks["channel_failures"]],
        "reference_selection": raw_ref + reviewed_ref,
        **summarize_agreement(raw, raw_peaks["observations"], comparison, reviewed_peaks["observations"])}
    return reviewed_peaks, comparison
