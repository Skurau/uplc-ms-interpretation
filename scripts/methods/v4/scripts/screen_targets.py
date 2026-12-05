"""Screen registered analyte and internal-standard references in one UV channel."""

from collections import defaultdict
from itertools import combinations

from track_features import index_by, number, sample_conditions, uv_similarity


COMPONENTS = ("product", "internal_standard")
RT_TOLERANCE_MIN = 0.03


def same_compound(standard, compound):
    keys = ("compound_id", "structure_ref", "smiles", "name")
    common = [k for k in keys if standard.get(k) and compound.get(k)]
    return bool(common) and all(standard[k] == compound[k] for k in common)


def registered_targets(batch):
    targets = {}
    for item in batch.get("reference_targets", []):
        key = (item["method_id"], item["target_id"])
        if key in targets:
            raise ValueError(f"duplicate reference target {key}")
        targets[key] = dict(item)
    for sample in batch["samples"]:
        for anchor in sample.get("reference_for", []):
            key = (sample["method_id"], anchor["target_id"])
            item = targets.setdefault(key, {"method_id": key[0], "target_id": key[1]})
            component = anchor["component"]
            if component not in COMPONENTS:
                raise ValueError(f"unknown reference component {component}")
            spec = {"reference_injection_id": sample["injection_id"]}
            if "uv_window_min" in anchor:
                spec["uv_window_min"] = anchor["uv_window_min"]
            if component in item and item[component] != spec:
                raise ValueError(f"conflicting reference {key}/{component}")
            item[component] = spec
    explicit_methods = {k[0] for k in targets}
    standards = defaultdict(list)
    for s in batch["samples"]:
        if s.get("role") == "standard" and isinstance(s.get("reference_compound"), dict):
            standards[s["method_id"]].append(s)
    contexts = {(s["method_id"], s["reaction_id"]) for s in batch["samples"]
                if s.get("role", "reaction") == "reaction" and s.get("reaction_id")
                and s.get("method_id") in standards and s["method_id"] not in explicit_methods}
    for method, reaction_id in sorted(contexts):
        reaction = batch.get("reactions", {}).get(reaction_id, {})
        item = {"method_id": method, "target_id": reaction_id, "reaction_ids": [reaction_id]}
        for component in COMPONENTS:
            compound = reaction.get(component) or {}
            matches = [s for s in standards[method] if same_compound(s["reference_compound"], compound)]
            if len(matches) == 1:
                sample, = matches
                spec = {"reference_injection_id": sample["injection_id"]}
                if "uv_window_min" in sample:
                    spec["uv_window_min"] = sample["uv_window_min"]
                item[component] = spec
            elif matches:
                item[component] = {"ambiguous_references": sorted(s["injection_id"] for s in matches)}
        targets[method, reaction_id] = item
    return [targets[key] for key in sorted(targets)]


def channel_key(peak):
    return (peak["wavelength_nm"], peak["channel_id"], peak["timebase"])


def usable(peak):
    return (peak["status"] == "detected" and peak.get("area_status") == "provisional_region_area"
            and not peak.get("area_flags") and number(peak.get("area")) and peak["area"] > 0)


def reference_channels(spec, method, samples, peaks):
    if not spec:
        return {}, "reference_not_registered"
    if "ambiguous_references" in spec:
        return {}, "multiple_matching_reference_injections"
    injection = spec.get("reference_injection_id")
    sample = samples.get(injection, {})
    if sample.get("role") != "standard" or sample.get("method_id") != method:
        return {}, "reference_role_or_method_mismatch"
    window = spec.get("uv_window_min")
    if window is not None and (not isinstance(window, (list, tuple)) or len(window) != 2
                               or not all(number(v) for v in window) or window[0] >= window[1]):
        raise ValueError("invalid reference uv_window_min")
    groups = defaultdict(list)
    for peak in peaks[injection]:
        if window is None or window[0] <= peak["rt_min"] <= window[1]:
            groups[channel_key(peak)].append(peak)
    # An unlocated pure reference must identify one RT region across wavelengths.
    if window is None:
        times = [p["rt_min"] for group in groups.values() for p in group]
        if times and max(times) - min(times) > RT_TOLERANCE_MIN:
            return {}, "ambiguous_reference_without_window"
    choices = {channel: group[0] for channel, group in groups.items()
               if len(group) == 1 and usable(group[0]) and number(group[0].get("prominence"))
               and group[0]["prominence"] > 0}
    return choices, "available" if choices else "no_unique_usable_reference_peak"


def match(reference, peaks, coverage):
    key = channel_key(reference)
    rt = reference["rt_min"]
    candidates = [p for p in peaks if channel_key(p) == key and abs(p["rt_min"] - rt) <= RT_TOLERANCE_MIN]
    if len(candidates) > 1:
        return None, "ambiguous_peak"
    if not candidates:
        covered = any(c["status"] == "acquired" and channel_key(c) == key and
                      c["rt_min"] <= rt - RT_TOLERANCE_MIN and rt + RT_TOLERANCE_MIN <= c["rt_max"]
                      for c in coverage)
        return None, "no_matched_peak" if covered else "insufficient_coverage"
    peak, = candidates
    if not usable(peak):
        return peak, "area_qc_failed"
    if reference.get("uv_spectrum"):
        score = uv_similarity(reference["uv_spectrum"], peak.get("uv_spectrum"))
        if score is None or score < .98:
            return peak, "uv_spectrum_unmatched"
    return peak, "matched"


def condition_pairs(rows, samples, batch):
    conditions = {r["injection_id"]: sample_conditions(samples[r["injection_id"]], batch.get("reactions", {}))
                  for r in rows}
    pairs = []
    for left, right in combinations(rows, 2):
        a, b = samples[left["injection_id"]], samples[right["injection_id"]]
        ca, cb = conditions[a["injection_id"]], conditions[b["injection_id"]]
        if (a.get("sample_id") == b.get("sample_id") or ca.keys() != cb.keys() or not ca
                or any(v is None or v == "" for v in (*ca.values(), *cb.values()))
                or ca.get("substrate_id") != cb.get("substrate_id")
                or not ca.get("substrate_id") and not (a.get("reaction_id") and a["reaction_id"] == b.get("reaction_id"))
                or any(a.get(k) != b.get(k) for k in ("comparison_set", "dilution_factor", "injection_volume_ul"))):
            continue
        changes = [k for k in ca if ca[k] != cb[k]]
        if len(changes) == 1:
            factor, = changes
            pairs.append({"left_injection_id": a["injection_id"], "right_injection_id": b["injection_id"],
                          "factor": factor, "left_value": ca[factor], "right_value": cb[factor],
                          "fold_change": right["response"] / left["response"]})
    return pairs


def screen(observations, batch):
    samples = index_by(batch["samples"], "injection_id")
    peaks, coverage = defaultdict(list), defaultdict(list)
    for entries, by_sample in ((observations["observations"], peaks), (observations["coverage"], coverage)):
        for item in entries:
            if item["detector"] == "UV":
                by_sample[item["injection_id"]].append(item)
    results = []
    for target in registered_targets(batch):
        method = target["method_id"]
        result = {"target_id": target["target_id"], "method_id": method,
                  "identity_status": target.get("identity_status", "reference_supported"),
                  "registered_references": {key: target[key] for key in COMPONENTS if key in target},
                  "rows": [], "ranking": [], "pairs": [], "reference_status": {}}
        if "reaction_ids" in target:
            result["reaction_ids"] = target["reaction_ids"]
        results.append(result)
        choices = []
        for component in COMPONENTS:
            channels, status = reference_channels(target.get(component), method, samples, peaks)
            choices.append(channels)
            result["reference_status"][component] = status
        if not all(choices):
            result["status"] = "unresolved_reference"
            continue
        product, standard = choices
        shared = [k for k in product.keys() & standard.keys()
                  if abs(product[k]["rt_min"] - standard[k]["rt_min"]) > 2 * RT_TOLERANCE_MIN]
        if not shared:
            result["status"] = "no_separated_common_channel"
            continue
        maxima = [max(p["prominence"] for p in group.values()) for group in choices]
        # Maximize the weaker relative reference response. Channel coordinates break ties.
        channel = min(shared, key=lambda k: (-min(c[k]["prominence"] / m for c, m in zip(choices, maxima)), k))
        refs = [c[channel] for c in choices]
        result.update(wavelength_nm=channel[0], channel_id=channel[1], timebase=channel[2],
                      reference_observations={k: p["observation_id"] for k, p in zip(COMPONENTS, refs)})
        for injection, sample in sorted(samples.items()):
            if (sample.get("role", "reaction") != "reaction" or sample.get("method_id") != method
                    or "reaction_ids" in target and sample.get("reaction_id") not in target["reaction_ids"]):
                continue
            matches = [match(ref, peaks[injection], coverage[injection]) for ref in refs]
            row = {"injection_id": injection, "sample_id": sample.get("sample_id"), "response": None}
            for component, (peak, status) in zip(COMPONENTS, matches):
                row[component + "_observation_id"] = peak["observation_id"] if peak else None
                row[component + "_status"] = status
            row["status"] = "undetermined"
            context = batch.get("reactions", {}).get(sample.get("reaction_id"), {})
            if context.get("internal_standard", {}).get("status") == "none":
                row["internal_standard_status"] = "not_added"
            elif all(status == "matched" for _, status in matches):
                p, s = (peak for peak, _ in matches)
                if p["left_rt_min"] < s["right_rt_min"] and s["left_rt_min"] < p["right_rt_min"]:
                    row["status"] = "overlapping_regions"
                else:
                    row.update(status="screening_response", response=p["area"] / s["area"])
            result["rows"].append(row)
        valid = [r for r in result["rows"] if r["response"] is not None]
        ranked = sorted(valid, key=lambda r: (-r["response"], r["injection_id"]))
        for i, row in enumerate(ranked):
            if i == 0 or row["response"] != ranked[i-1]["response"]:
                rank = i + 1
            result["ranking"].append({"rank": rank, "injection_id": row["injection_id"], "response": row["response"]})
        result["pairs"] = condition_pairs(valid, samples, batch)
        result["status"] = "screened" if valid else "no_comparable_response"
    return {"schema": "uplc-target-screen-v1", "status": "evaluated" if results else "no_registered_targets",
            "rt_tolerance_min": RT_TOLERANCE_MIN, "targets": results}
