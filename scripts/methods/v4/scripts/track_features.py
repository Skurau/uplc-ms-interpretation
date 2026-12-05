"""Track detector-specific LC-MS features and compare matched reaction conditions."""

import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path
import re
from statistics import median


def number(value):
    return type(value) in (float, int) and math.isfinite(value)


def index_by(records, key):
    result = {}
    for record in records:
        identifier = record.get(key)
        if not isinstance(identifier, str) or not identifier or identifier in result:
            raise ValueError(f"missing or duplicate {key}: {identifier!r}")
        result[identifier] = record
    return result


def uv_similarity(left, right):
    if not left or not right or left.get("wavelength_nm") != right.get("wavelength_nm"):
        return None
    a, b = left.get("intensity", []), right.get("intensity", [])
    if len(a) != len(b) or len(a) != len(left.get("wavelength_nm", [])) or len(a) < 3:
        return None
    if not all(number(value) for values in (a, b) for value in values):
        return None
    amin, bmin = min(a), min(b)
    a, b = [x - amin for x in a], [x - bmin for x in b]
    norm = math.hypot(*a) * math.hypot(*b)
    return sum(x * y for x, y in zip(a, b)) / norm if norm else None


def linked_spectra(associations, observations):
    links = defaultdict(list)
    for edge in associations:
        uv = observations[edge["uv_observation_id"]]
        ms = observations[edge["ms_observation_id"]]
        if uv["detector"] != "UV" or ms["detector"] != "MS" or uv["injection_id"] != ms["injection_id"]:
            raise ValueError("invalid association endpoints")
        if edge["status"] == "time_compatible":
            links[uv["observation_id"]].append(ms)
            links[ms["observation_id"]].append(uv)
    return links


def matching_evidence(a, b, links, mz_tol, uv_cutoff):
    if a["injection_id"] == b["injection_id"]:
        return None
    evidence = {}
    if a.get("reference_id") and b.get("reference_id"):
        if a["reference_id"] != b["reference_id"]:
            return None
        evidence["reference_id"] = a["reference_id"]
    if a["detector"] == "MS":
        if a.get("polarity") not in {"+", "-"} or a["polarity"] != b.get("polarity"):
            return None
        if not number(a.get("mz")) or not number(b.get("mz")) or abs(a["mz"] - b["mz"]) > mz_tol:
            return None
        evidence["mz_delta"] = abs(a["mz"] - b["mz"])
        left = links[a["observation_id"]]
        right = links[b["observation_id"]]
        scores = [uv_similarity(x.get("uv_spectrum"), y.get("uv_spectrum"))
                  for x in left for y in right if x["channel_id"] == y["channel_id"]]
        scores = [s for s in scores if s is not None]
        if scores:
            if min(scores) < uv_cutoff:
                return None
            evidence["uv_similarity"] = min(scores)
    else:
        if (not number(a.get("wavelength_nm")) or not number(b.get("wavelength_nm"))
                or abs(a["wavelength_nm"] - b["wavelength_nm"]) > 0.05):
            return None
        score = uv_similarity(a.get("uv_spectrum"), b.get("uv_spectrum"))
        if score is not None:
            if score < uv_cutoff:
                return None
            evidence["uv_similarity"] = score
        left = links[a["observation_id"]]
        right = links[b["observation_id"]]
        for x, y in ((x, y) for x in left for y in right):
            if (x.get("polarity") in {"+", "-"} and x["polarity"] == y.get("polarity")
                    and x["channel_id"] == y["channel_id"] and number(x.get("mz")) and number(y.get("mz"))
                    and abs(x["mz"] - y["mz"]) <= mz_tol):
                evidence["associated_mz"] = [x["mz"], y["mz"]]
                break
        if left and right and "associated_mz" not in evidence:
            return None
    both_reactions = a["role"] == b["role"] == "reaction"
    if a.get("substrate_id") and b.get("substrate_id"):
        cross_substrate = a["substrate_id"] != b["substrate_id"]
    else:
        cross_substrate = both_reactions and not (a.get("reaction_id") and a["reaction_id"] == b.get("reaction_id"))
    if cross_substrate and not ("reference_id" in evidence or
                                ("uv_similarity" in evidence and
                                 ("mz_delta" in evidence or "associated_mz" in evidence))):
        return None
    return evidence or None


def assign_groups(observations, links, rt_tol, mz_tol, uv_cutoff):
    buckets = defaultdict(list)
    for obs in observations.values():
        buckets[(obs["method_id"], obs["channel_id"], obs["detector"])].append(obs)
    adjacency = defaultdict(set)
    edges = []
    for bucket in buckets.values():
        ordered = sorted(bucket, key=lambda o: (o["aligned_rt_min"], o["observation_id"]))
        for i, a in enumerate(ordered):
            for j in range(i + 1, len(ordered)):
                b = ordered[j]
                delta = b["aligned_rt_min"] - a["aligned_rt_min"]
                if delta > rt_tol:
                    break
                evidence = matching_evidence(a, b, links, mz_tol, uv_cutoff)
                if evidence:
                    left, right = a["observation_id"], b["observation_id"]
                    adjacency[left].add(right)
                    adjacency[right].add(left)
                    edges.append({"left": left, "right": right, "rt_delta_min": delta, **evidence})
    remaining = set(observations)
    for start in sorted(observations):
        if start not in remaining:
            continue
        remaining.remove(start)
        component = [start]
        for member in component:
            neighbors = sorted(adjacency[member] & remaining)
            remaining.difference_update(neighbors)
            component.extend(neighbors)
        # A complete component prevents transitive drift and arbitrary choices between adjacent peaks.
        complete = all(len(adjacency[key]) == len(component) - 1 for key in component)
        for key in component:
            obs = observations[key]
            seed = min(component) if complete else key
            obs["group_id"] = "F-" + sha256(seed.encode()).hexdigest()[:16]
            obs["match_status"] = ("singleton" if len(component) == 1 else
                                   "matched" if complete else "ambiguous")
    return edges


def sample_conditions(sample, reactions):
    reaction = reactions.get(sample.get("reaction_id"), {})
    values = {**reaction.get("conditions", {}), **sample.get("conditions", {})}
    for key in ("reagents", "additives", "catalysts", "solvent"):
        if key in sample or key in reaction:
            values.setdefault(key, sample.get(key, reaction.get(key)))
    substrate = sample.get("substrate_id") or reaction.get("substrate_id")
    substrates = sample.get("substrates", reaction.get("substrates"))
    if not substrate and substrates:
        # Normalize order for an otherwise identical collection of substrates.
        substrate = " | ".join(sorted(json.dumps(s, sort_keys=True, ensure_ascii=False)
                                      for s in substrates))
    if "substrate_id" not in values and not substrate:
        for key in ("substrate", "substrates"):
            if values.get(key):
                substrate = values.pop(key)
                break
    if substrate:
        values.setdefault("substrate_id", substrate)
    return values


def intensity_unit(obs):
    value = str(obs.get("intensity_unit") or "").strip()
    return value if value.lower() not in ("unknown", "unspecified", "not_reported") else ""


def ms_function(obs):
    # A trace CSV without an explicit shared timebase defaults to its individual channel ID.
    timebase = obs.get("timebase")
    if timebase and timebase != obs["channel_id"]:
        return timebase
    match = re.match(r"^(F\d+:MS):", obs["channel_id"])
    return match.group(1) if match else None


def response(obs, sample, observations):
    unusable = {"unquantifiable", "unresolved_region_area"}
    if (obs.get("status") != "detected" or obs.get("area_status") in unusable
            or obs["match_status"] == "ambiguous"
            or not number(obs.get("area")) or obs["area"] <= 0):
        return None, None, None
    normalizer = sample.get("normalizers", {}).get(obs["channel_id"])
    if normalizer is None:
        return obs["area"], "raw_area", None
    ref_id = normalizer.get("observation_id")
    ref = observations.get(ref_id)
    if (not ref or ref is obs or ref["injection_id"] != obs["injection_id"]
            or ref["detector"] != obs["detector"] or ref.get("status") != "detected"
            or ref.get("area_status") in unusable or ref["match_status"] == "ambiguous"
            or not number(ref.get("area")) or ref["area"] <= 0
            or not normalizer.get("standard_id") or not normalizer.get("addition_id")):
        return None, "invalid_internal_standard", ref_id
    if intensity_unit(ref) and intensity_unit(obs) and intensity_unit(ref) != intensity_unit(obs):
        return None, "incompatible_standard_unit", ref_id
    if obs["detector"] == "UV" and ref["channel_id"] != obs["channel_id"]:
        return None, "invalid_internal_standard", ref_id
    if obs["detector"] == "MS" and (ref.get("polarity") != obs.get("polarity")
                                     or obs.get("polarity") not in ("+", "-")):
        return None, "invalid_internal_standard", ref_id
    if obs["detector"] == "MS":
        target_fn, ref_fn = ms_function(obs), ms_function(ref)
        if target_fn and ref_fn and target_fn != ref_fn and not normalizer.get("cross_function_validation_id"):
            return None, "incompatible_standard_function", ref_id
    if obs["detector"] == "UV" and (not number(ref.get("wavelength_nm")) or not number(obs.get("wavelength_nm"))
                                    or abs(ref["wavelength_nm"] - obs["wavelength_nm"]) > .05):
        return None, "incompatible_standard_wavelength", ref_id
    return obs["area"] / ref["area"], "internal_standard_ratio", ref_id


def failure_status(failures, coverage, left, right, segment=None):
    for failure in failures:
        start, end = failure.get("rt_min"), failure.get("rt_max")
        if number(start) and number(end):
            if start <= right and left <= end:
                return failure["status"]
            continue
        failed_segment = failure.get("trace_segment")
        if failed_segment is not None:
            if segment is not None and segment != failed_segment:
                continue
            if segment is None and any(
                c.get("status") == "acquired" and c.get("trace_segment") != failed_segment
                and number(c.get("rt_min")) and number(c.get("rt_max"))
                and c["rt_min"] <= left <= right <= c["rt_max"] for c in coverage
            ):
                continue
        return failure["status"]
    return None


def missing_status(group, sample, coverage, channel_failures):
    if group["method_id"] != sample.get("method_id"):
        return "different_method"
    channel = (sample["injection_id"], group["channel_id"])
    records = coverage.get(channel, [])
    expected = group["aligned_rt_min"] + sample.get("rt_alignment", {}).get("offset_min", 0)
    failed = failure_status(channel_failures.get(channel, []), records, expected, expected)
    if failed:
        return failed
    if any(c.get("status") == "acquired" and number(c.get("rt_min")) and number(c.get("rt_max"))
           and c["rt_min"] <= expected <= c["rt_max"] for c in records):
        return "no_matched_peak"
    if any(c.get("status") == "acquired" or number(c.get("rt_min")) and number(c.get("rt_max"))
           for c in records) or channel in channel_failures:
        return "outside_reported_coverage"
    return records[0]["status"] if records else "coverage_unknown"


def compare_conditions(rows, samples, conditions, observations, group):
    comparisons = []
    for left, right in combinations(rows, 2):
        a, b = samples[left["injection_id"]], samples[right["injection_id"]]
        if a.get("role", "reaction") != "reaction" or b.get("role", "reaction") != "reaction":
            continue
        if a["sample_id"] == b["sample_id"]:
            continue
        ca, cb = conditions[a["injection_id"]], conditions[b["injection_id"]]
        if not ca or ca.keys() != cb.keys() or any(v is None or v == "" for v in (*ca.values(), *cb.values())):
            continue
        if not ca.get("substrate_id") and not (a.get("reaction_id") and a["reaction_id"] == b.get("reaction_id")):
            continue
        changed = [key for key, value in ca.items() if value != cb[key]]
        if len(changed) != 1:
            continue
        variable = changed[0]
        if (left["response"] is None or right["response"] is None or
                left["response_basis"] != right["response_basis"]):
            continue
        if any(a.get(k) != b.get(k) for k in ("comparison_set", "injection_volume_ul", "dilution_factor")):
            continue
        channel = observations[left["observation_id"]]["channel_id"]
        traces = [observations[r["observation_id"]] for r in (left, right)]
        units = [intensity_unit(o) for o in traces]
        if left["response_basis"] == "raw_area" and all(units) and units[0] != units[1]:
            continue
        if left["response_basis"] == "internal_standard_ratio":
            na, nb = a["normalizers"][channel], b["normalizers"][channel]
            if any(na[k] != nb[k] for k in ("standard_id", "addition_id")):
                continue
            if na.get("cross_function_validation_id") != nb.get("cross_function_validation_id"):
                continue
            if observations[na["observation_id"]]["channel_id"] != observations[nb["observation_id"]]["channel_id"]:
                continue
            traces.extend(observations[n["observation_id"]] for n in (na, nb))
            if traces[0]["detector"] == "MS":
                fn = [ms_function(o) for o in traces]
                if (all(fn[:2]) and fn[0] != fn[1]) or (all(fn[2:]) and fn[2] != fn[3]):
                    continue
        diff = right["response"] - left["response"]
        limitations = []
        if not a.get("comparison_set"):
            limitations.append("sample_preparation_comparability_unverified")
        if any(not intensity_unit(o) for o in traces):
            limitations.append("intensity_unit_unverified")
        if (left["response_basis"] == "internal_standard_ratio" and traces[0]["detector"] == "MS"
                and any(not ms_function(o) for o in traces)):
            limitations.append("standard_acquisition_function_unverified")
        if any(o.get("area_status") == "provisional_region_area" for o in traces):
            limitations.append("provisional_region_area")
        if group["observed_in_blank"]:
            limitations.append("signal_observed_in_blank")
        comparisons.append({
            "group_id": left["group_id"], "variable": variable,
            "left_value": ca[variable], "right_value": cb[variable],
            "left_injection_id": left["injection_id"], "right_injection_id": right["injection_id"],
            "left_observation_id": left["observation_id"], "right_observation_id": right["observation_id"],
            "left_response": left["response"], "right_response": right["response"],
            "response_basis": left["response_basis"], "difference": diff,
            "ratio": right["response"] / left["response"],
            "direction": "increase" if diff > 0 else "decrease" if diff < 0 else "equal",
            "comparison_set": a.get("comparison_set"), "limitations": limitations,
            "comparison_status": "provisional" if limitations else "comparable_response",
        })
    return comparisons


def track(batch, peaks, overrides=None, rt_tolerance=0.03, mz_tolerance=0.3, uv_similarity_cutoff=0.98):
    if not (number(rt_tolerance) and rt_tolerance > 0 and number(mz_tolerance)
            and mz_tolerance >= 0 and number(uv_similarity_cutoff) and 0 < uv_similarity_cutoff <= 1):
        raise ValueError("invalid matching tolerances")
    samples = index_by(batch["samples"], "injection_id")
    conditions = {i: sample_conditions(s, batch.get("reactions", {})) for i, s in samples.items()}
    for sample in samples.values():
        alignment = sample.get("rt_alignment")
        if alignment is not None and (not number(alignment.get("offset_min")) or not alignment.get("source")):
            raise ValueError("rt_alignment requires a measured offset_min and source")
    observations = index_by([dict(r) for r in peaks["observations"]], "observation_id")
    failures = index_by(peaks.get("failures", []), "injection_id")
    channel_failures = defaultdict(list)
    for failure in peaks.get("channel_failures", []):
        if failure.get("channel_id"):
            channel_failures[failure["injection_id"], failure["channel_id"]].append(failure)
    if failures.keys() - samples.keys():
        raise ValueError("failed injection missing from batch")
    coverage = defaultdict(list)
    for rec in [*peaks.get("coverage", []), *observations.values()]:
        injection = rec["injection_id"]
        sample = samples[injection]
        if not sample.get("method_id") or rec["method_id"] != sample["method_id"]:
            raise ValueError(f"unknown or inconsistent method for {injection}")
        if "observation_id" not in rec:
            channel = (injection, rec["channel_id"])
            coverage[channel].append(rec)
            if rec.get("status") in {"channel_processing_failed", "channel_not_sampled", "insufficient_points"}:
                if rec not in channel_failures[channel]:
                    channel_failures[channel].append(rec)
            continue
        if rec["detector"] not in ("UV", "MS") or not number(rec["rt_min"]) or not rec["channel_id"]:
            raise ValueError(f"invalid peak coordinates for {rec['observation_id']}")
        channel = (injection, rec["channel_id"])
        left = rec["left_rt_min"] if number(rec.get("left_rt_min")) else rec["rt_min"]
        right = rec["right_rt_min"] if number(rec.get("right_rt_min")) else rec["rt_min"]
        if injection in failures or failure_status(channel_failures.get(channel, []), coverage.get(channel, []),
                                                  left, right, rec.get("trace_segment")):
            raise ValueError(f"peak overlaps a failed acquisition: {rec['observation_id']}")
        rec.update(sample_id=sample["sample_id"], role=sample.get("role", "reaction"),
                   reaction_id=sample.get("reaction_id"),
                   substrate_id=conditions[injection].get("substrate_id"),
                   aligned_rt_min=rec["rt_min"] - sample.get("rt_alignment", {}).get("offset_min", 0))
    associations = peaks.get("associations", [])
    links = linked_spectra(associations, observations)
    edges = assign_groups(observations, links, rt_tolerance, mz_tolerance, uv_similarity_cutoff)
    if overrides is not None:
        if not overrides.get("reason") or not isinstance(overrides.get("assignments"), dict):
            raise ValueError("overrides require reason and assignments")
        for key, group_id in overrides["assignments"].items():
            if not isinstance(group_id, str) or not group_id.strip():
                raise ValueError(f"invalid override for {key}")
            observations[key].update(group_id=group_id, match_status="reviewed")
    members = defaultdict(list)
    for obs in observations.values():
        members[obs["group_id"]].append(obs)
    groups, matrix, comparisons = [], [], []
    for group_id, items in sorted(members.items()):
        ids = {o["injection_id"]: o for o in items}
        if len(ids) != len(items) or len({(o["method_id"], o["detector"], o["channel_id"],
                                           o.get("polarity")) for o in items}) != 1:
            raise ValueError(f"{group_id}: duplicate injection or incompatible channel in group")
        first = items[0]
        group = {k: first.get(k) for k in ("method_id", "channel_id", "detector", "polarity")}
        for coordinate in ("rt_min", "aligned_rt_min", "mz", "wavelength_nm"):
            values = [o[coordinate] for o in items if number(o.get(coordinate))]
            if values:
                group[coordinate] = median(values)
        group.update(group_id=group_id, observation_ids=sorted(o["observation_id"] for o in items),
                     observed_in_blank=any(o["role"] in ("blank", "reagent_blank", "substrate_blank")
                                           for o in items))
        groups.append(group)
        rows = []
        for injection, sample in sorted(samples.items()):
            obs = ids.get(injection)
            if obs:
                status = "ambiguous_match" if obs["match_status"] == "ambiguous" else obs["status"]
                value, basis, ref = response(obs, sample, observations)
            else:
                status = (failures[injection]["status"] if injection in failures
                          else missing_status(group, sample, coverage, channel_failures))
                value, basis, ref = None, None, None
            rows.append({"group_id": group_id, "injection_id": injection,
                         "observation_id": obs["observation_id"] if obs else None,
                         "status": status, "response": value, "response_basis": basis,
                         "normalizer_observation_id": ref})
        matrix.extend(rows)
        comparisons.extend(compare_conditions([r for r in rows if r["response"] is not None],
                                               samples, conditions, observations, group))
    return {"task": "feature_tracking", "schema_version": 1, "groups": groups,
            "search_scopes": [{"injection_id": source["injection_id"], **fn["search_scope"]}
                              for source in peaks.get("inputs", []) for fn in source.get("functions", [])
                              if fn.get("search_scope")],
            "observations": list(observations.values()), "matrix": matrix, "comparisons": comparisons,
            "associations": associations, "match_edges": edges, "conditions": conditions,
            "rt_alignments": {i: s["rt_alignment"] for i, s in samples.items() if s.get("rt_alignment")},
            "coverage": peaks.get("coverage", []), "calibrations": peaks.get("calibrations", []),
            "inputs": peaks.get("inputs", []), "software": peaks.get("software", {}),
            "failures": list(failures.values()), "channel_failures": peaks.get("channel_failures", []),
            "parameters": {"rt_tolerance_min": rt_tolerance, "mz_tolerance_da": mz_tolerance,
                           "uv_similarity": uv_similarity_cutoff}, "overrides": overrides}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("batch", "observations", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--overrides", type=Path)
    parser.add_argument("--rt-tolerance", type=float, default=0.03)
    parser.add_argument("--mz-tolerance", type=float, default=0.3)
    parser.add_argument("--uv-similarity", type=float, default=0.98)
    args = parser.parse_args()
    try:
        def load(path):
            return json.loads(path.read_text(encoding="utf-8-sig"))
        result = track(load(args.batch), load(args.observations),
                       load(args.overrides) if args.overrides else None,
                       args.rt_tolerance, args.mz_tolerance, args.uv_similarity)
        serialized = json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2)
        with args.output.open("x", encoding="utf-8") as output:
            output.write(serialized + "\n")
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        parser.exit(2, f"{exc}\n")


if __name__ == "__main__":
    main()
