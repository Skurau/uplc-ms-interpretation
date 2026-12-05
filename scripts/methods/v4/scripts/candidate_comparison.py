"""Compare registered dual-polarity mass candidates using first-analysis observations."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, product
import json
from math import floor
from statistics import median

from screen_targets import usable
from targeted_channels import matches_transition
from track_features import (assign_groups, compare_conditions, index_by, linked_spectra,
                            number, response, sample_conditions)


PROTOCOL = "dual-polarity-candidates-v3"
FIXED_PROTOCOL = "dual-polarity-candidates-v4"
PAIR_RT = .010
GROUP_RT = .030
EDGE_FRACTION = .20
SIGNS = (("+", "positive"), ("-", "negative"))


def registration_applies(record, sample):
    return isinstance(record, dict) and all(record.get(key) in (None, sample.get(key)) for key in
                                            ("method_id", "reaction_id", "injection_id", "sample_id"))


def registered_masses(batch, sample, *, require_reaction=True):
    """Use only registered product ions. Isomeric alternatives sharing the ions count once."""
    reaction_id = sample.get("reaction_id")
    if not reaction_id and require_reaction:
        return {}
    compound = batch.get("reactions", {}).get(reaction_id, {}).get("product") or {}
    if not registration_applies(compound, sample):
        compound = {}
    masses = defaultdict(lambda: defaultdict(set))
    for ion in batch.get("targets", []):
        if not registration_applies(ion, sample) or ion.get("role") not in ("product", "candidate_product"):
            continue
        sign = ion.get("polarity")
        value = ion.get("theoretical_mz", ion.get("nominal_mz", ion.get("precursor_mz")))
        target_id = ion.get("target_id") or ion.get("compound_id") or reaction_id
        if target_id and sign in ("+", "-") and number(value) and value > 0:
            masses[target_id][sign].add(round(value, 8))
    if not masses:
        target_id = compound.get("target_id") or reaction_id
        for sign, name in SIGNS:
            value = compound.get("mz_" + name)
            if value is None and compound.get("polarity") == sign:
                value = compound.get("theoretical_mz", compound.get("nominal_mz"))
            if number(value) and value > 0:
                masses[target_id][sign].add(round(value, 8))
            else:
                for alt in compound.get("alternatives", []):
                    value = alt.get("theoretical_M_plus_H" if sign == "+" else "theoretical_M_minus_H")
                    if number(value) and value > 0:
                        masses[target_id][sign].add(round(value, 8))
    return masses


def mass_pairs(batch, sample):
    return {target: tuple(next(iter(by_sign[s])) if len(by_sign[s]) == 1 else None for s, _ in SIGNS)
            for target, by_sign in registered_masses(batch, sample).items()}


def registered_transitions(batch, sample):
    transitions = defaultdict(list)
    for ion in batch.get("targets", []):
        if (registration_applies(ion, sample) and ion.get("role") in ("candidate_product", "product")
                and number(ion.get("precursor_mz")) and number(ion.get("product_mz"))):
            target_id = ion.get("target_id") or ion.get("compound_id") or sample.get("reaction_id")
            transitions[target_id].append(ion)
    return transitions


def matches_channel(record, mass, transitions=()):
    if str(record.get("acquisition_type", "")).upper() == "MRM":
        return any(matches_transition(record, ion) for ion in transitions)
    value = record.get("mz")
    if not number(value) or mass is None:
        return False
    # Integer channels are nominal; fractional exported channels must match the registered coordinate.
    return (value == floor(mass + .5) if value == int(value)
            else abs(value - mass) <= .00001)


def resolved_targets(targets, coverage, transitions=None):
    # Two registered structures may be analytically indistinguishable on the supplied mass channels.
    by_channels = defaultdict(list)
    for target, masses in sorted(targets.items()):
        channels = tuple(tuple(sorted({c["channel_id"] for c in coverage
                                       if c.get("polarity") == sign and mass is not None
                                       and matches_channel(c, mass, (transitions or {}).get(target, []))}))
                         for (sign, _), mass in zip(SIGNS, masses))
        key = channels if all(len(cs) == 1 if m is not None else not cs for cs, m in zip(channels, masses)) else target
        by_channels[key].append(target)
    return list(by_channels.values())


def channel_sampling(records, sign, mass, transitions=()):
    if mass is None:
        return "ion_not_registered", {"channel_ids": [], "segment_counts": {}}
    matched = [c for c in records if c.get("polarity") == sign and matches_channel(c, mass, transitions)]
    channels = sorted({c["channel_id"] for c in matched})
    states = Counter(c["status"] for c in matched)
    evidence = {"channel_ids": channels, "segment_counts": dict(sorted(states.items()))}
    if len(channels) != 1 or states.keys() - {"acquired", "insufficient_points", "channel_not_sampled"}:
        return "missing_target_channel", evidence
    if states["acquired"]:
        return "acquired", evidence
    # The full-scan adapter emits one record for every contiguous present/absent interval.
    if not all(c.get("source_type") == "full_scan_nominal" and c.get("index_kind") == "scan"
               and type(c.get("trace_segment")) is int and c["trace_segment"] >= 1
               and number(c.get("rt_min")) and number(c.get("rt_max")) and c["rt_min"] <= c["rt_max"]
               for c in matched):
        return "missing_target_channel", evidence
    ordered = sorted(matched, key=lambda c: c["trace_segment"])
    if (ordered[0]["trace_segment"] != 1 or
            any(a["trace_segment"] >= b["trace_segment"] or a["rt_max"] >= b["rt_min"]
                for a, b in zip(ordered, ordered[1:]))):
        return "missing_target_channel", evidence
    evidence["first_segment_scan"] = ordered[0]["trace_segment"]
    evidence["last_segment_start_scan"] = ordered[-1]["trace_segment"]
    evidence["rt_interval_min"] = [ordered[0]["rt_min"], ordered[-1]["rt_max"]]
    return ("insufficient_target_sampling" if states["insufficient_points"] else "target_not_sampled"), evidence


def paired_peaks(positive, negative):
    edges = [(p, n) for p, n in product(positive, negative)
             if abs(p["rt_min"] - n["rt_min"]) <= PAIR_RT
             and p["left_rt_min"] <= n["rt_min"] <= p["right_rt_min"]
             and n["left_rt_min"] <= p["rt_min"] <= n["right_rt_min"]]
    degree = Counter(o["observation_id"] for edge in edges for o in edge)
    unique, ambiguous = [], set()
    for edge in edges:
        if all(degree[o["observation_id"]] == 1 for o in edge):
            unique.append(edge)
        else:
            ambiguous.update(o["observation_id"] for o in edge)
    return unique, ambiguous


def reviewed_area(obs):
    review = obs.get("area_review")
    return (obs.get("area_status") == "reviewed_region_area" and obs.get("status") == "detected"
            and not obs.get("area_flags") and number(obs.get("area")) and obs["area"] > 0
            and isinstance(review, dict)
            and all(isinstance(review.get(k), str) and review[k].strip() for k in ("reviewer", "evidence_ref")))


def area_issue(obs, coverage):
    if (not usable(obs) and not reviewed_area(obs)) or obs["match_status"] == "ambiguous":
        return "ambiguous_or_unusable_area"
    region = coverage.get((obs["injection_id"], obs["channel_id"], obs.get("trace_segment")))
    if not region:
        return "missing_coverage"
    for side, bound in (("left", "rt_min"), ("right", "rt_max")):
        baseline, height = obs.get(side + "_baseline"), obs.get("peak_intensity")
        if (obs.get(side + "_rt_min") == region.get(bound) and number(baseline) and number(height)
                and baseline > EDGE_FRACTION * height):
            return "sampling_edge_truncation"
    return None


def measured_response(obs, samples, observations, coverage):
    value, basis, ref = response(obs, samples[obs["injection_id"]], observations)
    issue = area_issue(obs, coverage)
    if ref and ref in observations:
        reference = observations[ref]
        issue = issue or area_issue(reference, coverage)
        if (obs["channel_id"] == reference["channel_id"] and
                max(obs["left_rt_min"], reference["left_rt_min"]) <=
                min(obs["right_rt_min"], reference["right_rt_min"])):
            issue = "overlapping_standard_and_candidate"
    if issue or value is None:
        return None, None, ref, issue or basis or "unusable_response"
    return value, basis, ref, None


def measure_member(positive, negative, samples, observations, coverage):
    member = {"injection_id": positive["injection_id"], "issues": []}
    for obs, (_, label) in zip((positive, negative), SIGNS):
        value, basis, ref, issue = measured_response(obs, samples, observations, coverage)
        if issue:
            member["issues"].append(label + ":" + (issue or basis or "unusable_response"))
        member.update({label + "_observation_id": obs["observation_id"],
                       label + "_response": value, label + "_basis": basis, label + "_normalizer_id": ref})
    return member


def checked_min_fold(value):
    if value is not None and (not number(value) or value <= 1):
        raise ValueError("candidate_comparison.min_leader_fold must be a finite number greater than 1")
    return value


def blank_coverage(pairs, method, samples, intervals, failures):
    """Check both physical channels at the candidate apexes on every same-method blank."""
    checks = {}
    for injection, sample in sorted(samples.items()):
        if sample.get("method_id") != method or sample.get("role") not in ("blank", "reagent_blank", "substrate_blank"):
            continue
        offset = sample.get("rt_alignment", {}).get("offset_min", 0)
        channels = {}
        for side, sign in enumerate(("+", "-")):
            peaks = [p[side] for p in pairs]
            channel = peaks[0]["channel_id"]
            low = min(p["aligned_rt_min"] for p in peaks) + offset - GROUP_RT
            high = max(p["aligned_rt_min"] for p in peaks) + offset + GROUP_RT
            records = [r for r in intervals[injection] if r["channel_id"] == channel and r.get("polarity") == sign]
            state = "not_covered"
            if (injection, None) in failures or (injection, channel) in failures:
                state = "read_failed"
            elif any(r["status"] == "acquired" and number(r.get("rt_min")) and number(r.get("rt_max"))
                     and r["rt_min"] <= low and high <= r["rt_max"] for r in records):
                # Overlapping failed or unsampled segments invalidate an apparent continuous interval.
                if all(r["status"] == "acquired" or number(r.get("rt_min")) and number(r.get("rt_max"))
                       and (r["rt_max"] < low or r["rt_min"] > high) for r in records):
                    state = "covered"
            channels[sign] = {"channel_id": channel, "required_rt_min": [low, high], "status": state}
        checks[injection] = channels
    return checks


def leader_decision(group, min_fold):
    """Require one injection to clear the registered margin against every other member."""
    if group["blank_observation_ids"] or group["observed_in_blank"]:
        return None, "blank_coelution"
    blanks = group["blank_check"]
    if not blanks or any(set(channels) != {"+", "-"} or any(c["status"] != "covered" for c in channels.values())
                         for channels in blanks.values()):
        return None, "blank_coverage_unverified"
    pairs = group["comparisons"]
    members = [m["injection_id"] for m in group["members"]]
    expected = set(combinations(sorted(members), 2))
    actual = {tuple(sorted((p["left_injection_id"], p["right_injection_id"]))) for p in pairs}
    if (not expected or len(members) != len(set(members)) or expected != actual or len(actual) != len(pairs)
            or len({p["factor"] for p in pairs}) != 1):
        return None, "incomplete_condition_pairs"
    if any(p["limitations"] for p in pairs):
        return None, "comparison_limited"
    if min_fold is None:
        return None, "min_fold_not_registered"
    wins = Counter()
    for p in pairs:
        folds = [p["positive_fold"], p["negative_fold"]]
        if not all(number(f) and f > 0 for f in folds):
            return None, "invalid_response_fold"
        if all(f >= min_fold for f in folds):
            wins[p["right_injection_id"]] += 1
        elif all(f <= 1 / min_fold for f in folds):
            wins[p["left_injection_id"]] += 1
    for member in members:
        if wins[member] == len(members) - 1:
            return member, "registered_margin_met"
    return None, "margin_or_direction_not_met"


def finish_group(group, samples, conditions, observations, min_fold):
    members = group["members"]
    rows = {}
    for _, label in SIGNS:
        matrix = [{"injection_id": m["injection_id"], "group_id": group["group_id"],
                   "observation_id": m[label + "_observation_id"], "response": m[label + "_response"],
                   "response_basis": m[label + "_basis"]} for m in members if m[label + "_response"] is not None]
        records = compare_conditions(matrix, samples, conditions, observations, group)
        rows[label] = {(r["left_injection_id"], r["right_injection_id"]): r for r in records}
    comparisons = []
    for ids in sorted(rows["positive"].keys() & rows["negative"].keys()):
        p, n = (rows[label][ids] for _, label in SIGNS)
        stronger = None
        if p["direction"] == n["direction"] and p["direction"] != "equal":
            stronger = ids[1] if p["direction"] == "increase" else ids[0]
        comparisons.append({"left_injection_id": ids[0], "right_injection_id": ids[1], "factor": p["variable"],
                            "left_value": p["left_value"], "right_value": p["right_value"],
                            "positive_fold": p["ratio"], "negative_fold": n["ratio"],
                            "observed_stronger_injection_id": stronger, "stronger_injection_id": stronger,
                            "positive_direction": p["direction"], "negative_direction": n["direction"],
                            "limitations": sorted(set(p["limitations"] + n["limitations"]))})
    group["comparisons"] = comparisons
    group["status"] = "single_injection" if len(members) == 1 else "not_comparable"
    group["preferred_injection_id"] = None
    group["recommendation_status"] = "insufficient_reproducibility_evidence"
    if comparisons:
        group["status"] = "comparable"
    group["observed_leader_injection_id"], group["leader_status"] = leader_decision(group, min_fold)


def single_groups(annotations, observations, samples, conditions, links, coverage, blanks):
    """Track each physical ion once, even when several registered structures share it."""
    buckets = defaultdict(dict)
    for identifier in annotations:
        o = observations[identifier]
        substrate = json.dumps(o["substrate_id"], sort_keys=True, ensure_ascii=False)
        buckets[o["reaction_id"], o["method_id"], substrate, o["channel_id"]][identifier] = o
    results = []
    for (reaction, method, _, channel), bucket in sorted(buckets.items()):
        assign_groups(bucket, links, GROUP_RT, .3, .98)
        by_group = defaultdict(list)
        for o in bucket.values():
            by_group[o["group_id"]].append(o)
        for key, items in sorted(by_group.items()):
            items.sort(key=lambda o: o["observation_id"])
            # A paired or competing feature may corroborate a lead on another injection.
            # A group consisting entirely of paired/competing features already has its own evidence.
            if all(set(annotations[o["observation_id"]].values()) <= {"paired_candidate", "ambiguous_pair"} for o in items):
                continue
            group_id = "I-" + key
            targets = sorted({t for o in items for t in annotations[o["observation_id"]]})
            blank_ids = sorted({b["observation_id"] for o in items for b in blanks[method, channel]
                                if abs(b["aligned_rt_min"] - o["aligned_rt_min"]) <= GROUP_RT})
            group = {"group_id": group_id, "reaction_id": reaction, "target_id": " / ".join(targets),
                     "candidate_target_ids": targets, "method_id": method, "channel_id": channel,
                     "polarity": items[0]["polarity"], "mz": items[0]["mz"], "rt_min": median(o["rt_min"] for o in items),
                     "members": [], "observed_in_blank": bool(blank_ids), "blank_observation_ids": blank_ids,
                     "status": "matched_across_injections" if len(items) > 1 else
                               "ambiguous_match" if items[0]["match_status"] == "ambiguous" else "single_injection"}
            for o in items:
                oid = o["observation_id"]
                states = annotations[oid]
                value, basis, ref, issue = measured_response(o, samples, observations, coverage)
                group["members"].append({"injection_id": o["injection_id"], "observation_id": oid,
                                         "rt_min": o["rt_min"], "response": value, "response_basis": basis,
                                         "normalizer_observation_id": ref, "issues": [issue] if issue else [],
                                         "counterpart_by_target": dict(sorted(states.items())),
                                         "counterpart_status": next(iter(states.values())) if len(set(states.values())) == 1
                                                               else "target_dependent"})
            matrix = [{**m, "group_id": group_id} for m in group["members"] if m["response"] is not None]
            records = compare_conditions(matrix, samples, conditions, observations, group)
            group["comparisons"] = [c for c in records if
                                    annotations[c["left_observation_id"]].keys() & annotations[c["right_observation_id"]].keys()]
            results.append(group)
    return sorted(results, key=lambda g: (g["reaction_id"], g["target_id"], g["method_id"], g["polarity"],
                                          g["rt_min"], g["group_id"]))


def compare_candidates(peaks, batch):
    plan = batch.get("candidate_comparison", {})
    if not isinstance(plan, dict):
        raise ValueError("candidate_comparison must be a method settings object")
    min_fold = checked_min_fold(plan.get("min_leader_fold"))
    samples = index_by(batch["samples"], "injection_id")
    conditions = {i: sample_conditions(s, batch.get("reactions", {})) for i, s in samples.items()}
    observations = index_by([dict(o) for o in peaks.get("observations", [])], "observation_id")
    links = linked_spectra(peaks.get("associations", []), observations)
    by_injection, acquired, intervals = defaultdict(list), defaultdict(list), defaultdict(list)
    by_segment = {}
    for obs in observations.values():
        injection = obs["injection_id"]
        sample = samples[injection]
        obs.update(role=sample.get("role", "reaction"), reaction_id=sample.get("reaction_id"),
                   substrate_id=conditions[injection].get("substrate_id"), match_status="singleton",
                   aligned_rt_min=obs["rt_min"] - sample.get("rt_alignment", {}).get("offset_min", 0))
        if obs["detector"] == "MS" and obs.get("status") == "detected":
            by_injection[injection].append(obs)
    for c in peaks.get("coverage", []):
        if c.get("detector") == "MS":
            intervals[c["injection_id"]].append(c)
        if c.get("status") == "acquired" and c.get("detector") == "MS":
            acquired[c["injection_id"]].append(c)
            by_segment[c["injection_id"], c["channel_id"], c.get("trace_segment")] = c
    failures = {f["injection_id"] for f in peaks.get("failures", []) if not f.get("channel_id")}
    blank_failures = {(f["injection_id"], f.get("channel_id"))
                     for f in (*peaks.get("failures", []), *peaks.get("channel_failures", []))
                     if f.get("status") not in ("insufficient_points", "channel_not_sampled")}
    # Channel gaps outside an analyte window are harmless. Gaps inside it require local coverage evidence.
    for failure in peaks.get("channel_failures", []):
        if (failure.get("status") in ("insufficient_points", "channel_not_sampled") and failure.get("channel_id")
                and samples[failure["injection_id"]].get("role") in ("blank", "substrate_blank", "reagent_blank")):
            intervals[failure["injection_id"]].append(failure)
    rows, contexts, annotations = {}, defaultdict(dict), defaultdict(dict)
    blank_peaks = defaultdict(list)
    for i, sample in samples.items():
        reaction, method = sample.get("reaction_id"), sample.get("method_id")
        row = {"injection_id": i, "sample_id": sample.get("sample_id"), "reaction_id": reaction,
               "method_id": method, "conditions": conditions[i], "paired_group_ids": [],
               "ambiguous_observation_ids": [], "single_polarity_observation_ids": [], "single_polarity_group_ids": [],
               "target_statuses": {},
               "sampling_evidence": {}}
        rows[i] = row
        register = registered_masses(batch, sample)
        if sample.get("role", "reaction") != "reaction":
            row["status"] = "not_reaction"
            if sample.get("role") in ("blank", "substrate_blank", "reagent_blank"):
                for o in by_injection[i]:
                    blank_peaks[method, o["channel_id"]].append(o)
        elif i in failures:
            row["status"] = "read_failed"
        elif not method or str(method).startswith("unverified:"):
            row["status"] = "unverified_method"
        elif not register:
            row["status"] = "missing_target_ions"
        else:
            row["status"] = "missing_target_channel"
            targets = {}
            for target, by_sign in register.items():
                if any(len(by_sign[s]) > 1 for s, _ in SIGNS):
                    row["target_statuses"][target] = "ambiguous_target_masses"
                    row.setdefault("ambiguous_target_masses", {})[target] = {
                        s: sorted(by_sign[s]) for s, _ in SIGNS}
                else:
                    targets[target] = tuple(next(iter(by_sign[s]), None) for s, _ in SIGNS)
            for aliases in resolved_targets(targets, acquired[i], registered_transitions(batch, sample)):
                substrate = json.dumps(conditions[i].get("substrate_id"), ensure_ascii=False, sort_keys=True)
                contexts[reaction, method, substrate, tuple(aliases), targets[aliases[0]]][i] = sample
    groups = []
    for (reaction, method, substrate, aliases, masses), scope in sorted(contexts.items()):
        target = aliases[0] if len(aliases) == 1 else " / ".join(aliases)
        selected, paired = {}, []
        for i in scope:
            transitions = registered_transitions(batch, scope[i])[aliases[0]]
            channel_states, evidence, eligible = [], {}, []
            for (sign, label), mass in zip(SIGNS, masses):
                state, details = channel_sampling(intervals[i], sign, mass, transitions)
                channel_states.append(state)
                evidence[label] = {"status": state, **details}
                matching = details["channel_ids"] if state == "acquired" else []
                channel_peaks = [o for o in by_injection[i] if o["channel_id"] in matching]
                selected.update((o["observation_id"], o) for o in channel_peaks)
                eligible.append(channel_peaks)
            rows[i]["sampling_evidence"][target] = evidence
            pairs, ambiguous = paired_peaks(*eligible)
            paired.extend(pairs)
            paired_ids = {o["observation_id"] for pair in pairs for o in pair}
            for k, side in enumerate(eligible):
                other = channel_states[1 - k]
                for o in side:
                    oid = o["observation_id"]
                    if oid in paired_ids:
                        counterpart = "paired_candidate"
                    elif oid in ambiguous:
                        counterpart = "ambiguous_pair"
                    else:
                        counterpart = other if other != "acquired" else (
                            "unpaired_rt" if eligible[1 - k] else "no_detected_counterpart")
                        rows[i]["single_polarity_observation_ids"].append(oid)
                    annotations[oid].update(dict.fromkeys(aliases, counterpart))
            rows[i]["ambiguous_observation_ids"].extend(sorted(ambiguous))
            coverage_issue = next((s for s in ("missing_target_channel", "target_not_sampled", "insufficient_target_sampling")
                                   if s in channel_states), None)
            rows[i]["target_statuses"][target] = (coverage_issue or ("paired_candidate" if pairs else
                                                  "ambiguous_pair" if ambiguous else "single_polarity_signal" if any(eligible)
                                                  else "single_polarity_no_peak" if "ion_not_registered" in channel_states
                                                  else "no_qualifying_pair"))
        assign_groups(selected, links, GROUP_RT, .3, .98)
        members_by_id = defaultdict(list)
        for p, n in paired:
            members_by_id[p["group_id"], n["group_id"]].append((p, n))
        for _, pairs in sorted(members_by_id.items()):
            members = [measure_member(p, n, samples, observations, by_segment)
                       for p, n in sorted(pairs, key=lambda pair: pair[0]["injection_id"])]
            seed = json.dumps([reaction, method, substrate, target, masses,
                               members[0]["positive_observation_id"], members[0]["negative_observation_id"]])
            group_id = "C-" + sha256(seed.encode()).hexdigest()[:16]
            group = {"group_id": group_id, "reaction_id": reaction, "target_id": target, "method_id": method,
                     "candidate_target_ids": list(aliases), "positive_mz": masses[0], "negative_mz": masses[1],
                     "members": members,
                     "rt_min": median([(p["rt_min"] + n["rt_min"]) / 2 for p, n in pairs])}
            group["blank_observation_ids"] = sorted({blank["observation_id"] for pair in pairs for o in pair
                                                     for blank in blank_peaks[method, o["channel_id"]]
                                                     if abs(blank["aligned_rt_min"] - o["aligned_rt_min"]) <= GROUP_RT})
            group["observed_in_blank"] = bool(group["blank_observation_ids"])
            group["blank_check"] = blank_coverage(pairs, method, samples, intervals, blank_failures)
            finish_group(group, samples, conditions, observations, min_fold)
            for member in members:
                rows[member["injection_id"]]["paired_group_ids"].append(group_id)
            groups.append(group)
    single = single_groups(annotations, observations, samples, conditions, links, by_segment, blank_peaks)
    for group in single:
        for member in group["members"]:
            rows[member["injection_id"]]["single_polarity_group_ids"].append(group["group_id"])
    for row in rows.values():
        states = row["target_statuses"].values()
        if states:
            row["status"] = next(s for s in ("ambiguous_target_masses", "missing_target_ions", "missing_target_channel", "target_not_sampled",
                                             "insufficient_target_sampling", "paired_candidate", "ambiguous_pair",
                                             "single_polarity_signal", "single_polarity_no_peak", "no_qualifying_pair") if s in states)
        row["paired_group_ids"].sort()
        row["ambiguous_observation_ids"] = sorted(set(row["ambiguous_observation_ids"]))
        row["single_polarity_observation_ids"] = sorted(set(row["single_polarity_observation_ids"]))
        row["single_polarity_group_ids"].sort()
    groups.sort(key=lambda g: (g["reaction_id"], g["target_id"], g["method_id"], g["rt_min"], g["group_id"]))
    return {"protocol": PROTOCOL, "status": "evaluated" if contexts else "no_registered_target_ions",
            "parameters": {"pair_rt_min": PAIR_RT, "group_rt_min": GROUP_RT, "edge_fraction": EDGE_FRACTION,
                           "min_leader_fold": min_fold,
                           "peak_source": "all_detected_registered_channel_observations", "mutual_apex_inside_bounds": True},
            "samples": list(rows.values()), "groups": groups, "single_polarity_groups": single,
            "summary": {"injections": len(rows), "paired_injections": sum(bool(r["paired_group_ids"]) for r in rows.values()),
                        "peak_groups": len(groups), "comparable_groups": sum(bool(g["comparisons"]) for g in groups),
                        "single_polarity_groups": len(single),
                        "recurring_single_polarity_groups": sum(g["status"] == "matched_across_injections" for g in single)}}
