from collections import defaultdict
from math import floor

from canonical import stable_id
from methods.spectra import (GROUP_RT, PAIR_RT, RAW_SETTINGS, SHAPE_SETTINGS, base, conclusion,
                            detector, evidence, finite, identifier, paired_peaks, polarity)
from methods.quantitation import good


def ion_channel_matches(curve, ion):
    if not curve or detector(curve) != "ms_eic" or polarity(curve) != ion["polarity"]:
        return False
    if ion.get("acquisition") == "waters_nominal":
        nominal = floor(ion["theoretical_mz"] + .5)
        return curve.get("center_mz") == nominal and curve.get("extraction_window_mz") == [nominal-.5, nominal+.5]
    if "transition" in ion:
        return curve.get("transition") == ion["transition"]
    return True


def assess_background(spec, inj, ions, members, method):
    controls = []
    imethod = inj.get("method_group") or inj.get("method_id")
    threshold = method.get("sample_blank_fold")
    for ref in spec.samples:
        if ref["role"] not in ("analytical_blank", "reaction_control"):
            continue
        if not imethod or (ref.get("method_group") or ref.get("method_id")) != imethod:
            continue
        for ion, pk in zip(ions, members):
            ch = ion["channel_id"]
            t = pk["rt_min"]
            delta = offset(inj) - offset(ref)
            rt = [t - delta - GROUP_RT, t - delta + GROUP_RT]
            peaks, status = spec.in_window(ref, ch, rt, family="shape", registered=True)
            valid = status == "available" and ion_channel_matches(spec.curve(ref,ch), ion) and spec.covered(ref,ch,rt)
            area = peaks[0]["area"] if len(peaks) == 1 and good(peaks[0]) else None
            fold = pk["area"]/area if area and good(pk) else None
            state = "inconclusive"
            if valid:
                if not peaks:
                    state = "assessed_clear"
                elif finite(fold) and finite(threshold):
                    state = "passes_batch_rule" if fold >= threshold else "below_batch_rule"
                else:
                    state = "coincident"
            controls.append({"sample":identifier(inj),"control":identifier(ref),"role":ref["role"], "channel_id":ch,
                "sample_area":pk["area"],"control_area":area,"control_peak_ids":[p["peak_id"] for p in peaks],
                "sample_over_control":fold,"status":state,"rt_window_min":rt})
    blanks = [r for r in controls if r["role"] == "analytical_blank"]
    if not blanks:
        return "not_assessed", controls
    statuses = {r["status"] for r in blanks}
    for state in ("inconclusive","below_batch_rule","coincident","passes_batch_rule","assessed_clear"):
        if state in statuses:
            return state, controls


def offset(inj):
    a = inj.get("rt_alignment", {})
    return a["offset_min"] if a.get("reference") and finite(a.get("offset_min")) else 0.


def screening(out, spec, task, method):
    result_rows = out["tables"]["target_injections"] = []
    summary_rows = out["tables"]["substrate_summary"] = []
    registry, observed, stats = {}, [], defaultdict(list)
    for entry in method["mass_groups"]:
        ions = sorted(entry["ions"], key=lambda ion:(ion["polarity"] == "negative",ion["channel_id"]))
        signature = sorted({ion["channel_id"] for ion in ions})
        gid = stable_id("mass_group_id", {"ion_measurement_definition": method.get("ion_measurement_definition","registered-physical-channels-v1"),
                                       "sorted_indistinguishable_mass_channels":signature})
        group = registry.setdefault(gid, {"registrations":[]})
        group["registrations"].append({**entry,"ions":ions})
    for inj in spec.samples:
        substrate = inj.get("substrate_id") or inj.get("conditions",{}).get("substrate_id")
        per, used_groups, structures, peak_ids, rts, refs = [], set(), set(), set(), [], []
        for gid, group in sorted(registry.items()):
            applicable = [e for e in group["registrations"] if not e.get("substrate_ids") or substrate in e["substrate_ids"]]
            if not applicable:
                continue
            entry, = applicable[:1]
            ions = entry["ions"]
            local_structures = sorted({s for e in applicable for s in e.get("structures",[])})
            results, hits, read, panels = {}, {}, [], []
            for kind in ("raw","shape"):
                sets = []
                for ion in ions:
                    ch = ion["channel_id"]
                    peaks, state = spec.in_window(inj, ch, ion["rt_window_min"], family=kind, registered=True)
                    if not ion_channel_matches(spec.curve(inj,ch), ion) or not spec.covered(inj,ch,ion["rt_window_min"]):
                        peaks, state = [], ("not_acquired" if state == "available" else state)
                    read.append(state)
                    sets.append(peaks)
                    if kind == "shape":
                        panels.append(spec.panel(inj, ch, ion["polarity"], peaks))
                hits[kind] = sets
                if len(ions) == 2:
                    pairs, ambiguous = paired_peaks(*sets)
                else:
                    pairs, ambiguous = [(p,) for p in sets[0]], set()
                results[kind] = {"pairs":[[p["peak_id"] for p in pair] for pair in pairs],
                                 "ambiguous":sorted(ambiguous),"match":pairs[0] if len(pairs)==1 and not ambiguous else ()}
            a,b = (results[k]["match"] for k in ("raw","shape"))
            agree = bool(a and b and all(x["channel_id"] == y["channel_id"] and abs(x["rt_min"]-y["rt_min"])<=PAIR_RT for x,y in zip(a,b)))
            if agree and len(ions)==2:
                status = "dual_method_dual_polarity"
            elif agree and method.get("single_polarity_rule") == "both_methods_unique" and len(ions)==1:
                status = "single_polarity_qualified"
            elif any(peaks for sets in hits.values() for peaks in sets):
                status = "partial_evidence"
            elif all(s == "available" for s in read):
                status = "no_qualifying_signal"
            else:
                status = "inconclusive"
            if inj["role"] != "target":
                status = "not_applicable"
            background, ctrls = assess_background(spec,inj,ions,b,method) if agree and inj["role"]=="target" else ("not_assessed",[])
            all_peaks = {p["peak_id"]:p for sets in hits.values() for peaks in sets for p in peaks}
            details = {"status":status,"mass_group_id":gid,"theoretical_ions":ions,"structures":local_structures,
                       "raw_pairs":results["raw"]["pairs"],"shape_pairs":results["shape"]["pairs"],
                       "raw_apex_rt_min":[p["rt_min"] for peaks in hits["raw"] for p in peaks],
                       "shape_apex_rt_min":[p["rt_min"] for peaks in hits["shape"] for p in peaks],
                       "background":background,"controls":ctrls,"candidate_peaks":sorted(all_peaks)}
            if len(ions)==1:
                other = "negative" if ions[0]["polarity"]=="positive" else "positive"
                panels.append(spec.panel(inj,None,other))
            eid = evidence(out,task,inj,"theoretical_ions",panels,details,[gid])
            refs.append(eid)
            entry_row = {**details,"injection_id":identifier(inj),"substrate_id":substrate,"evidence_ids":[eid]}
            observed.append(entry_row)
            per.append(entry_row)
            used_groups.add(gid)
            structures.update(local_structures)
            peak_ids.update(all_peaks)
            rts.extend(p["rt_min"] for p in all_peaks.values())
            if status in ("dual_method_dual_polarity","single_polarity_qualified") and b:
                out["support"]["candidate_areas"].extend({"mass_group_id":gid,"injection":inj["injection_id"],
                    "substrate_id":substrate,"peak":p,"channel_id":ion["channel_id"],"blank":background}
                    for ion,p in zip(ions,b) if good(p))
        priority = ("dual_method_dual_polarity","single_polarity_qualified","partial_evidence","inconclusive","no_qualifying_signal","not_applicable")
        status = next((s for s in priority if any(r["status"] == s for r in per)), "not_applicable")
        backgrounds = sorted({r["background"] for r in per if r["status"] in priority[:2]})
        if not refs:
            refs = [evidence(out,task,inj,"screening_coverage",[],{"status":status,"reason":"no_applicable_mass_group"})]
        result_rows.append({**base(inj),"substrate_id":substrate,"screen_result":status,"mass_group_ids":sorted(used_groups),
                   "structures":sorted(structures),"peak_ids":sorted(peak_ids),"peak_rt_list_min":sorted(set(rts)),
                   "polarity":method.get("polarity","both"),"read_status":"extraction_failed" if inj["injection_id"] in spec.errors else
                   ("available" if spec.curves.get(inj["injection_id"]) else "not_acquired"),
                   "background_status":backgrounds[0] if len(backgrounds)==1 else ("inconclusive" if backgrounds else "not_assessed"),
                   "reaction_control_result":[c for r in per for c in r["controls"] if c["role"]=="reaction_control"],
                   "basis":"dual-polarity-candidates-v4","evidence_ids":refs})
        if inj["role"]=="target":
            stats[substrate].append((inj,per))
    supported_groups, cleared_groups, main, partial, clear = set(),set(),[],[],[]
    for sub, obs in sorted(stats.items(),key=lambda item:str(item[0])):
        qualified, clean, partial_inj, groups, conditions = set(),set(),set(),set(),set()
        for inj, results in obs:
            for r in results:
                if r["status"] in ("dual_method_dual_polarity","single_polarity_qualified"):
                    qualified.add(identifier(inj)); groups.add(r["mass_group_id"]); conditions.add(base(inj)["condition_id"])
                    if r["background"] in ("assessed_clear","passes_batch_rule"):
                        clean.add(identifier(inj)); cleared_groups.add(r["mass_group_id"])
                elif r["status"]=="partial_evidence":
                    partial_inj.add(identifier(inj))
        if qualified:
            main.append(sub)
        elif partial_inj:
            partial.append(sub)
        if clean:
            clear.append(sub)
        supported_groups.update(groups)
        summary_rows.append({"substrate_id":sub,"screen_result":next((r["status"] for _,rr in obs for r in rr if r["status"] in ("dual_method_dual_polarity","single_polarity_qualified")),
            "partial_evidence" if partial_inj else ("inconclusive" if any(r["status"]=="inconclusive" for _,rr in obs for r in rr) else "no_qualifying_signal")),
            "qualifying_conditions":sorted(c for c in conditions if c),"qualifying_injections":sorted(qualified),
            "background_qualified_injections":sorted(clean),"partial_injections":sorted(partial_inj-qualified),"mass_group_ids":sorted(groups)})
    tested = {r["mass_group_id"] for r in observed if r["status"] != "not_applicable"}
    values = {"substrate_denominator":len(stats),"mass_group_denominator":len(tested),"qualified":main,"partial_only":partial,
              "supported_mass_groups":sorted(supported_groups),"background_subset":clear,"background_mass_groups":sorted(cleared_groups)}
    out["support"].update(candidate_records=observed,candidate_statistics=values, protocol={"id":"dual-polarity-candidates-v4",
        "agreement":"same-injection-dual-method-v1","raw":RAW_SETTINGS,"shape":SHAPE_SETTINGS,"pair_rt_min":PAIR_RT,"group_rt_min":GROUP_RT})
    conclusion(out,task,"conclusions","candidate_counts",values,
        f"达标底物 {len(main)}/{len(stats)}（{', '.join(map(str,main)) or '无'}），支持的质量组 {len(supported_groups)}/{len(tested)}。经背景筛查的底物 {len(clear)}/{len(stats)}，质量组 {len(cleared_groups)}/{len(tested)}。仅部分证据底物：{', '.join(map(str,partial)) or '无'}。",
        f"Qualified substrates {len(main)}/{len(stats)} ({', '.join(map(str,main)) or 'none'}), supported mass groups {len(supported_groups)}/{len(tested)}. Background-qualified substrates {len(clear)}/{len(stats)}, mass groups {len(cleared_groups)}/{len(tested)}. Partial-only substrates: {', '.join(map(str,partial)) or 'none'}.")
