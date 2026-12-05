from collections import defaultdict

from canonical import stable_id
from methods.spectra import conclusion, evidence, finite, identifier


def selectors(record, observations):
    anchor=record.get("observation",{})
    if record.get("group_id"):
        return {p["group_id"] for p in observations if p["group_id"]==record["group_id"]}
    if not all(k in anchor for k in ("injection_id","channel_id","apex_coordinate")):
        return set()
    return {p["group_id"] for p in observations if anchor["injection_id"] in (p["injection_id"],p["injection_label"])
            and p["channel_id"]==anchor["channel_id"] and p["apex_coordinate"]==anchor["apex_coordinate"]}


def hypotheses(out,spec,task,method,attachments):
    obs=out["support"]["tracking_observations"]
    grouped=defaultdict(list)
    for p in obs:
        grouped[p["group_id"]].append(p)
    ranking=out["tables"]["isolation_priority"]=[]
    entries=out["tables"]["structural_hypotheses"]=[]
    by_group=defaultdict(list)
    snapshot=attachments.get(method.get("literature_source_id"),{})
    candidates=attachments.get(method.get("candidate_source_id"),{}).get("candidates",[])
    approvals=method.get("approved_candidates",{})
    reviewed=set()
    for c in candidates:
        anchor=c.get("candidate_id")
        if anchor not in approvals:
            continue
        if anchor in reviewed or not approvals[anchor]:
            raise ValueError("duplicate candidate or missing confirmation")
        reviewed.add(anchor)
        selected=selectors(c,obs)
        if len(selected)!=1:
            raise ValueError("approved candidate must identify exactly one measured group")
        gid=selected.pop()
        row={"group_id":gid,"hypothesis_id":stable_id("hypothesis_id",{"group_id":gid,
                "canonical_structure_or_declared_hypothesis_anchor":c.get("smiles") or anchor,
                "transformation_definition_if_applicable":c.get("transformation")}),
             "hypothesis_version":spec.sheet["revision"],"structure":c.get("smiles") or c.get("structure"),
             "support":c.get("support",[]),"conflicts":c.get("conflicts",[]),"discriminator":c.get("discriminator"),
             "candidate_id":anchor,"confirmation_reference":approvals[anchor],"evidence_ids":[]}
        ions=c.get("expected_ions",[])
        matches=[{"peak_id":p["peak_id"],"theoretical_mz":ion["mz"],"measured_mz":p.get("mz")}
                 for p in grouped[gid] for ion in ions if finite(p.get("mz")) and p["polarity"]==ion["polarity"]
                 and abs(p["mz"]-ion["mz"])<=ion["tolerance_mz"]]
        row["measured_ion_matches"]=matches
        by_group[gid].append((row,c))
        entries.append(row)
    if set(approvals)!=reviewed:
        raise ValueError("an approved candidate was absent from the authorized candidate attachment")
    feedback=[]
    for record in attachments.get(method.get("feedback_source_id"),{}).get("identifications",[]):
        ids=selectors(record,obs)
        if len(ids)!=1 or not all(record.get(k) for k in ("sample_or_fraction","structure","technique","reference","date","candidate_id")):
            raise ValueError("identification feedback lacks a unique observation and identification provenance")
        gid=next(iter(ids))
        rows=[r for r,c in by_group[gid] if r["candidate_id"]==record["candidate_id"]]
        verdict=record.get("decision","confirmed")
        if len(rows)!=1 or verdict not in ("confirmed","excluded","unresolved") or rows[0].get("identification_decision"):
            raise ValueError("conflicting or unbound identification feedback")
        rows[0]["identification_decision"]=verdict
        rows[0]["identification_reference"]=record["reference"]
        feedback.append({**record,"group_id":gid})
    snapshot_rows=snapshot.get("records",[])
    score_keys={}
    for gid,peaks in sorted(grouped.items()):
        reaction_peaks=[p for p in peaks if p["role"]=="reaction"]
        if not reaction_peaks:
            continue
        assessments=[]
        for row,c in by_group[gid]:
            if row.get("identification_decision")=="excluded":
                continue
            matches=[s for s in snapshot_rows if s.get("candidate_id")==row["candidate_id"] and
                     all(s.get(k) is not None for k in ("query","date","database","hits","compound_precedent","transformation_precedent","basis"))]
            if len(matches)==1:
                assessments.append(matches[0])
        novelty="unassessed"
        precedent,transformation="not_assessed","not_assessed"
        if assessments and len(assessments)==sum(r.get("identification_decision")!="excluded" for r,c in by_group[gid]):
            precedents={r["compound_precedent"] for r in assessments}
            trans={r["transformation_precedent"] for r in assessments}
            precedent=next(iter(precedents)) if len(precedents)==1 else "inconclusive"
            transformation=next(iter(trans)) if len(trans)==1 else "inconclusive"
            classes={method.get("novelty_rules",{}).get(r["compound_precedent"]+"|"+r["transformation_precedent"]) for r in assessments}
            if len(classes)==1 and classes <= {"high","medium","low"}:
                novelty=next(iter(classes))
        isolation=method.get("isolation",{})
        samples={identifier(i):i for i in spec.samples}
        feasible=[]
        measured=[]
        for pk in reaction_peaks:
            others=[q for q in obs if q["injection_id"]==pk["injection_id"] and q["channel_id"]==pk["channel_id"] and q["peak_id"]!=pk["peak_id"]]
            resolution=None
            if others:
                nearest=min(others,key=lambda p:(abs(pk["rt_min"]-p["rt_min"]),p["peak_id"]))
                width=pk["right_rt_min"]-pk["left_rt_min"]+nearest["right_rt_min"]-nearest["left_rt_min"]
                if width>0:
                    resolution=2*abs(pk["rt_min"]-nearest["rt_min"])/width
            amount=samples[pk["injection_id"]].get("available_amount_mg")
            rec={"injection_id":pk["injection_id"],"peak_id":pk["peak_id"],"area":pk["area"],"available_amount_mg":amount,"neighbor_resolution":resolution}
            measured.append(rec)
            if (all(finite(isolation.get(k)) for k in ("min_area","min_resolution","min_amount_mg")) and
                    finite(rec["area"]) and finite(amount) and rec["area"]>=isolation["min_area"] and amount>=isolation["min_amount_mg"] and
                    (finite(resolution) and resolution>=isolation["min_resolution"] or not others and isolation.get("isolated_trace_basis")) and not pk["area_flags"]):
                feasible.append(rec)
        feasible.sort(key=lambda r:(-r["area"],r["injection_id"]))
        isolability="feasible" if feasible else ("temporarily_unavailable" if isolation and all(finite(r["available_amount_mg"]) for r in measured) else "unassessed")
        selected=feasible[0] if feasible else None
        provisional=not assessments or any(not r.get("professional_database") for r in assessments)
        priority={"group_id":gid,"rank":None,"compound_precedent":precedent,"transformation_precedent":transformation,
                  "expected_novelty":novelty,"novelty_basis":[r["basis"] for r in assessments] or ["authorized_precedent_evidence_missing"],
                  "isolability":isolability,"isolation_sample":selected["injection_id"] if selected else None,
                  "sample_rationale":measured,"provisional":provisional,"hypothesis_version":spec.sheet["revision"]}
        ranking.append(priority)
        confirmed=[r["hypothesis_id"] for r,c in by_group[gid] if r.get("identification_decision")=="confirmed"]
        priority["confirmed_hypotheses"]=confirmed
        priority["isolation_status"]="identified" if confirmed else "under_evaluation"
        if novelty!="unassessed" and isolability!="unassessed" and not confirmed:
            score_keys[gid]=({"high":0,"medium":1,"low":2}[novelty],int(not feasible),-(selected["area"] if selected else 0))
        compatible_rows=by_group[gid]
        for pk in sorted(reaction_peaks,key=lambda p:p["peak_id"]):
            inj=samples[pk["injection_id"]]
            curve=spec.curve(inj,pk["channel_id"])
            panels=[spec.panel(inj,pk["channel_id"],"local_trace",[pk],[pk["left_rt_min"],pk["right_rt_min"]])]
            for key,role,xunit in (("mass_spectra","mass_spectrum","m/z"),("pda_spectra","uv_spectrum","nm"),("msms_spectra","msms_spectrum","m/z")):
                spectrum=curve.get(key,{}).get(str(pk["apex_coordinate"]["value"]))
                if spectrum:
                    panels.append({"role":role,"label":role,"x":spectrum.get("mz",spectrum.get("wavelength_nm",curve.get("pda_axis_nm"))),"y":spectrum["intensity"],"x_unit":xunit,"y_unit":curve.get("unit"),"peaks":[]})
            for row,c in compatible_rows:
                panels.append({"role":"structure","label":c["candidate_id"],"smiles":c.get("smiles"),"status":"provided" if c.get("smiles") else "structure_drawing_unavailable"})
            details={"status":novelty,"provisional":provisional,"group":gid,
                     "candidates":[{k:r.get(k) for k in ("candidate_id","support","conflicts","discriminator","measured_ion_matches")} for r,c in compatible_rows]}
            eid=evidence(out,task,inj,"structure_hypotheses",panels,details,[gid,pk["peak_id"]])
            for row,c in compatible_rows:
                row["evidence_ids"].append(eid)
            priority.setdefault("evidence_ids",[]).append(eid)
    ranked=sorted(score_keys,key=lambda gid:(score_keys[gid],gid))
    for row in ranking:
        if row["group_id"] in score_keys:
            row["rank"]=1+sum(score_keys[g]<score_keys[row["group_id"]] for g in ranked)
    ranking.sort(key=lambda r:(r["rank"] is None,r["rank"] or 0,r["group_id"]))
    for r in ranking:
        verdict=r["rank"] or "—"
        conclusion(out,task,"evidence" if r["rank"] else "pending","isolation_priority",
                {k:r[k] for k in ("group_id","rank","expected_novelty","isolability","provisional")},
                f"{r['group_id']}，预期新颖性 {r['expected_novelty']}，可分离性 {r['isolability']}，排名 {verdict}。",
                f"{r['group_id']}, expected novelty {r['expected_novelty']}, isolability {r['isolability']}, rank {verdict}.",r["evidence_ids"])
    history=[]
    for sid in method.get("history_source_ids",[]):
        for rec in attachments.get(sid,{}).get("observations",[]):
            match=[]
            evaluated=False
            if all(rec.get(k) is not None for k in ("method_id","relative_is_rt_min","observed_mz","channel_id")):
                for pk in obs:
                    i=next(i for i in spec.samples if identifier(i)==pk["injection_id"])
                    standard=i.get("history_is_rt_min")
                    if not finite(standard) or not finite(pk.get("observed_mz")):
                        continue
                    if pk["method_id"]!=rec["method_id"] or pk["channel_id"]!=rec["channel_id"]:
                        continue
                    if rec.get("uv_spectrum") and not pk.get("uv_spectrum"):
                        continue
                    evaluated=True
                    if (abs(pk["rt_min"]-standard-rec["relative_is_rt_min"])<=method["history_rt_tolerance_min"] and
                            abs(pk["observed_mz"]-rec["observed_mz"])<=method["history_mz_tolerance"]):
                        if rec.get("uv_spectrum"):
                            from track_features import uv_similarity
                            similarity=uv_similarity(rec["uv_spectrum"],pk.get("uv_spectrum"))
                            if similarity is None or similarity<method["history_uv_similarity"]:
                                continue
                        match.append(pk["peak_id"])
                status="candidate" if len(match)==1 else ("ambiguous" if match else ("no_supported_match" if evaluated else "not_evaluable"))
            else:
                status="not_evaluable"
            history.append({"history_source":sid,"observation":rec,"status":status,"matched_peaks":sorted(match)})
    out["support"].update(identification_feedback=feedback,historical_matches=history,authorized_precedents=snapshot_rows)
    conclusion(out,task,"conclusions","hypothesis_summary",{"groups":len(ranking),"approved_candidates":len(entries),"ranked":len(ranked)},
               f"已评估 {len(ranking)} 个峰组和 {len(entries)} 个获准候选，{len(ranked)} 个峰组得到排序。",
               f"Assessed {len(ranking)} groups and {len(entries)} approved candidates; {len(ranked)} groups could be ranked.")
