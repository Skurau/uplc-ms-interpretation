from collections import defaultdict
from itertools import combinations
from statistics import mean, median, stdev

from canonical import stable_id
from methods.spectra import assign_groups, base, conclusion, detector, evidence, finite, identifier, polarity
from methods.quantitation import compatible, good
from methods.screening import offset


def response(spec, inj, channel, peak, method):
    c = spec.curve(inj, channel)
    is_def = method.get("normalizers", {}).get(channel)
    basis = "internal_standard_ratio" if is_def else "raw_area"
    unit = "1" if is_def else (c["unit"] + " min" if c.get("unit") else None)
    if not c.get("unit"):
        return None,basis,unit,"unit_unverified"
    if not good(peak):
        return None,basis,unit,"unreliable_integral"
    if is_def:
        peaks, _ = spec.in_window(inj,is_def["channel_id"],is_def["rt_window_min"],target=is_def["primary_is"])
        if len(peaks)!=1 or not good(peaks[0]) or not compatible(c,spec.curve(inj,is_def["channel_id"]),is_def) or peaks[0]["peak_id"]==peak["peak_id"]:
            return None,basis,unit,"invalid_internal_standard"
        return peak["area"]/peaks[0]["area"],basis,unit,None
    if not (method.get("raw_area_comparability_ref") or inj.get("comparison_set")):
        return None,basis,unit,"preparation_comparability_unverified"
    return peak["area"],basis,unit,None


def compare(method, cells, samples, group, source):
    policy=method.get("repeat_policy",{})
    if policy.get("aggregation")=="paired":
        key=policy["pairing_key"]
        subsets=defaultdict(list)
        for inj in samples:
            if inj.get(key) is not None:
                subsets[inj[key]].append(inj)
        if not subsets or any(i.get(key) is None for i in samples if i["role"]=="target"):
            return _compare(method,cells,samples,group,source)
        result=[]
        for pair_key, members in sorted(subsets.items(),key=lambda e:str(e[0])):
            comparisons=_compare(method,cells,members,group,source)
            for row in comparisons:
                row["basis"]["pairing_key"]=key
                row["basis"]["pair"]=pair_key
            result.extend(comparisons)
        if result:
            return result
    return _compare(method,cells,samples,group,source)


def _compare(method, cells, samples, group, source):
    by_cond = defaultdict(list)
    for i in samples:
        if i["role"] == "target":
            by_cond[base(i)["condition_id"]].append(i)
    refs = set(method.get("reference_conditions", []))
    rows = []
    for a,b in combinations(sorted(k for k in by_cond if k),2):
        ia,ib = by_cond[a],by_cond[b]
        ca,cb = ia[0].get("conditions",{}),ib[0].get("conditions",{})
        factors = set(ca)|set(cb)
        diffs = sorted(k for k in factors if ca.get(k)!=cb.get(k))
        if a not in refs and b not in refs and (len(diffs)!=1 or set(ca)!=set(cb) or any(ca[k] is None or cb[k] is None for k in ca)):
            continue
        if b in refs and a not in refs:
            a,b,ia,ib = b,a,ib,ia
        all_a = [cells[identifier(i)] for i in ia if identifier(i) in cells]
        all_b = [cells[identifier(i)] for i in ib if identifier(i) in cells]
        if len(all_a)!=len(ia) or len(all_b)!=len(ib):
            continue
        def aggregate(items, injections):
            if len(items)==1:
                return items[0]
            policy=method.get("repeat_policy",{})
            if (policy.get("aggregation") in ("mean","median") and policy.get("missing")=="require_all" and
                    all(c["matrix_status"]=="quantified" and finite(c["comparable_response"]) for c in items) and
                    all(i.get(policy["pairing_key"]) is not None for i in injections)):
                ids=[i[policy["pairing_key"]] for i in injections]
                eligible=(len(set(ids))==1 if policy["level"]=="technical" else len(set(ids))==len(injections))
                if eligible:
                    summarize=mean if policy["aggregation"]=="mean" else median
                    return {"matrix_status":"quantified","comparable_response":summarize(c["comparable_response"] for c in items)}
            return {"matrix_status":"inconclusive","comparable_response":None}
        left,right = aggregate(all_a,ia),aggregate(all_b,ib)
        x,y = left["comparable_response"],right["comparable_response"]
        l,r = left["matrix_status"],right["matrix_status"]
        trend,fold,reason = "not_comparable",None,None
        units = {v["response_unit"] for v in all_a+all_b}
        compatible_prep = (not any(i.get("comparison_set") for i in ia+ib) or len({i.get("comparison_set") for i in ia+ib})==1)
        for attr in ("injection_volume_ul","dilution_factor","preparation_id"):
            if any(i.get(attr) is not None for i in ia+ib):
                compatible_prep &= len({i.get(attr) for i in ia+ib})==1
        loq = method.get("loq",{}).get(group["trace"])
        if not compatible_prep or len(units)!=1:
            reason="incompatible_preparation_units_or_method"
        elif finite(x) and finite(y) and x>0 and (loq is None or (loq.get("unit")==group["response_unit"] and min(x,y)>=loq["value"])):
            fold = y/x
            limits = method.get("fold_limits")
            if limits:
                trend = "screened_increase" if fold>=limits[1] else ("screened_decrease" if fold<=limits[0] else "below_screening_threshold")
            else:
                reason="threshold_unconfirmed"
        elif (l,r) in (("quantified","not_detected"),("not_detected","quantified")):
            trend = "detected_a_only" if r=="not_detected" else "detected_b_only"
            lod = method.get("lod",{}).get(group["trace"],{})
            if lod.get("validation_reference") and lod.get("capability_reference") and lod.get("unit")==group["response_unit"] and max(v for v in (x,y) if v is not None)>=lod["value"]:
                trend="disappearance_supported" if r=="not_detected" else "appearance_supported"
        elif l==r=="not_detected":
            trend="neither_detected"
        else:
            reason="unresolved_repeat_pairing" if len(ia)>1 or len(ib)>1 else "ambiguous_missing_or_unquantifiable"
        rsd={}
        for side, group_samples, observed in (("a",ia,all_a),("b",ib,all_b)):
            reps=defaultdict(list)
            for sample,cell in zip(group_samples,observed):
                key=sample.get("technical_repeat_group") or sample.get("technical_replicate_set")
                if key and finite(cell["comparable_response"]):
                    reps[key].append(cell["comparable_response"])
            rsd[side]={k:stdev(vals)/mean(vals) for k,vals in reps.items() if len(vals)>1 and mean(vals)>0}
        rows.append({**group,"peak_group_source":source,"condition_a":a,"condition_b":b,
            "injections_a":[identifier(i) for i in ia],"injections_b":[identifier(i) for i in ib],
            "response_a":x,"response_b":y,"detection_a":l,"detection_b":r,"trend":trend,"fold_b_over_a":fold,
            "basis":{"changed_factors":diffs, "contrast":"B/A","loq":loq or "qualified_baseline_integration",
                     "technical_rsd":rsd,"repeat_policy":method.get("repeat_policy")},"reason":reason})
    return rows


def tracking(out,spec,task,method):
    obs = {}
    task_rows = out["tables"]["peak_observations"] = []
    matrix = out["tables"]["detection_matrix"] = []
    trends = out["tables"].setdefault("condition_trends",[])
    by_stable = {identifier(i):i for i in spec.samples}
    rt = method["rt_window_min"]
    for inj in spec.samples:
        for ch in method["channels"]:
            c = spec.curve(inj,ch)
            peaks,_ = spec.in_window(inj,ch,rt)
            for p in peaks:
                value,basis,unit,reason = response(spec,inj,ch,p,method)
                labels = set()
                for ref in method.get("references",[]):
                    if ref["channel_id"]==ch and ref["rt_window_min"][0]<=p["rt_min"]-offset(inj)<=ref["rt_window_min"][1]:
                        labels.add(ref["reference_id"])
                label=next(iter(labels)) if len(labels)==1 else None
                pk = {**p, **base(inj), "channel_id":ch, "detector":"MS" if detector(c)=="ms_eic" else "UV",
                      "role":"reaction" if inj["role"]=="target" else inj["role"],"reference_id":label,
                      "method_id":inj.get("method_id") or inj.get("method_group") or method.get("method_group") or identifier(inj),
                      "polarity":{"positive":"+","negative":"-"}.get(polarity(c),"unknown"),
                      "mz":c.get("observed_mz",c.get("center_mz")),"observed_mz":c.get("observed_mz"),
                      "wavelength_nm":c.get("actual_wavelength_nm",c.get("wavelength_nm")),
                      "substrate_id":inj.get("substrate_id",inj.get("conditions",{}).get("substrate_id")),
                      "reaction_id":inj.get("reaction_id"),"aligned_rt_min":p["rt_min"]-offset(inj),
                      "response_basis":basis,"response_unit":unit,"comparable_response":value,"reason":reason}
                if "uv_spectrum" not in pk and c.get("pda_spectra"):
                    spectrum=c["pda_spectra"].get(str(p["apex_coordinate"]["value"]))
                    if spectrum:
                        pk["uv_spectrum"]={"wavelength_nm":spectrum.get("wavelength_nm",c.get("pda_axis_nm")), "intensity":spectrum["intensity"]}
                obs[p["peak_id"]] = pk
    edges=assign_groups(obs,defaultdict(list),method["rt_tolerance_min"],method["mz_tolerance"],method["uv_similarity"])
    by_group=defaultdict(list)
    for p in obs.values():
        by_group[p["group_id"]].append(p)
    groups=[]
    for peaks in by_group.values():
        ch=peaks[0]["channel_id"]
        gid=stable_id("group_id",{"grouping_method_family":"feature-tracking-v2","sorted_unique_member_peak_ids":sorted(p["peak_id"] for p in peaks),
                             "group_scope":{"channel_id":ch,"method_id":peaks[0]["method_id"]}})
        for p in peaks:
            p["group_id"]=gid
        groups.append((median(p["aligned_rt_min"] for p in peaks), peaks[0].get("mz"),gid,peaks))
    groups.sort(key=lambda t:(t[0],t[1] is None,t[1] or 0,t[2]))
    for idx,(rt0,mz,gid,peaks) in enumerate(groups,1):
        ch=peaks[0]["channel_id"]
        members={p["injection_id"]:p for p in peaks}
        basis=peaks[0]["response_basis"]
        group={"group_id":gid,"trace":ch,"response_basis":basis,"response_unit":peaks[0]["response_unit"]}
        group["display_number"]=idx
        matrix.append(group)
        cells={}
        for iid,inj in by_stable.items():
            p=members.get(iid)
            v=None
            if p:
                if p["match_status"]=="ambiguous":
                    status="ambiguous"
                elif p["comparable_response"] is None:
                    status="detected_unquantifiable"
                else:
                    v,status=p["comparable_response"],"quantified"
            else:
                _, state = spec.find(inj,ch)
                lower,upper=rt0+offset(inj)-method["rt_tolerance_min"],rt0+offset(inj)+method["rt_tolerance_min"]
                if state!="available":
                    status=state
                elif not spec.covered(inj,ch,[lower,upper]):
                    status="out_of_coverage"
                elif (inj.get("method_id") or inj.get("method_group") or method.get("method_group") or iid)!=peaks[0]["method_id"]:
                    status="not_applicable"
                elif p is None and (peaks[0]["match_status"]=="ambiguous" or (peaks[0]["detector"]=="UV" and not peaks[0].get("reference_id") and not peaks[0].get("uv_spectrum"))):
                    status="inconclusive"
                elif peaks[0].get("substrate_id") and inj.get("role")=="target" and (inj.get("substrate_id") or inj.get("conditions",{}).get("substrate_id")) != peaks[0]["substrate_id"]:
                    status="not_applicable"
                else:
                    status="not_detected"
            cell={**group,"injection_id":iid,"matrix_status":status,"comparable_response":v}
            cells[iid]=cell
            out["matrix_cells"].append(cell)
            if p:
                task_rows.append({**base(inj),**group,"peak_id":p["peak_id"],"rt_min":p["rt_min"],"corrected_rt_min":p["aligned_rt_min"],
                      "observed_mz":p["observed_mz"],"peak_area":p["area"],"area_unit":(spec.curve(inj,ch)["unit"]+" min") if spec.curve(inj,ch).get("unit") else None,
                    "comparable_response":v,"read_status":"available","detection_status":"detected","assignment_status":"supported" if p["reference_id"] else "unassigned",
                    "integration_status":"reliable" if good(p) else "below_reliable_integration","review_status":"pending_review" if status!="quantified" else "valid",
                    "grouping_status":"ambiguous" if status=="ambiguous" else ("tentative_link" if p["match_status"]=="singleton" else "unique"),
                    "background_status":"coincident" if any(q["role"]=="analytical_blank" for q in peaks) else
                        ("assessed_clear" if any(by_stable[k]["role"]=="analytical_blank" and c["matrix_status"]=="not_detected" for k,c in cells.items()) else "not_assessed"),
                    "reason":p["reason"],"evidence_ids":[]})
        blanks=[cells[identifier(i)]["matrix_status"] for i in spec.samples if i["role"]=="analytical_blank"]
        if blanks:
            background="coincident" if any(v in ("quantified","detected_unquantifiable") for v in blanks) else ("assessed_clear" if all(v=="not_detected" for v in blanks) else "inconclusive")
            for row in task_rows:
                if row["group_id"]==gid:
                    row["background_status"]=background
        trends.extend(compare(method,cells,spec.samples,group,"unknown_feature"))
    rows_by_inj=defaultdict(list)
    for row in task_rows:
        rows_by_inj[row["injection_id"]].append(row)
    for iid,inj in by_stable.items():
        rows=rows_by_inj[iid]
        panels=[spec.panel(inj,ch,"full_trace",[p for p in obs.values() if p["injection_id"]==iid and p["channel_id"]==ch]) for ch in method["channels"]]
        eid=evidence(out,task,inj,"tracking_full",panels,{"status":"available" if spec.curves.get(inj["injection_id"]) else "unavailable",
            "reason":spec.errors.get(inj["injection_id"]), "groups":sorted({r["group_id"] for r in rows})})
        for r in rows:
            r["evidence_ids"].append(eid)
    for row in trends:
        if row["peak_group_source"]!="unknown_feature" or not(row["injections_a"] and row["injections_b"]):
            continue
        if row["trend"] in ("below_screening_threshold","neither_detected") and row["group_id"] not in method.get("representative_groups",[]):
            continue
        aa, bb = row["injections_a"],row["injections_b"]
        local=[p for p in obs.values() if p["group_id"]==row["group_id"]]
        for a,b in [(a,b) for a in aa for b in bb]:
            span=[min(p["left_rt_min"] for p in local)-method["rt_tolerance_min"],max(p["right_rt_min"] for p in local)+method["rt_tolerance_min"]]
            pp=[spec.panel(by_stable[i],row["trace"],role,[p for p in obs.values() if p["injection_id"]==i and p["channel_id"]==row["trace"] and span[0]<=p["rt_min"]<=span[1]],span)
                for i,role in ((a,"comparison_a"),(b,"comparison_b"))]
            eid=evidence(out,task,by_stable[b],"tracking_comparison",pp,{"status":row["trend"],"reason":row["reason"],"fold_b_over_a":row["fold_b_over_a"]},[a,row["group_id"]])
            row.setdefault("evidence_ids",[]).append(eid)
    out["support"].update(tracking_observations=list(obs.values()),matching_edges=edges)
    conclusion(out,task,"conclusions","tracking_count",{"groups":len(groups),"comparisons":len(trends)},
               f"追踪 {len(groups)} 个峰组，登记 {len(trends)} 项条件比较。",f"Tracked {len(groups)} groups; recorded {len(trends)} condition contrasts.")
    for r in trends:
        if r["peak_group_source"]=="unknown_feature":
            fold=r["fold_b_over_a"]
            value=format(fold,".9g") if fold is not None else "—"
            conclusion(out,task,"evidence" if fold is not None else "pending","condition_contrast",
                       {k:r[k] for k in ("group_id","condition_a","condition_b","trend","fold_b_over_a","reason")},
                       f"{r['group_id']}，B/A {value}（{r['trend']}）。",f"{r['group_id']}, B/A {value} ({r['trend']}).",r.get("evidence_ids",[]))
