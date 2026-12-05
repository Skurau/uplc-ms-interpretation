"""Scientific dispatch for frozen analytical tasks; no file-system discovery."""
from collections import defaultdict

from methods.quantitation import quantify
from methods.screening import screening
from methods.spectra import Spectra, conclusion, finite, window
from methods.tracking import tracking


ORDER = ("known_target", "candidate_comparison", "feature_tracking", "structure_hypothesis")


def configs(sheet):
    tasks = {t["task_id"]: (t.get("method") or t.get("scope",{}).get("method") or {}) for t in sheet["tasks"]}
    if "structure_hypothesis" in tasks and "feature_tracking" not in tasks:
        tasks["feature_tracking"] = tasks["structure_hypothesis"].get("tracking",{})
    return tasks


def method_problems(sheet, attachments):
    problems=[]
    tasks=configs(sheet)
    for task,m in tasks.items():
        def problem(field,why):
            problems.append(({"batch_id":sheet["batch_id"],"task_id":task},field,why))
        if not isinstance(m,dict):
            problem("method","expected a versioned method object")
            continue
        declaration=next((t for t in sheet["tasks"] if t["task_id"]==task),None)
        if declaration is None:
            declaration=next(t for t in sheet["tasks"] if t["task_id"]=="structure_hypothesis")
        permitted=set(declaration.get("source_ids",[]))
        kinds={s["source_id"]:s["kind"] for s in sheet.get("sources",[])}
        for ref in sheet.get("method_refs",[]):
            if ref.get("scope",{}).get("task_id",task)==task and ref.get("attachment_source_id"):
                permitted.add(ref["attachment_source_id"])
        def source(sid,kind):
            if sid not in permitted or kinds.get(sid)!=kind or sid not in attachments:
                problem(kind,"expected a task-authorized "+kind+" JSON attachment: "+str(sid))
        def check_ref(ref):
            owner=ref.get("source_id") if isinstance(ref,dict) else ref.split("#")[0] if isinstance(ref,str) else None
            if owner not in permitted and owner not in ("task_sheet",sheet.get("skill_release",{}).get("release_id")) and not (owner=="original_request" and sheet.get("original_request")):
                problem("reference","unrecognized or unauthorized reference: "+str(ref))
        def refs(obj):
            if isinstance(obj,list):
                for v in obj: refs(v)
            elif isinstance(obj,dict):
                for k,v in obj.items():
                    if k.endswith(("_reference","_ref")) and v:
                        check_ref(v)
                    elif k not in ("questions","tracking"):
                        refs(v)
        refs(m)
        if m.get("repeat_policy"):
            policy=m["repeat_policy"]
            if not isinstance(policy,dict) or policy.get("aggregation") not in ("paired","mean","median") or policy.get("level") not in ("independent","technical") or not policy.get("pairing_key") or policy.get("missing")!="require_all":
                problem("repeat_policy","register level, pairing_key, paired/mean/median aggregation and require_all missing rule")
        for choice in m.get("scoped_values",[]):
            allowed_fields={"primary_is","is_channel_id","is_rt_window_min","rt_window_min","channel_id","assignment_reference","requested_wavelength_nm"}
            scope=choice["scope"]
            if (task!="known_target" or choice["field"] not in allowed_fields or set(scope)-{"task_id","batch_id","target_id","channel_id","injection_id"}
                    or not any(scope.get("target_id",t.get("target_id"))==t.get("target_id") and scope.get("channel_id",t.get("channel_id"))==t.get("channel_id") for t in m.get("targets",[]))):
                problem("scoped_values","no supported consumer for this scoped answer: "+str(scope))
        if task=="known_target":
            targets=m.get("targets")
            if not isinstance(targets,list) or not targets:
                problem("targets","declare target and primary internal standard channels, evidence and RT windows")
                continue
            seen=set()
            for t in targets:
                if not isinstance(t,dict) or not all(t.get(k) for k in ("target_id","primary_is","channel_id","is_channel_id","assignment_reference")):
                    problem("targets","missing target/IS identity, physical channel or assignment reference")
                    continue
                if t["target_id"] in seen or not all(window(t.get(k)) for k in ("rt_window_min","is_rt_window_min")):
                    problem("targets","target IDs must be unique and RT windows ordered in min")
                seen.add(t["target_id"])
                if "requested_wavelength_nm" in t and (not finite(t["requested_wavelength_nm"]) or int(t["requested_wavelength_nm"])!=t["requested_wavelength_nm"]):
                    problem("requested_wavelength_nm","register an integer requested UV wavelength")
                if t.get("calibration"):
                    cal=t["calibration"]
                    source(cal.get("source_id"),"calibration")
                    if not isinstance(attachments.get(cal.get("source_id")),dict) or cal.get("model","linear_intercept") not in ("linear_intercept","through_origin"):
                        problem("calibration","reference a supplied calibration table and supported model")
        elif task=="candidate_comparison":
            gr=m.get("mass_groups")
            if not isinstance(gr,list) or not gr:
                problem("mass_groups","register theoretical monoisotopic ions, structures, acquisition channel and polarity")
                continue
            for g in gr:
                ions=g.get("ions",[]) if isinstance(g,dict) else []
                if not isinstance(g,dict) or not isinstance(g.get("structures"),list) or not g["structures"]:
                    problem("structures","list all compatible structures for the mass group")
                if len(ions) not in (1,2) or len({i.get("polarity") for i in ions})!=len(ions):
                    problem("ions","one physical channel per measured polarity is required for each ion combination")
                for i in ions:
                    if i.get("polarity") not in ("positive","negative") or not finite(i.get("theoretical_mz")) or i["theoretical_mz"]<=0 or not i.get("channel_id") or not window(i.get("rt_window_min")):
                        problem("ions","require ion m/z, polarity, channel ID and RT window")
                if len(ions)==1 and m.get("single_polarity_rule")!="both_methods_unique":
                    problem("single_polarity_rule","confirm the criterion for the acquired single polarity")
            if "sample_blank_fold" in m and (not finite(m["sample_blank_fold"]) or m["sample_blank_fold"]<=0):
                problem("sample_blank_fold","expected positive sample/blank area threshold")
            if any(i.get("role")=="target" and not(i.get("substrate_id") or i.get("conditions",{}).get("substrate_id")) for i in sheet.get("injections",[])):
                problem("substrate_id","each target reaction needs a substrate identity for counting")
        elif task=="feature_tracking":
            if not isinstance(m.get("channels"),list) or not m["channels"] or len(set(m["channels"]))!=len(m["channels"]):
                problem("channels","register distinct measured channels and confirm coverage")
            if not window(m.get("rt_window_min")):
                problem("rt_window_min","register a finite lower and upper RT in min")
            for k in ("rt_tolerance_min","mz_tolerance","uv_similarity"):
                if not finite(m.get(k)) or m[k]<0 or (k=="uv_similarity" and m[k]>1):
                    problem(k,"register a finite validated grouping threshold")
            if "fold_limits" in m and not(window(m["fold_limits"]) and 0<m["fold_limits"][0]<1<m["fold_limits"][1]):
                problem("fold_limits","require positive lower and upper B/A thresholds bracketing one")
            if m.get("representative_ions_only") and not (m.get("coverage_confirmation") and m.get("unsearched_ranges")):
                problem("coverage_confirmation","declare the authorized representative-ion scope and unsearched ranges per injection")
        elif task=="structure_hypothesis":
            for k,kind in (("candidate_source_id","candidate_list"),("literature_source_id","literature_snapshot"),("feedback_source_id","other_authorized")):
                if m.get(k):
                    source(m[k],kind)
            for sid in m.get("history_source_ids",[]):
                source(sid,"history")
            for ref in m.get("approved_candidates",{}).values():
                check_ref(ref)
    return problems


def analyze(sheet,intake_result,curves_by_injection):
    from methods.hypotheses import hypotheses
    from methods.candidate_trends import candidate_trends
    issues=method_problems(sheet,intake_result.get("attachments",{}))
    if issues:
        raise ValueError(f"unresolved scientific method declaration: {issues[0]}")
    spec=Spectra(sheet,intake_result,curves_by_injection)
    methods=configs(sheet)
    out={"tables":{},"conclusions":[],"evidence":[],"matrix_cells":[],"task_ids":[t for t in ORDER if t in methods],
         "support":{"normalization":[],"calibration":[],"candidate_areas":[]}}
    for task in out["task_ids"]:
        method=methods[task]
        requested = next((t for t in sheet["tasks"] if t["task_id"]==task),None)
        scope = requested.get("scope",{}) if requested else next(t["scope"] for t in sheet["tasks"] if t["task_id"]=="structure_hypothesis")
        pool=spec.samples
        spec.samples=[inj for inj in pool if all(inj.get(key,inj.get("conditions",{}).get(key))==scope[key] for key in ("injection_id","sample_id","plate_id","substrate_id") if key in scope)
                      and ("injection_ids" not in scope or inj["injection_id"] in scope["injection_ids"])]
        if task=="known_target":
            quantify(out,spec,task,method,intake_result.get("attachments",{}))
        elif task=="candidate_comparison":
            screening(out,spec,task,method)
            if method.get("compare_conditions"):
                candidate_trends(out,spec,method)
        elif task=="feature_tracking":
            tracking(out,spec,task,method)
        else:
            hypotheses(out,spec,task,method,intake_result.get("attachments",{}))
        channels=sorted({c for inj in spec.samples for c in curves_by_injection.get(inj["injection_id"],{})})
        coverage=method.get("unsearched_ranges",{})
        conclusion(out,task,"scope","analysis_scope",{"injections":len(spec.samples),"channels":channels,"unsearched_ranges":coverage},
                   f"登记进样 {len(spec.samples)} 针，实测通道 {', '.join(channels) or '无'}。" + (f" 未搜索范围 {coverage}。" if coverage else ""),
                   f"Registered {len(spec.samples)} injections; acquired channels {', '.join(channels) or 'none'}." + (f" Unsearched ranges {coverage}." if coverage else ""))
        spec.samples=pool
    if len(spec.used_overrides)!=len(sheet.get("boundary_overrides",[])):
        raise ValueError("a declared boundary override did not match any applicable measured apex")
    out["support"]["peak_extraction"]=spec.audit
    return out
