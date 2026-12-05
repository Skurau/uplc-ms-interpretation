from collections import defaultdict
from math import fsum

from methods.spectra import base, conclusion, detector, evidence, finite, polarity


def compatible(a, b, method):
    if not a or not b or detector(a) != detector(b) or not a.get("unit") or a["unit"] != b.get("unit"):
        return False
    if detector(a) == "uv":
        w = a.get("actual_wavelength_nm", a.get("wavelength_nm"))
        requested=method.get("requested_wavelength_nm")
        registered=a.get("requested_wavelength_nm")
        return (finite(w) and w == b.get("actual_wavelength_nm", b.get("wavelength_nm")) and
                (requested is None or registered==requested or w==requested or method.get("actual_wavelength_nm")==w))
    return (detector(a) == "ms_eic" and polarity(a) in ("positive", "negative") and polarity(a) == polarity(b)
            and bool(a.get("function_id")) and (a["function_id"] == b.get("function_id") or bool(method.get("cross_function_validation_ref"))))


def good(peak):
    return finite(peak.get("area")) and peak["area"] > 0 and not peak.get("area_flags")


def quantify(out, spec, task, method, attachments):
    rows = out["tables"]["known_target"] = []
    for template in sorted(method["targets"], key=lambda t: t["target_id"]):
        local = []
        for inj in spec.samples:
            target = dict(template)
            for choice in method.get("scoped_values",[]):
                scope=choice["scope"]
                if (scope.get("target_id",target["target_id"])==target["target_id"] and
                    scope.get("channel_id",target["channel_id"])==target["channel_id"] and
                    scope.get("injection_id",inj["injection_id"])==inj["injection_id"]):
                    target[choice["field"]]=choice["value"]
            channel, standard = target["channel_id"], target["is_channel_id"]
            a, b = spec.curve(inj, channel), spec.curve(inj, standard)
            tid = target["target_id"]
            p, p_read = spec.in_window(inj, channel, target["rt_window_min"], target=tid)
            s, s_read = spec.in_window(inj, standard, target["is_rt_window_min"], target=target["primary_is"])
            row = {**base(inj), "target_id": tid, "analyte_trace": channel, "is_trace": standard,
                   "primary_is": target["primary_is"], "read_status": p_read, "detector": detector(a or {}),
                   "quant_wavelength_nm": target.get("requested_wavelength_nm"),
                   "actual_wavelength_nm": (a or {}).get("actual_wavelength_nm", (a or {}).get("wavelength_nm")),
                   "area_unit": (a["unit"] + " min") if a and a.get("unit") else None, "relative_yield": None, "yield": None,
                   "response_ratio": None, "quant_result": "withheld", "evidence_grade": "D",
                   "assignment_status": "unassigned", "integration_status": "not_processed",
                   "review_status": "not_reliably_quantifiable", "detection_status": "inconclusive"}
            has_is = len(s) == 1 and good(s[0])
            if has_is:
                row.update(is_rt_min=s[0]["rt_min"], is_area=s[0]["area"])
            if inj["role"] not in ("target", "standard", "reaction_control"):
                row.update(quant_result="not_applicable", reason="control_role", review_status="not_applicable")
            elif p_read != "available" or s_read != "available":
                row["reason"] = "target_or_internal_standard_channel_unavailable"
            elif len(p) > 1:
                row.update(assignment_status="ambiguous", reason="competing_target_peaks", detection_status="detected",
                           review_status="pending_review", integration_status="unresolved_overlap")
            elif not has_is or not compatible(a, b, target):
                row.update(reason="invalid_internal_standard_or_incompatible_channel", detection_status="detected" if p else "inconclusive")
            elif not p:
                checks = target.get("negative_evidence", {})
                covered = spec.covered(inj, channel, target["rt_window_min"])
                for probe in checks.get("additional_channels", []):
                    others, state = spec.in_window(inj, probe["channel_id"], probe["rt_window_min"], target=tid)
                    covered &= state == "available" and not others and spec.covered(inj, probe["channel_id"], probe["rt_window_min"])
                if covered and checks.get("method_capability_ref") and checks.get("coverage_basis_ref"):
                    row.update(quant_result="reliable_negative", response_ratio=0., detection_status="not_detected",
                               assignment_status="not_applicable", integration_status="not_applicable", review_status="valid",
                               evidence_grade="B", reason="validated_negative_method")
                else:
                    row["reason"] = "negative_evidence_incomplete"
            elif p[0]["peak_id"] == s[0]["peak_id"]:
                row.update(reason="target_and_internal_standard_same_observation", assignment_status="ambiguous")
            else:
                pk = p[0]
                row.update(detection_status="detected", assignment_status="supported", target_rt_min=pk["rt_min"])
                if good(pk):
                    row.update(quant_result="reliable", integration_status="reliable", review_status="valid",
                               target_area=pk["area"], response_ratio=pk["area"]/s[0]["area"], evidence_grade="B", reason=None)
                elif pk.get("area_flags") and "neighboring_peaks_unresolved" not in pk["area_flags"] and pk["area"] and target.get("provisional_area_ref"):
                    row.update(quant_result="provisional", integration_status="provisional", review_status="pending_review",
                               target_area=pk["area"], response_ratio=pk["area"]/s[0]["area"], evidence_grade="C", reason=pk["area_flags"])
                else:
                    row.update(integration_status="unresolved_overlap" if pk["area_flags"] else "below_reliable_integration",
                               reason=pk["area_flags"] or "no_reliable_integral")
            panels = [spec.panel(inj, channel, "target", p, target["rt_window_min"]),
                      spec.panel(inj, standard, "internal_standard", s, target["is_rt_window_min"])]
            extra=[]
            for role,ch,items in (("target_uv_spectrum",channel,p),("is_uv_spectrum",standard,s)):
                if detector(spec.curve(inj,ch) or {})=="uv" and len(items)==1:
                    extra.append(spec.spectrum(inj,ch,role,items[0],"pda_spectra"))
            if detector(a or {})=="ms_eic" and polarity(a or {}) in ("positive","negative") and len(p)==1:
                prefix="target_pos" if polarity(a)=="positive" else "target_neg"
                extra.append(spec.spectrum(inj,channel,prefix+"_spectrum",p[0],"mass_spectra"))
            for companion in target.get("evidence_channels", []):
                item=companion if isinstance(companion,dict) else {"channel_id":companion,"role":"corroborating_trace"}
                ch,role=item["channel_id"],item["role"]
                candidates=(spec.in_window(inj,ch,item["rt_window_min"])[0] if item.get("rt_window_min") else spec.find(inj,ch)[0])
                extra.append(spec.panel(inj,ch,role,candidates,item.get("rt_window_min")))
                if role.endswith("_eic") and len(candidates)==1:
                    extra.append(spec.spectrum(inj,ch,role[:-4]+"_spectrum",candidates[0],"mass_spectra"))
            eid = evidence(out, task, inj, "known_target", panels + extra, {"status": row["quant_result"], "reason": row["reason"],
                           "assignment_reference": target["assignment_reference"], "target": tid,
                           "candidate_peak_ids": [pk["peak_id"] for pk in p], "response_ratio": row["response_ratio"]}, [tid])
            row["evidence_ids"] = [eid]
            local.append(row)
        normalize(out, local, template, spec)
        calibrate(out, local, template, attachments)
        for r in local:
            value = r["response_ratio"]
            label = r["injection_label"]
            text = format(value, ".8g") if value is not None else "—"
            conclusion(out, task, "evidence" if value is not None else "pending", "target_response",
                       {"injection_id": r["injection_id"], "target_id": r["target_id"], "response_ratio": value, "status": r["quant_result"],
                        "reason": r["reason"], "relative_yield": r["relative_yield"], "yield": r["yield"]},
                       f"{label}，{r['target_id']}，响应比 {text}（{r['quant_result']}）。",
                       f"{label}, {r['target_id']}, response ratio {text} ({r['quant_result']}).", r["evidence_ids"])
        rows.extend(local)
    counts = {s: sum(r["quant_result"] == s for r in rows) for s in ("reliable","reliable_negative","provisional","withheld")}
    conclusion(out, task, "conclusions", "quantitation_summary", counts,
               f"可靠定量 {counts['reliable']} 条，可靠阴性 {counts['reliable_negative']} 条，暂定响应 {counts['provisional']} 条，暂缓 {counts['withheld']} 条。",
               f"Reliable {counts['reliable']}, reliable negatives {counts['reliable_negative']}, provisional {counts['provisional']}, withheld {counts['withheld']}.")


def normalize(out, rows, target, spec):
    criteria = target.get("normalization", {})
    for pid in sorted({r["plate_id"] for r in rows if r.get("plate_id")}):
        targets = [r for r in rows if r["plate_id"] == pid and r["role"] == "target"]
        groups = defaultdict(list)
        by_anchor = {i["injection_id"]: i for i in spec.samples}
        for r in targets:
            inj = by_anchor[r["injection_label"]]
            groups[(inj.get("method_group", inj.get("method_id", target.get("method_group"))),r["detector"],r["actual_wavelength_nm"],
                    r["area_unit"],r["primary_is"],r["analyte_trace"],r["is_trace"])].append(r)
        members = criteria.get("plate_members", {}).get(pid, [])
        if not members or set(members) != {r["injection_label"] for r in targets} or not criteria.get("qualification_reference"):
            continue
        for key, subset in groups.items():
            if not key[0]:
                continue
            eligible = [r for r in subset if r["quant_result"] in ("reliable", "reliable_negative")]
            if not eligible:
                continue
            maximum = max(r["response_ratio"] for r in eligible)
            if maximum == 0 and len(eligible) != len(subset):
                continue
            for r in eligible:
                r["relative_yield"] = r["response_ratio"] / maximum if maximum else 0.
            out["support"]["normalization"].append({"plate_id": pid, "target_id": target["target_id"], "method_group": list(key),
                "eligible": [r["injection_id"] for r in eligible], "maximum": maximum,
                "maximizers": [r["injection_id"] for r in eligible if r["response_ratio"] == maximum]})


def calibrate(out, rows, target, attachments):
    cal = target.get("calibration", {})
    if not cal:
        return
    data = attachments.get(cal.get("source_id"), {})
    labels = data.get("measurements", []) if isinstance(data, dict) else []
    by_label = {r["injection_label"]: r for r in rows if r["quant_result"] in ("reliable","reliable_negative") and r["role"] == "target"}
    pairs, sample_ids = [], set()
    for lab in labels:
        r = by_label.get(lab.get("injection_id"))
        if not r or lab.get("target_id") != target["target_id"] or lab.get("primary_is") != target["primary_is"]:
            continue
        if not lab.get("spectrum_reference") or lab.get("unit") not in ("%", "1") or not finite(lab.get("yield")):
            continue
        if lab.get("sample_id") != r["sample_label"] or r["sample_id"] in sample_ids:
            raise ValueError("invalid or repeated independent NMR calibration sample")
        sample_ids.add(r["sample_id"])
        pairs.append((r["response_ratio"], lab["yield"]/(100 if lab["unit"] == "%" else 1), r["injection_id"]))
    if len(pairs) < 2 or len({p[0] for p in pairs}) < 2 or not cal.get("compatibility_reference"):
        return
    x, y, _ = zip(*pairs)
    xbar, ybar = fsum(x)/len(x), fsum(y)/len(y)
    if cal.get("model", "linear_intercept") == "through_origin":
        if not cal.get("origin_reference"):
            raise ValueError("through-origin calibration requires a basis")
        slope, intercept = fsum(a*b for a,b in zip(x,y))/fsum(a*a for a in x), 0.
    else:
        slope = fsum((a-xbar)*(b-ybar) for a,b in zip(x,y))/fsum((a-xbar)**2 for a in x)
        intercept = ybar - slope*xbar
    residuals = [b-(slope*a+intercept) for a,b in zip(x,y)]
    ss = fsum((b-ybar)**2 for b in y)
    accepted = bool(cal.get("validation_reference")) and finite(cal.get("max_abs_residual")) and max(map(abs,residuals)) <= cal["max_abs_residual"]
    out["support"]["calibration"].append({"target_id":target["target_id"], "source_id":cal["source_id"], "pairs":pairs,
        "slope":slope,"intercept":intercept,"r_squared":1-fsum(v*v for v in residuals)/ss if ss else None,
        "residuals":residuals,"range":[min(x),max(x)],"accepted":accepted})
    if accepted:
        for r in by_label.values():
            if r["primary_is"]==target["primary_is"] and r["is_trace"]==target["is_channel_id"] and r["analyte_trace"]==target["channel_id"] and min(x) <= r["response_ratio"] <= max(x):
                r["yield"] = slope*r["response_ratio"]+intercept
