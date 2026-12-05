from collections import defaultdict

from canonical import stable_id
from methods.spectra import GROUP_RT, identifier
from methods.screening import offset
from methods.tracking import compare, response


def candidate_trends(out,spec,method):
    rows = out["tables"].setdefault("condition_trends",[])
    samples = {i["injection_id"]:i for i in spec.samples}
    buckets = defaultdict(list)
    for member in out["support"]["candidate_areas"]:
        buckets[member["substrate_id"],member["mass_group_id"],member["channel_id"]].append(member)
    for (substrate,mg,ch), hits in sorted(buckets.items()):
        times = [r["peak"]["rt_min"]-offset(samples[r["injection"]]) for r in hits]
        if max(times)-min(times)>GROUP_RT or len({r["injection"] for r in hits})!=len(hits):
            continue
        gids=sorted(r["peak"]["peak_id"] for r in hits)
        gid=stable_id("group_id",{"grouping_method_family":"candidate-shape-v4","sorted_unique_member_peak_ids":gids,
            "group_scope":{"mass_group_id":mg,"substrate_id":substrate,"channel_id":ch}})
        cells={}
        for r in hits:
            inj=samples[r["injection"]]
            value,basis,unit,_=response(spec,inj,ch,r["peak"],method)
            cells[identifier(inj)]={"matrix_status":"quantified" if value is not None else "detected_unquantifiable",
                "comparable_response":value,"response_unit":unit}
        group={"group_id":gid,"trace":ch,"response_basis":basis,"response_unit":unit}
        scope=[i for i in spec.samples if i.get("role")=="target" and (i.get("substrate_id") or i.get("conditions",{}).get("substrate_id"))==substrate]
        rows.extend(compare(method,cells,scope,group,"theoretical_target"))
        leader=None
        if (len(hits)==len(scope) and len(hits)>1 and method.get("min_leader_fold",0)>1
                and all(r["blank"] in ("assessed_clear","passes_batch_rule") for r in hits)
                and all(v["comparable_response"] is not None for v in cells.values())):
            ranking=sorted(((c["comparable_response"],i) for i,c in cells.items()),reverse=True)
            # Every candidate condition must be comparable with the leading condition.
            pairs=[r for r in rows if r["group_id"]==gid and ranking[0][1] in r["injections_a"]+r["injections_b"]
                   and r["fold_b_over_a"] is not None]
            if len(pairs)==len(scope)-1 and ranking[1][0]>0 and ranking[0][0]/ranking[1][0]>=method["min_leader_fold"]:
                leader=ranking[0][1]
        out["support"].setdefault("candidate_leaders",[]).append({**group,"leader":leader,"minimum_fold":method.get("min_leader_fold")})
