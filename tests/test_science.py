from copy import deepcopy
import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from science import analyze, method_problems


def trace(channel, peaks, detector="MS", polarity="+", mass=100):
    t=[i*.005 for i in range(601)]
    return {"channel_id":channel,"function_id":"F","detector":detector,"polarity":polarity,"unit":"AU",
            "rt_min":t,"coordinates":list(range(1,len(t)+1)),"coordinate_kind":"point_index","center_mz":mass,
            "actual_wavelength_nm":254 if detector=="UV" else None,
            "intensity":[sum(h*math.exp(-((x-rt)/.025)**2/2) for rt,h in peaks) for x in t]}


def inj(i,role="target"):
    return {"injection_id":i,"stable_injection_id":i,"sample_id":i,"condition_id":i,"plate_id":"P","role":role,
            "method_id":"M","conditions":{"substrate_id":"S", "base":i}}


def params():
    return {"channels":["pos"],"rt_window_min":[.5,2.5],"rt_tolerance_min":.03,"mz_tolerance":.3,
            "uv_similarity":.98,"raw_area_comparability_ref":"task_sheet#method","fold_limits":[.5,2.]}


def run(task,method,samples,curves,extras=None,overrides=None):
    sheet={"batch_id":"batch","revision":1,"tasks":[{"task_id":task,"scope":{},"method":method,"source_ids":list(extras or {})}],"injections":samples,
           "sources":[{"source_id":k,"kind":"candidate_list" if k=="candidates" else "calibration"} for k in (extras or {})],
           "boundary_overrides":overrides or []}
    return analyze(sheet,{"injections":samples,"attachments":extras or {}},curves)


class ScienceTests(unittest.TestCase):
    def test_known_target_and_normalization(self):
        t={"target_id":"product","primary_is":"standard","channel_id":"uv","is_channel_id":"uv","rt_window_min":[.7,1.3],
           "is_rt_window_min":[1.7,2.3],"assignment_reference":"task_sheet#std-run","method_group":"M",
           "normalization":{"plate_members":{"P":["A","B"]},"qualification_reference":"task_sheet#plate-map"}}
        c={"A":{"uv":trace("uv",[(1,100),(2,200)],"UV")},"B":{"uv":trace("uv",[(1,200),(2,200)],"UV")}}
        out=run("known_target",{"targets":[t]},[inj("A"),inj("B")],c)
        a,b=out["tables"]["known_target"]
        self.assertAlmostEqual(a["response_ratio"],.5)
        self.assertAlmostEqual(b["relative_yield"],1.)
        self.assertIsNone(b["yield"])
        c["B"]["uv"]=trace("uv",[(.88,50),(1.12,100),(2,200)],"UV")
        b=run("known_target",{"targets":[t]},[inj("A"),inj("B")],c)["tables"]["known_target"][1]
        self.assertEqual(b["assignment_status"],"ambiguous")
        self.assertIsNone(b["response_ratio"])

    def test_plate_coverage_and_reliable_zero(self):
        t={"target_id":"P","primary_is":"IS","channel_id":"uv","is_channel_id":"uv","rt_window_min":[.7,1.3],
           "is_rt_window_min":[1.7,2.3],"assignment_reference":"task_sheet#std-run","method_group":"M",
           "negative_evidence":{"coverage_basis_ref":"task_sheet#negative","method_capability_ref":"task_sheet#method"},
           "normalization":{"plate_members":{"P":["A","B"]},"qualification_reference":"task_sheet#plate-map"}}
        samples=[inj("A"),inj("B")]
        c={i["injection_id"]:{"uv":trace("uv",[(2,200)],"UV")} for i in samples}
        rows=run("known_target",{"targets":[t]},samples,c)["tables"]["known_target"]
        self.assertEqual([r["relative_yield"] for r in rows],[0.,0.])
        self.assertFalse(any(r.get("target_area") is not None for r in rows))
        t["normalization"]["plate_members"]["P"].append("C")
        self.assertIsNone(run("known_target",{"targets":[t]},samples,c)["tables"]["known_target"][0]["relative_yield"])

    def test_candidate_blank_and_counting(self):
        ions=[{"channel_id":c,"polarity":p,"theoretical_mz":m,"rt_window_min":[.7,1.3]} for c,p,m in (("pos","positive",100),("neg","negative",98))]
        method={"mass_groups":[{"ions":ions,"structures":["structure A","structure B"]}],"sample_blank_fold":3}
        samples=[inj("A"),inj("B"),inj("X","analytical_blank")]
        c={i["injection_id"]:{ch:trace(ch,[(1,h)] if h else [],polarity=sign,mass=mass)
                            for ch,sign,mass in (("pos","+",100),("neg","-",98))} for i,h in zip(samples,[100,50,0])}
        out=run("candidate_comparison",method,samples,c)["support"]["candidate_statistics"]
        self.assertEqual((out["qualified"],out["background_subset"],out["substrate_denominator"]),(["S"],["S"],1))
        self.assertEqual(len(out["supported_mass_groups"]),1)
        out=run("candidate_comparison",method,samples[:2],c)["support"]["candidate_statistics"]
        self.assertEqual(out["background_subset"],[])
        c["A"].pop("neg")
        out=run("candidate_comparison",method,samples[:1],c)["support"]["candidate_statistics"]
        self.assertEqual(out["partial_only"],["S"])
        self.assertEqual(out["qualified"],[])

    def test_tracking_full_precision_and_coverage(self):
        samples=[inj("A"),inj("B")]
        curves={i["injection_id"]:{"pos":trace("pos",[(1,h)])} for i,h in zip(samples,[100,199.6])}
        out=run("feature_tracking",params(),samples,curves)
        r=out["tables"]["condition_trends"][0]
        self.assertAlmostEqual(r["fold_b_over_a"],1.996)
        self.assertEqual(r["trend"],"below_screening_threshold")
        curves["B"]["pos"]=trace("pos",[])
        r=run("feature_tracking",params(),samples,curves)["tables"]["condition_trends"][0]
        self.assertEqual(r["trend"],"detected_a_only")
        self.assertIsNone(r["fold_b_over_a"])
        del curves["B"]["pos"]
        r=run("feature_tracking",params(),samples,curves)["tables"]["condition_trends"][0]
        self.assertEqual(r["trend"],"not_comparable")

    def test_structure_only_replays_tracking_and_binds_approved_candidate(self):
        p=params()
        m={"tracking":p,"candidate_source_id":"candidates","approved_candidates":{"C1":"task_sheet#confirmation"}}
        c={"candidate_id":"C1","smiles":"CCO","observation":{"injection_id":"A","channel_id":"pos",
                    "apex_coordinate":{"kind":"point_index","value":201}}}
        extras={"candidates":{"candidates":[c,{"candidate_id":"not approved"}]}}
        result=run("structure_hypothesis",m,[inj("A")],{"A":{"pos":trace("pos",[(1,100)])}},extras)
        self.assertEqual(result["task_ids"],["feature_tracking","structure_hypothesis"])
        self.assertEqual(len(result["tables"]["structural_hypotheses"]),1)
        self.assertIsNone(result["tables"]["isolation_priority"][0]["rank"])
        self.assertTrue(result["tables"]["structural_hypotheses"][0]["evidence_ids"])

    def test_boundary_identity_and_units(self):
        p=params()
        s=[inj("A")]
        c={"A":{"pos":trace("pos",[(1,100)])}}
        original=run("feature_tracking",p,s,c)["tables"]["peak_observations"][0]
        override={"scope":{"injection_id":"A","channel_id":"pos"},"boundaries":{"left":190,"right":212,"unit":"point_index"},"reference":"manual"}
        changed=run("feature_tracking",p,s,c,overrides=[override])["tables"]["peak_observations"][0]
        self.assertEqual(original["peak_id"],changed["peak_id"])
        self.assertNotEqual(original["peak_area"],changed["peak_area"])
        override["boundaries"]["unit"]="scan_index"
        with self.assertRaises(ValueError):
            run("feature_tracking",p,s,c,overrides=[override])

    def test_cached_science_replays_and_changed_curve_recomputes(self):
        samples=[inj("A")]
        method=params()
        c={"A":{"pos":trace("pos",[(1,100)])}}
        first=run("feature_tracking",method,samples,c)
        sheet={"batch_id":"batch","revision":2,"tasks":[{"task_id":"feature_tracking","scope":{},"method":method}]}
        intake={"injections":samples,"prior_peak_extraction":first["support"]["peak_extraction"]}
        with patch("methods.spectra.pick",side_effect=AssertionError("unexpected recalculation")):
            replay=analyze(sheet,intake,c)
        self.assertEqual(replay["tables"],first["tables"])
        c["A"]["pos"]=trace("pos",[(1,20)])
        changed=analyze(sheet,intake,c)
        self.assertNotEqual(first["tables"]["peak_observations"][0]["peak_area"],changed["tables"]["peak_observations"][0]["peak_area"])

    def test_pda_spectrum_shared_wavelength_axis_and_failed_channel(self):
        c=trace("uv",[(1,100),(2,200)],"UV")
        c["pda_axis_nm"]=[220,240,254]
        c["pda_spectra"]={str(i):{"intensity":[v/3,v/2,v]} for i,v in zip(c["coordinates"],c["intensity"])}
        target={"target_id":"P","primary_is":"IS","channel_id":"uv","is_channel_id":"uv","rt_window_min":[.7,1.3],
                "is_rt_window_min":[1.7,2.3],"assignment_reference":"task_sheet#std"}
        out=run("known_target",{"targets":[target]},[inj("A")],{"A":{"uv":c}})
        panel=next(p for p in out["evidence"][0]["panels"] if p["role"]=="target_uv_spectrum")
        self.assertEqual(panel["x"],c["pda_axis_nm"])
        self.assertEqual(len(panel["y"]),3)
        c["read_error"]="corrupt function"
        row=run("known_target",{"targets":[target]},[inj("A")],{"A":{"uv":c}})["tables"]["known_target"][0]
        self.assertEqual(row["read_status"],"extraction_failed")
        self.assertIsNone(row["response_ratio"])

    def test_independent_nmr_calibration_range(self):
        t={"target_id":"P","primary_is":"IS","channel_id":"uv","is_channel_id":"uv","rt_window_min":[.7,1.3],
           "is_rt_window_min":[1.7,2.3],"assignment_reference":"task_sheet#std","method_group":"M",
           "calibration":{"source_id":"nmr","compatibility_reference":"task_sheet#method",
                          "validation_reference":"task_sheet#acceptance","max_abs_residual":1e-6}}
        c={i:{"uv":trace("uv",[(1,h),(2,100)],"UV")} for i,h in zip("ABCD",[50,100,150,200])}
        extra={"nmr":{"measurements":[{"injection_id":i,"sample_id":i,"primary_is":"IS","target_id":"P",
               "spectrum_reference":"nmr#"+i,"yield":y,"unit":"%"} for i,y in zip("ABC",[10,20,30])]}}
        out=run("known_target",{"targets":[t]},[inj(i) for i in "ABCD"],c,extra)
        self.assertAlmostEqual(out["tables"]["known_target"][1]["yield"],.2)
        self.assertIsNone(out["tables"]["known_target"][3]["yield"])
        self.assertEqual(len(out["support"]["calibration"][0]["residuals"]),3)
