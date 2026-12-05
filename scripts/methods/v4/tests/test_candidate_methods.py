from copy import deepcopy
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from candidate_methods import (RAW_SETTINGS, apply_normalizers, run_candidate_methods,
                               shape_pick, summarize_agreement)


class FixedMethodTests(unittest.TestCase):
    def test_same_substrate_requires_same_injection_target_and_both_apexes(self):
        rows = [{"injection_id": i, "conditions": {"substrate_id": "S"}, "status": "paired_candidate"}
                for i in ("A", "B")]
        def make(method, inj, target, times):
            observations = [{"observation_id": method+sign, "channel_id": sign, "rt_min": t}
                            for sign, t in zip("+-", times)]
            group = {"group_id": method, "target_id": target, "reaction_id": "R", "comparisons": [],
                     "members": [{"injection_id": inj, "positive_observation_id": method+"+",
                                  "negative_observation_id": method+"-"}]}
            return {"samples": rows, "groups": [group]}, observations
        raw, ro = make("raw", "A", "P1", (1., 1.002))
        for inj, target, times, expected in [
            ("B", "P1", (1., 1.002), False), ("A", "P2", (1., 1.002), False),
            ("A", "P1", (1.001, 1.013), False), ("A", "P1", (1.004, 1.007), True)]:
            with self.subTest(inj=inj, target=target, times=times):
                rev, bo = make("B", inj, target, times)
                result = summarize_agreement(raw, ro, rev, bo)
                self.assertEqual(result["summary"]["concordant_substrates"], int(expected))
                self.assertEqual(result["summary"]["raw_substrates"], 1)
                self.assertEqual(result["summary"]["reviewed_substrates"], 1)
        bo[0]["channel_id"] = "unrelated"
        self.assertFalse(summarize_agreement(raw, ro, rev, bo)["matches"])

    def test_normalizer_requires_registered_window_or_exact_observation(self):
        sample = {"reaction_id": "R", "injection_id": "I", "method_id": "M"}
        batch = {"samples": [sample], "reactions": {"R": {"product": {"mz_positive": 300.},
                 "internal_standard": {"status": "used", "name": "IS", "mz_positive": 200., "addition_id": "Q"}}}}
        refs = [{"observation_id": f"R{i}", "injection_id": "I", "channel_id": "std", "rt_min": t,
                 "peak_intensity": h, "area": h, "area_flags": []}
                for i, (h, t) in enumerate(((30., 1.0), (10., 1.05)))]
        cov = [{"injection_id": "I", "detector": "MS", "polarity": "+", "channel_id": channel,
                "status": "acquired", "mz": mass} for channel, mass in (("std", 200.), ("target", 300.))]
        peaks = {"observations": refs, "coverage": cov}
        self.assertFalse(apply_normalizers(deepcopy(batch), peaks, True)[0]["eligible"])
        batch["reactions"]["R"]["internal_standard"]["rt_window_min"] = [.9, 1.1]
        self.assertFalse(apply_normalizers(deepcopy(batch), peaks, False)[0]["eligible"])
        self.assertEqual(apply_normalizers(deepcopy(batch), peaks, True)[0]["observation_id"], "R0")
        refs[0]["area_flags"] = ["elevated_integration_endpoint"]
        self.assertFalse(apply_normalizers(deepcopy(batch), peaks, True)[0]["eligible"])

    def test_same_ion_target_standard_is_explicitly_normalized(self):
        sample = {"reaction_id": "R", "injection_id": "I"}
        batch = {"samples": [sample], "reactions": {"R": {"product": {"mz_positive": 200.},
                 "internal_standard": {"name": "IS", "mz_positive": 200., "rt_window_min": [.9, 1.1],
                                       "addition_id": "dose"}}}}
        peaks = {"coverage": [{"channel_id": "x", "injection_id": "I", "detector": "MS", "polarity": "+",
                               "status": "acquired", "mz": 200.}],
                 "observations": [{"injection_id": "I", "channel_id": "x", "observation_id": "1",
                                   "peak_intensity": 20, "rt_min": 1., "area": 10}]}
        self.assertTrue(apply_normalizers(batch, peaks, True)[0]["eligible"])
        self.assertEqual(sample["normalizers"]["x"]["observation_id"], "1")

    def test_only_real_adjacent_scans_support_a_reviewed_peak(self):
        t = np.arange(201)*.0025
        y = np.zeros(201)
        y[100] = 100
        meta = {"channel_id": "x", "detector": "MS", "polarity": "+", "index_kind": "scan"}
        coverage, peaks = shape_pick(meta, np.arange(1,202), t, y, None, {})
        self.assertEqual(coverage["status"], "acquired")
        self.assertFalse(peaks)
        y[:] = 1 + 100*np.exp(-.5*((t-.25)/.01)**2)
        coverage, peaks = shape_pick(meta, np.arange(1,202), t, y, None, {})
        self.assertEqual(len(peaks), 1)
        p = peaks[0]
        a, b = p["left_scan"]-1, p["right_scan"]-1
        sl = slice(a,b+1)
        expected = y[sl] - np.interp(t[sl], t[[a,b]], y[[a,b]])
        self.assertAlmostEqual(p["area"], np.sum(.5*(expected[1:]+expected[:-1])*np.diff(t[sl])))
        self.assertEqual(p["raw_apex_intensity"], y[100])

    def test_run_both_methods_rejects_custom_detection_as_scientific_override(self):
        t = np.arange(201)*.0025
        f = np.exp(-.5*((t-.25)/.01)**2)
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            for idx, amp in enumerate((15., 30.)):
                curves = [{"function": fn, "channel": mz, "times": t.tolist(), "signal": (1+amp*f).tolist(),
                           "scans": list(range(1,202))} for fn, mz in ((1,200), (2,198))]
                document = {"curves": curves, "functions": [{"function": fn, "type": "Scan", "polarity": sign}
                                                            for fn, sign in ((1,"+"),(2,"-"))]}
                (root/f"{idx}.json").write_text(json.dumps(document), encoding="utf8")
            samples = [{"injection_id": str(i), "method_id": "M", "sample_id": str(i), "reaction_id": "R",
                        "format": "dac", "data_file": f"{i}.json", "substrate_id": "S", "conditions": {"additive": a},
                        "functions": [{"function": fn,"detector": "MS","polarity": sign,"masses":[mass]}
                                      for fn,sign,mass in ((1,"+",200),(2,"-",198))]} for i,a in enumerate(("A","B"))]
            batch = {"samples": samples, "reactions":{"R":{"product":{"mz_positive":200., "mz_negative":198.}}},
                     "detection":{"MS":{"min_width_scans":100.}}}
            _, comparison = run_candidate_methods(batch, root)
        agree = comparison["method_agreement"]
        self.assertEqual(agree["parameters"]["raw"]["min_width_scans"], RAW_SETTINGS["min_width_scans"])
        self.assertEqual(agree["summary"]["concordant_substrates"], 1)
        self.assertEqual(len(agree["matches"]), 2)
        self.assertEqual(batch["detection"]["MS"]["min_width_scans"], 100.)
