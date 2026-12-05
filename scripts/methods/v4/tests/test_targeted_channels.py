import json
from pathlib import Path
import struct
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from acquisition_channels import auto_functions, native_candidate_plan
from candidate_comparison import channel_sampling
from extract_features import dac_traces, extract
from targeted_channels import targeted_spec


class TargetedWatersTests(unittest.TestCase):
    def test_verified_native_acquisition_without_eligible_windows_keeps_injection(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "native.json").write_text(json.dumps({"format": "waters-dac-candidate-eic-v1",
                "functions": [{"function": 1, "type": "Scan", "polarity": "+"}], "curves": [],
                "limitations": ["F1 has target windows outside the acquired m/z range."]}), encoding="utf-8")
            result = extract({"samples": [{"injection_id": "I", "method_id": "M", "data_file": "native.json",
                                           "format": "dac", "functions": []}]}, root)
            self.assertEqual([s["injection_id"] for s in result["inputs"]], ["I"])
            self.assertFalse(result["failures"])
            self.assertFalse(result["coverage"])

    def test_native_candidate_windows_follow_blank_method_and_registered_standard(self):
        sample = {"reaction_id": "R", "method_id": "LC", "role": "reaction"}
        blank = {"method_id": "LC", "role": "reagent_blank"}
        batch = {"samples": [sample, {**sample, "reaction_id": "S", "method_id": "LC2"}, blank],
                 "reactions": {"R": {"product": {"mz_positive": 152.1, "mz_negative": 150.1},
                                     "internal_standard": {"mz_positive": 99.9}},
                               "S": {"product": {"mz_positive": 202.1}}}}
        self.assertEqual(native_candidate_plan(batch, blank)["masses"], {"+": [100, 152], "-": [150]})

    def test_native_header_keeps_sir_mrm_selection_and_absent_window(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "native.json"
            f = {"function": 1, "type": "MRM", "polarity": "+", "chromatogram_channels": 2}
            spec = {"function": 1, "detector": "MS", "polarity": "+", "transitions": [
                {"precursor_mz": 200., "product_mz": 95.}]}
            curves = [{"function": 1, "channel_index": i, "precursor_mz": 200., "product_mz": mz,
                       "times": [1, 2, 3], "scans": [1, 2, 3], "signal": [1, 5, 0]}
                      for i, mz in enumerate((85., 95.), 1)]
            data = {"format": "waters-dac-candidate-eic-v1", "functions": [f], "curves": curves,
                    "limitations": []}
            path.write_text(json.dumps(data))
            chosen, _ = auto_functions(path, None, {"functions": [spec]}, {})
            self.assertEqual(chosen, [spec])
            self.assertEqual(list(dac_traces(path, None, chosen))[0][0]["product_mz"], 95.)
            data.update(functions=[{"function": 1, "type": "Scan", "polarity": "+"}], curves=[],
                        limitations=["F1 has target windows outside the acquired m/z range."])
            path.write_text(json.dumps(data))
            chosen, warnings = auto_functions(path, None, {}, {})
            self.assertEqual(chosen, [])
            self.assertEqual(warnings, data["limitations"])
            result = extract({"samples": [{"injection_id": "I", "method_id": "LC", "format": "dac",
                                           "path": path.name, "functions": chosen}]}, Path(folder))
            self.assertFalse(result["failures"] or result["observations"] or result["coverage"])
            self.assertEqual(len(result["inputs"]), 1)

    def test_scan_polarity_from_acquisition_is_preserved_and_conflicts_stop(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "scan.json"
            path.write_text(json.dumps({"functions": [{"function": 1, "type": "Scan", "polarity": "-"}],
                                        "curves": [{"function": 1, "channel": 113, "times": [1, 2, 3],
                                                    "signal": [0, 9, 0]}]}))
            spec = {"function": 1, "detector": "MS", "polarity": "unknown", "masses": [113]}
            self.assertEqual(list(dac_traces(path, None, [spec]))[0][0]["polarity"], "-")
            with self.assertRaisesRegex(ValueError, "Polarity mismatch"):
                list(dac_traces(path, None, [{**spec, "polarity": "+"}]))

    def test_sir_and_distinct_mrm_transitions_use_actual_channel_points(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            functions = [{"function": 1, "type": "MRM", "polarity": "+", "scans": 4, "chromatogram_channels": 2},
                         {"function": 2, "type": "SIR", "polarity": "-", "scans": 4, "chromatogram_channels": 1}]
            curves = [{"function": 1, "channel_index": i, "precursor_mz": 201.1, "product_mz": q3,
                       "times": [1, 2, 3, 4], "scans": [1, 2, 3, 4], "signal": [0, 20 * i, 1, 0]}
                      for i, q3 in enumerate((99., 102.), 1)]
            curves.append({"function": 2, "channel_index": 1, "channel": 199.2, "times": [2, 3, 4, 5],
                           "scans": [3, 4, 5, 6], "signal": [0, 25, 1, 0]})
            path = root / "head.json"
            path.write_text(json.dumps({"curves": curves, "functions": functions}))
            specs, _ = auto_functions(path, None, {}, {})
            traces = list(dac_traces(path, None, specs))
            self.assertEqual([trace[3][1] for trace in traces], [20, 40, 25])
            self.assertEqual(traces[-1][1:3], ([3, 4, 5, 6], [2, 3, 4, 5]))
            coverage = [{**meta, "status": "acquired"} for meta, *_ in traces]
            reg = [{"precursor_mz": 201.1, "product_mz": 102., "polarity": "+"}]
            self.assertEqual(channel_sampling(coverage, "+", 201.1)[0], "missing_target_channel")
            self.assertEqual(channel_sampling(coverage, "+", 201.1, reg)[1]["channel_ids"], [traces[1][0]["channel_id"]])
            self.assertEqual(channel_sampling(coverage, "-", 199.2)[0], "acquired")
            mrm = {"function": 1, "detector": "MS", "polarity": "+", "transitions": reg}
            self.assertEqual(list(dac_traces(path, None, [mrm]))[0][3], [0, 40, 1, 0])
            with self.assertRaisesRegex(ValueError, "Polarity mismatch"):
                list(dac_traces(path, None, [{**mrm, "polarity": "-"}]))

    def test_identical_profile_with_different_measured_transitions_is_not_duplicate(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            sir = {"function": 1, "type": "SIR", "polarity": "+", "scans": 3, "chromatogram_channels": 1}
            uv = {"function": 2, "type": "Diode Array", "scans": 3}
            specs = [targeted_spec(sir), {"function": 2, "detector": "UV", "wavelengths_nm": [254]}]
            samples = []
            for name, intensity in (("one", 50), ("two", 60)):
                curve = {"function": 1, "channel_index": 1, "channel": 144.4, "times": [1, 2, 3],
                         "scans": [1, 2, 3], "signal": [1, intensity, 1]}
                (root / (name + ".json")).write_text(json.dumps({"functions": [sir, uv], "curves": [curve]}))
                (root / (name + ".bin")).write_bytes(b"".join(
                    struct.pack("<iififf", 2, i, i, 1, 254, value) for i, value in enumerate((1, 9, 1), 1)))
                samples.append({"injection_id": name, "method_id": "M", "format": "dac", "functions": specs,
                                "data_file": name + ".json", "profile": name + ".bin"})
            result = extract({"samples": samples}, root)
            self.assertEqual(result["failures"], [])
            self.assertEqual(len(result["coverage"]), 4)
            (root / "two.json").write_bytes((root / "one.json").read_bytes())
            self.assertEqual({f["status"] for f in extract({"samples": samples}, root)["failures"]}, {"duplicate_export"})
