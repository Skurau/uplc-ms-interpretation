import copy
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from canonical import digest, file_sha256, jcs, load_json
from intake import preflight, read_trace_csv, waters_manifest


class TestIntake(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.release = {"release_id": "example", "release_sha256": "a" * 64}
        self.sheet = {
            "schema_version": "2.0.0", "status": "frozen", "batch_id": "plate",
            "revision": 1, "skill_release": {"release_id": "example", "sha256": "a" * 64},
            "tasks": [{"task_id": "known_target", "scope": {"batch_id": "plate"}, "source_ids": [],
                       "research_question": "measure response", "method": {"method_id": "demo",
                       "method_version": "1"}}], "sources": [], "injections": [],
        }
        for i, well in [(1, "A10"), (2, "A2")]:
            path = self.base / f"{i}.csv"
            path.write_text("rt_min,intensity\n1,2\n", encoding="utf8")
            sid, iid = f"src{i}", f"run{i}"
            self.sheet["sources"].append({"source_id": sid, "kind": "trace_export", "root_id": "data",
                                          "relative_path": path.name, "sha256": file_sha256(path)})
            self.sheet["injections"].append({"injection_id": iid, "acquisition_id": f"acq{i}",
                "sample_id": f"s{i}", "source_id": sid, "conditions": {}, "plate_id": "P",
                "well_id": well, "role": "target", "mapping_ref": "task_sheet#injections"})

    def pre(self, sheet=None):
        return preflight(sheet or self.sheet, {"data": self.base}, self.release)

    def test_portable_order_and_identity(self):
        result = self.pre()
        self.assertTrue(result["ready"], result["issues"])
        self.assertEqual([r["well_id"] for r in result["injections"]], ["A2", "A10"])
        sheet = copy.deepcopy(self.sheet)
        sheet["sources"].reverse()
        sheet["injections"].reverse()
        sheet["sources"][0]["relative_path"] = "copy.csv"
        shutil.copyfile(self.base / "2.csv", self.base / "copy.csv")
        other = self.pre(sheet)
        self.assertEqual(result["input_sha256"], other["input_sha256"])
        self.assertEqual(result["decision"], other["decision"])
        sheet["status"] = "draft"
        self.assertFalse(self.pre(sheet)["ready"])

    def test_registered_raw_only(self):
        raw = self.base / "T.raw"
        raw.mkdir()
        (raw / "_Func001.dat").write_bytes(b"signal")
        original = waters_manifest(raw)
        (raw / "SampleList.xml").write_bytes(b"local")
        actual = waters_manifest(raw)
        self.assertEqual(original["sha256"], actual["sha256"])
        self.assertEqual(2, len(actual["audit"]))
        (raw / "_Func001.dat").write_bytes(b"new signal")
        self.assertNotEqual(original["sha256"], waters_manifest(raw)["sha256"])

    def test_coordinates_missing_and_order(self):
        path = self.base / "trace.csv"
        path.write_text("rt_min,intensity,channel_id\n2,9,P\n1,,N\n1,5,P\n2,3,N\n", encoding="utf8")
        traces = read_trace_csv(path)
        self.assertEqual([2, 1], traces["P"]["rt_min"])
        self.assertEqual([1, 2], traces["N"]["coordinates"])
        self.assertEqual([None, 3], traces["N"]["intensity"])
        self.assertEqual("point_index", traces["N"]["coordinate_kind"])
        path.write_text("rt_min,intensity,scan_index\n1,2,0\n2,3,5\n", encoding="utf8")
        trace = read_trace_csv(path)["single"]
        self.assertEqual(["scan_index", [0, 5]], [trace["coordinate_kind"], trace["coordinates"]])

    def test_answers_regenerated_and_scoped(self):
        self.sheet["injections"][1]["sample_id"] = "s1"
        self.sheet["tasks"][0]["method"]["requires_representative"] = True
        first = self.pre()["questions"]
        self.assertEqual(["select_final_injection"], [q["rule_id"] for q in first])
        def reply(q):
            return {"question_id": q["question_id"], "scope": q["scope"], "answer": {
                "mode": "option", "option_id": q["options"][0]["option_id"]}}
        self.sheet["questions"] = [reply(first[0])]
        following = self.pre()["questions"]
        self.assertEqual(["select_final_injection", "select_representative"], [q["rule_id"] for q in following])
        self.sheet["questions"].append(reply(following[1]))
        final = self.pre()
        self.assertTrue(final["ready"], final["issues"])
        self.sheet["questions"].reverse()
        self.assertEqual(self.pre()["input_sha256"], final["input_sha256"])
        self.sheet["questions"][0]["answer"]["value"] = "other"
        self.assertIn("answer.option_binding", {i["code"] for i in self.pre()["issues"]})
        self.sheet["questions"].append(copy.deepcopy(self.sheet["questions"][0]))
        self.assertIn("answer.duplicate_or_missing_id", {i["code"] for i in self.pre()["issues"]})

    def test_independent_target_questions(self):
        self.sheet["tasks"][0]["method"]["questions"] = [
            {"field": "primary_is", "scope": {"target_id": t, "injection_id": "run1"},
             "options": [{"value": "IS1", "unit": None, "reference": "task_sheet"}]} for t in ("P1", "P2")]
        q1, q2 = self.pre()["questions"]
        self.assertNotEqual(q1["question_id"], q2["question_id"])
        self.sheet["questions"] = [{"question_id": q1["question_id"], "scope": q2["scope"], "answer": {
            "mode": "option", "option_id": q1["options"][0]["option_id"]}}]
        self.assertIn("answer.scope_or_shape", {i["code"] for i in self.pre()["issues"]})

    def test_missing_classes_and_bin(self):
        path = self.base / "finite.csv"
        path.write_text("rt_min,intensity,wavelength_nm\n0,nan,254.25\n1,inf,254.25\n2,-inf,254.25\n",
                        encoding="utf8")
        trace = read_trace_csv(path)["single"]
        self.assertEqual([None] * 3, trace["intensity"])
        self.assertEqual(["nan", "positive_infinity", "negative_infinity"],
                         [r["class"] for r in trace["missing_records"]])
        self.assertEqual(254.25, trace["actual_wavelength_nm"])
        json.dumps(trace, allow_nan=False)

    def test_method_overlay_and_conflict(self):
        self.release["methods"] = [{"method_id": "frozen", "method_version": "A", "parameters": {"width": 3}}]
        self.sheet["method_refs"] = [{"method_id": "frozen", "method_version": "A",
                                     "scope": {"task_id": "known_target"}}]
        self.sheet["tasks"][0]["method"] = {"channel": "IS"}
        result = self.pre()
        self.assertTrue(result["ready"], result["issues"])
        self.assertEqual({"width": 3, "channel": "IS"}, result["effective_sheet"]["tasks"][0]["method"])
        self.sheet["tasks"][0]["method"]["width"] = 2
        self.assertIn("method.conflicting_declarations", {i["code"] for i in self.pre()["issues"]})

    def test_condition_units(self):
        self.sheet["injections"][0]["conditions"] = {"volume": {"value": 1000, "unit": "uL"}}
        self.sheet["injections"][1]["conditions"] = {"volume": {"value": 1.0, "unit": "mL"}}
        ids = [r["stable_condition_id"] for r in self.pre()["injections"]]
        self.assertEqual(ids[0], ids[1])

    def test_hashes_and_authorized_paths(self):
        self.sheet["sources"][0]["sha256"] = "2" * 64
        self.assertFalse(self.pre()["ready"])
        self.sheet["sources"][0]["relative_path"] = "../outside.csv"
        self.assertIn("source.invalid", {i["code"] for i in self.pre()["issues"]})

    def test_jcs_and_duplicate_keys(self):
        self.assertEqual("[0,0.000001,1e-7,100000000000000000000,1e+21]",
                         jcs([-0.0, 1e-6, 1e-7, 1e20, 1e21]))
        path = self.base / "duplicate.json"
        path.write_text('{"e\\u0301":1,"\\u00e9":2}', encoding="utf8")
        with self.assertRaises(ValueError):
            load_json(path)
        with self.assertRaises(ValueError):
            digest("input", 2**53)

    def test_missing_method_then_two_independent_target_fields(self):
        from science import method_problems
        task = self.sheet["tasks"][0]
        del task["method"]
        def check():
            return preflight(self.sheet, {"data": self.base}, self.release, method_validator=method_problems)
        def custom(q, value, unit=None):
            return {"question_id": q["question_id"], "scope": q["scope"], "answer": {"mode": "custom",
                "value": value, "unit": unit, "reference": "task_sheet#independent-standards"}}
        q, = check()["questions"]
        self.assertEqual("supply_task_method", q["rule_id"])
        targets = [{"target_id": t, "channel_id": "UV254", "is_channel_id": "UV254",
                    "rt_window_min": [1, 2], "is_rt_window_min": [2, 3],
                    "assignment_reference": "task_sheet#standards"} for t in ["red", "blue"]]
        self.sheet["questions"] = [custom(q, {"method_id": "UV", "method_version": "2", "targets": targets})]
        qs = [r for r in check()["questions"] if r["rule_id"] == "science.primary_is"]
        self.assertEqual(2, len(qs))
        self.assertNotEqual(qs[0]["question_id"], qs[1]["question_id"])
        self.sheet["questions"].extend(custom(r, "IS-" + r["scope"]["target_id"]) for r in qs)
        result = check()
        self.assertTrue(result["ready"], result["issues"])
        self.assertNotIn("method", task)
        self.assertTrue(all("primary_is" not in t for t in targets))
        final = result["decision"]["tasks"][0]["method"]["targets"]
        self.assertEqual(["IS-red", "IS-blue"], [t["primary_is"] for t in final])

    def test_scientific_answer_unit_and_range(self):
        from science import method_problems
        task = self.sheet["tasks"][0]
        task.update(task_id="feature_tracking", method={"channels": ["UV254"], "rt_window_min": [1, 2],
                    "uv_similarity": 0.95, "mz_tolerance": 0.5})
        def check():
            return preflight(self.sheet, {"data": self.base}, self.release, method_validator=method_problems)
        q, = check()["questions"]
        answer = {"mode": "custom", "reference": "task_sheet#confirmed", "value": .03, "unit": "s"}
        self.sheet["questions"] = [{"question_id": q["question_id"], "scope": q["scope"], "answer": answer}]
        self.assertFalse(check()["ready"])
        answer["unit"] = "min"
        result = check()
        self.assertTrue(result["ready"], result["issues"])
        self.assertEqual(.03, result["effective_sheet"]["tasks"][0]["method"]["rt_tolerance_min"])
        self.assertNotIn("rt_tolerance_min", task["method"])


if __name__ == "__main__":
    unittest.main()
