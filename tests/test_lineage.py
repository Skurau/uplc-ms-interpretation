import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from lineage import build_lineage


def snapshot(peaks, group=None, kind="point_index", chan="UV", fn="F1"):
    return {
        "evidence": [{"injection_id": "acq", "panels": [{"label": chan, "function_id": fn,
            "trace_definition": {"channel_id": chan, "function_id": fn, "detector": "UV"}}]}],
        "support": {"peak_extraction": [{"injection_id": "acq", "channel_id": chan, "family": "raw",
            "peaks": [{"peak_id": pid, "apex_coordinate": {"kind": kind, "value": x},
                       "left_coordinate": l, "right_coordinate": r, "rt_min": 1.0} for pid, x, l, r in peaks]}]},
        "tables": {"peak_observations": [{"peak_id": p[0], "group_id": group} for p in peaks if group]},
    }


class TestLineage(unittest.TestCase):
    def compare(self, old, new, extra=None):
        c = {"prior_version": 1, "analysis_version": 2, "reference": "correction#1", **(extra or {})}
        return build_lineage(old, new, c)["result_lineage"]

    def test_boundaries_same_apex_retain(self):
        rows = self.compare(snapshot([("p", 3, 1, 5)], "g"), snapshot([("p", 3, 2, 4)], "g"))
        self.assertEqual(["retained", "retained"], [r["lineage_relation"] for r in rows])
        self.assertTrue(all(r["prior_version"] == 1 and r["analysis_version"] == 2 for r in rows))

    def test_unique_apex_shift_and_group(self):
        rows = self.compare(snapshot([("a", 3, 1, 5)], "g1"), snapshot([("b", 4, 2, 5)], "g2"))
        self.assertEqual(["replaced", "replaced"], [r["lineage_relation"] for r in rows])
        self.assertEqual(["g1"], rows[1]["old_object_ids"])

    def test_same_rt_ambiguous_and_wrong_coordinate(self):
        old = snapshot([("a", 3, 1, 5)])
        cases = [snapshot([("b", 2, 1, 4), ("c", 4, 2, 5)]),
                 snapshot([("b", 3, 1, 5)], kind="scan_index"),
                 snapshot([("b", 3, 1, 5)], fn="F2"),
                 snapshot([("b", 14, 12, 16)])]
        for new in cases:
            self.assertEqual({"added", "removed"}, {r["lineage_relation"] for r in self.compare(old, new)})

    def test_declared_split_and_merge(self):
        one, two = snapshot([("a", 3, 1, 5)]), snapshot([("b", 2, 1, 4), ("c", 4, 2, 5)])
        split = {"old_object_ids": ["a"], "new_object_ids": ["c", "b"], "object_namespace": "peak_id",
                 "basis": "reviewed raw scans and shared cut at point 3"}
        self.assertEqual("split", self.compare(one, two, {"lineage": [split]})[0]["lineage_relation"])
        merge = {**split, "new_object_ids": ["a"], "old_object_ids": ["b", "c"]}
        self.assertEqual("merged", self.compare(two, one, {"lineage": [merge]})[0]["lineage_relation"])
        with self.assertRaisesRegex(ValueError, "unknown or conflicting"):
            self.compare(one, two, {"lineage": [split, split]})
