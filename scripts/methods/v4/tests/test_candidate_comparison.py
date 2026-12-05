from pathlib import Path
import json
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from candidate_comparison import compare_candidates, leader_decision
from extract_features import channel_meta


class CandidateComparisonTests(unittest.TestCase):
    def setUp(self):
        self.batch = {"reactions": {"r": {"product": {"mz_positive": 201.1, "mz_negative": 199.1}}},
                      "samples": []}
        self.peaks = {"observations": [], "coverage": []}
        self.add_sample("a", "A", 2)
        self.add_sample("b", "B", 4)

    def add_sample(self, injection, condition, area):
        self.batch["samples"].append({"injection_id": injection, "sample_id": injection, "method_id": "m",
                                      "reaction_id": "r", "conditions": {"additive": condition}})
        for channel, mass, sign in (("F1:MS:201:+", 201, "+"), ("F2:MS:199:-", 199, "-")):
            meta = {"injection_id": injection, "method_id": "m", "detector": "MS", "channel_id": channel,
                    "mz": mass, "polarity": sign, "timebase": channel[:5], "intensity_unit": "counts"}
            self.peaks["observations"].append({**meta, "observation_id": injection + sign,
                                               "rt_min": 1.0, "left_rt_min": .98, "right_rt_min": 1.02,
                                               "prominence": 8, "peak_intensity": 10, "area": area, "status": "detected",
                                               "area_status": "provisional_region_area", "area_flags": []})
            self.peaks["coverage"].append({**meta, "status": "acquired", "rt_min": .2, "rt_max": 2})

    def result(self):
        return compare_candidates(self.peaks, self.batch)

    def test_scoped_mass_and_transition_apply_only_to_named_injection_and_sample(self):
        from candidate_comparison import registered_masses, registered_transitions
        from extraction_targets import analytical_targets
        batch = {"targets": [{"role": "product", "method_id": "M", "reaction_id": "R", "injection_id": "I1",
                              "sample_id": "S", "polarity": "+", "target_id": "P", "nominal_mz": 201},
                             {"role": "product", "method_id": "M", "reaction_id": "R", "injection_id": "I1",
                              "sample_id": "S", "polarity": "-", "target_id": "P", "precursor_mz": 199, "product_mz": 91}]}
        sample = {"method_id": "M", "reaction_id": "R", "injection_id": "I1", "sample_id": "S"}
        self.assertEqual(registered_masses(batch, sample)["P"], {"+": {201}, "-": {199}})
        self.assertEqual(len(registered_transitions(batch, sample)["P"]), 1)
        self.assertEqual(len(analytical_targets(batch, sample)), 2)
        for other in (dict(sample, injection_id="I2"), dict(sample, sample_id="T")):
            self.assertFalse(registered_masses(batch, other))
            self.assertFalse(registered_transitions(batch, other))
            self.assertFalse(analytical_targets(batch, other))

    def test_batch_target_without_reaction_mapping_is_reported_before_reading(self):
        from check_inputs import default_task, inspect
        sample = {"method_id": "M", "injection_id": "I1", "sample_id": "S", "data_file": Path(__file__).name}
        batch = {"layout": "individual", "samples": [sample], "targets": [
            {"target_id": "P", "role": "product", "polarity": "+", "theoretical_mz": 201.13}]}
        self.assertEqual(default_task(batch), "candidate_comparison")
        report = inspect({**batch, "task": "candidate_comparison"}, Path(__file__).parent)
        self.assertEqual(report["eligible_injections"], [])
        self.assertEqual([m["item"] for m in report["missing"]], ["reaction_mapping"])
        self.assertEqual(default_task({**batch, "targets": [dict(batch["targets"][0], injection_id="other")]}), None)

    def add_covered_blank(self):
        self.add_sample("bl", "blank", 2)
        self.batch["samples"][-1]["role"] = "reagent_blank"
        self.peaks["observations"] = [o for o in self.peaks["observations"] if o["injection_id"] != "bl"]

    def review_measurements(self):
        for sample in self.batch["samples"]:
            sample["comparison_set"] = "same preparation"
        for o in self.peaks["observations"]:
            o.update(area_status="reviewed_region_area", area_review={"reviewer": "test analyst",
                     "evidence_ref": "synthetic signed integration " + o["observation_id"]})

    def test_concordant_candidate_and_disagreeing_signals(self):
        group, = self.result()["groups"]
        self.assertIsNone(group["observed_leader_injection_id"])
        self.assertEqual(group["leader_status"], "blank_coverage_unverified")
        self.assertIsNone(group["preferred_injection_id"])
        self.assertEqual(group["recommendation_status"], "insufficient_reproducibility_evidence")
        pair, = group["comparisons"]
        self.assertEqual((pair["positive_fold"], pair["negative_fold"]), (2, 2))
        self.assertEqual(pair["observed_stronger_injection_id"], "b")
        self.assertTrue(all(m["positive_basis"] == "raw_area" for m in group["members"]))
        self.peaks["observations"][-1]["area"] = 1
        group, = self.result()["groups"]
        self.assertIsNone(group["observed_leader_injection_id"])
        self.assertIsNone(group["comparisons"][0]["observed_stronger_injection_id"])

    def test_ties_competition_and_unresolved_areas(self):
        self.peaks["observations"][-1]["area"] = 2
        self.assertIsNone(self.result()["groups"][0]["preferred_injection_id"])
        self.peaks["observations"][0]["area_flags"] = ["neighboring_peaks_unresolved"]
        self.assertFalse(self.result()["groups"][0]["comparisons"])
        self.peaks["observations"].append({**self.peaks["observations"][0], "observation_id": "other", "rt_min": 1.003})
        row = self.result()["samples"][0]
        self.assertEqual(row["status"], "ambiguous_pair")
        self.assertEqual(row["ambiguous_observation_ids"], ["a+", "a-", "other"])

    def test_missing_inputs_are_not_nondetections(self):
        self.peaks["coverage"].pop()
        self.assertEqual(self.result()["samples"][1]["status"], "missing_target_channel")
        self.peaks["failures"] = [{"injection_id": "b", "status": "read_or_processing_failed"}]
        self.assertEqual(self.result()["samples"][1]["status"], "read_failed")
        self.batch["reactions"]["r"]["product"].clear()
        self.assertEqual(self.result()["samples"][0]["status"], "missing_target_ions")
        self.assertEqual(self.result()["status"], "no_registered_target_ions")

    def test_full_scan_not_sampled_is_distinct_from_partial_sampling_and_failure(self):
        channel = self.peaks["coverage"][-1]
        channel.update(status="channel_not_sampled", source_type="full_scan_nominal", index_kind="scan",
                       trace_segment=1, rt_min=.01, rt_max=.50)
        row = self.result()["samples"][1]
        self.assertEqual(row["status"], "target_not_sampled")
        self.assertEqual(row["sampling_evidence"]["r"]["negative"]["segment_counts"], {"channel_not_sampled": 1})
        self.peaks["coverage"].append({**channel, "status": "insufficient_points", "trace_segment": 51,
                                       "rt_min": .51, "rt_max": .52})
        row = self.result()["samples"][1]
        self.assertEqual(row["status"], "insufficient_target_sampling")
        self.assertEqual(row["sampling_evidence"]["r"]["negative"]["last_segment_start_scan"], 51)
        channel["status"] = "channel_processing_failed"
        self.assertEqual(self.result()["samples"][1]["status"], "missing_target_channel")
        channel["status"] = "channel_not_sampled"
        channel["source_type"] = "exported_trace"
        self.assertEqual(self.result()["samples"][1]["status"], "missing_target_channel")

    def test_processing_failure_on_acquired_channel_still_blocks_comparison(self):
        covered = self.peaks["coverage"][-1]
        self.peaks["coverage"].append({**covered, "status": "channel_processing_failed", "error": "invalid samples"})
        self.assertEqual(self.result()["samples"][1]["status"], "missing_target_channel")
        self.assertEqual(self.result()["summary"]["comparable_groups"], 0)

    def test_live_dac_coordinates_equal_scientific_json_replay(self):
        for r in self.peaks["coverage"] + self.peaks["observations"]:
            fn = 1 if r["polarity"] == "+" else 2
            r.update(channel_meta(fn, "MS", np.float64(r["mz"]), r["polarity"], "full_scan_nominal", "counts"))
        live = self.result()
        replayed = compare_candidates(json.loads(json.dumps(self.peaks)), self.batch)
        self.assertEqual(live, replayed)
        self.assertEqual(live["summary"]["comparable_groups"], 1)

    def test_single_polarity_registration_is_visible_in_mixed_screen(self):
        self.batch["targets"] = [
            {"role": "candidate_product", "reaction_id": "r", "target_id": name,
             "polarity": sign, "theoretical_mz": mass}
            for name, sign, mass in (("both", "+", 201.1), ("both", "-", 199.1), ("one", "+", 201.1))]
        result = self.result()
        self.assertEqual(result["summary"]["peak_groups"], 1)
        row = result["samples"][0]
        self.assertEqual(row["status"], "paired_candidate")
        self.assertEqual(row["target_statuses"], {"one": "single_polarity_signal", "both": "paired_candidate"})
        self.assertEqual(row["single_polarity_observation_ids"], ["a+"])
        single, = result["single_polarity_groups"]
        self.assertEqual(single["candidate_target_ids"], ["both", "one"])
        self.assertEqual(single["members"][0]["counterpart_by_target"], {"both": "paired_candidate", "one": "ion_not_registered"})

    def test_single_ion_cross_condition_correspondence_and_area(self):
        self.batch["reactions"]["r"]["product"].pop("mz_negative")
        result = self.result()
        lead, = result["single_polarity_groups"]
        self.assertEqual(lead["status"], "matched_across_injections")
        self.assertEqual(lead["polarity"], "+")
        self.assertEqual([m["observation_id"] for m in lead["members"]], ["a+", "b+"])
        self.assertEqual(lead["members"][0]["response_basis"], "raw_area")
        self.assertEqual(lead["comparisons"][0]["ratio"], 2)
        self.peaks["observations"].clear()
        self.assertEqual(self.result()["samples"][0]["status"], "single_polarity_no_peak")

    def test_dual_target_with_only_one_observed_polarity_or_missing_channel(self):
        self.peaks["observations"] = [o for o in self.peaks["observations"] if o["observation_id"] != "b-"]
        result = self.result()
        self.assertEqual(result["samples"][1]["status"], "single_polarity_signal")
        lead, = result["single_polarity_groups"]
        self.assertEqual([m["counterpart_status"] for m in lead["members"]], ["paired_candidate", "no_detected_counterpart"])
        self.peaks["coverage"].pop()
        result = self.result()
        self.assertEqual(result["samples"][1]["status"], "missing_target_channel")
        self.assertEqual(result["single_polarity_groups"][0]["members"][1]["counterpart_status"], "missing_target_channel")

    def test_single_polarity_rejects_ambiguous_cross_injection_match(self):
        self.batch["reactions"]["r"]["product"].pop("mz_negative")
        self.peaks["observations"].append({**self.peaks["observations"][0], "observation_id": "competing",
                                          "rt_min": 1.003})
        leads = self.result()["single_polarity_groups"]
        self.assertEqual(len(leads), 3)
        self.assertTrue(all(g["status"] == "ambiguous_match" and not g["comparisons"] for g in leads))

    def test_detected_weak_peak_survives_distant_highest_peak(self):
        for o in list(self.peaks["observations"]):
            self.peaks["observations"].append({**o, "rt_min": 1.5, "left_rt_min": 1.48, "right_rt_min": 1.52,
                                              "observation_id": "strong-" + o["observation_id"],
                                              "peak_intensity": 10000, "prominence": 9900, "area": 1000})
        result = self.result()
        self.assertEqual(result["summary"]["peak_groups"], 2)
        self.assertEqual([g["rt_min"] for g in result["groups"]], [1.0, 1.5])

    def test_tiny_concordant_differences_only_describe_direction(self):
        for o in self.peaks["observations"]:
            o["area"] = 1.00000001 if o["injection_id"] == "b" else 1.0
        group, = self.result()["groups"]
        self.assertIsNone(group["observed_leader_injection_id"])
        self.assertEqual(group["comparisons"][0]["observed_stronger_injection_id"], "b")
        self.assertIsNone(group["preferred_injection_id"])

    def test_segment_edge_area_and_repeated_conditions(self):
        self.add_sample("c", "A", 1)
        group, = self.result()["groups"]
        self.assertEqual(len(group["comparisons"]), 2)
        self.assertIsNone(group["preferred_injection_id"])
        self.peaks["observations"][0]["left_baseline"] = 6
        self.peaks["coverage"][0]["rt_min"] = .98
        member = self.result()["groups"][0]["members"][0]
        self.assertIsNone(member["positive_response"])
        self.assertIn("positive:sampling_edge_truncation", member["issues"])

    def test_registered_normalizer_and_unverified_standard(self):
        for sample, reference_area in zip(self.batch["samples"], (1, 4)):
            i = sample["injection_id"]
            p = next(o for o in self.peaks["observations"] if o["observation_id"] == i + "+")
            ref = {**p, "channel_id": "F1:MS:123:+", "mz": 123., "observation_id": i + "IS",
                   "area": reference_area, "rt_min": 1.4, "left_rt_min": 1.38, "right_rt_min": 1.42}
            self.peaks["observations"].append(ref)
            self.peaks["coverage"].append({**self.peaks["coverage"][0], "injection_id": i,
                                           "channel_id": ref["channel_id"], "mz": 123.})
            sample["normalizers"] = {p["channel_id"]: {"observation_id": ref["observation_id"],
                                                       "standard_id": "is", "addition_id": "same-dose"}}
        group, = self.result()["groups"]
        self.assertIsNone(group["preferred_injection_id"])
        first, second = group["members"]
        self.assertEqual((first["positive_response"], second["positive_response"]), (2, 1))
        self.assertEqual(first["positive_basis"], "internal_standard_ratio")
        self.batch["samples"][0]["normalizers"]["F1:MS:201:+"]["observation_id"] = "bIS"
        self.assertFalse(self.result()["groups"][0]["comparisons"])

    def test_blank_and_substrate_preserve_identity_boundaries(self):
        self.add_sample("blank", "A", 1)
        self.batch["samples"][-1]["role"] = "blank"
        group, = self.result()["groups"]
        self.assertEqual(group["blank_observation_ids"], ["blank+", "blank-"])
        self.assertIsNone(group["observed_leader_injection_id"])
        self.assertEqual(group["leader_status"], "blank_coelution")
        self.assertIn("signal_observed_in_blank", group["comparisons"][0]["limitations"])
        self.assertIsNone(group["preferred_injection_id"])
        self.batch["samples"][1]["conditions"]["substrate_id"] = "other"
        self.assertEqual(len(self.result()["groups"]), 2)

    def test_registered_leader_requires_clean_complete_pairs_and_both_fold_margins(self):
        self.add_sample("c", "C", 8)
        self.add_covered_blank()
        self.batch["candidate_comparison"] = {"min_leader_fold": 2}
        result = self.result()
        self.assertEqual(result["parameters"]["min_leader_fold"], 2)
        group, = result["groups"]
        self.assertIsNone(group["observed_leader_injection_id"])
        self.assertEqual(group["leader_status"], "comparison_limited")
        self.review_measurements()
        group, = self.result()["groups"]
        self.assertEqual(group["observed_leader_injection_id"], "c")
        self.assertTrue(all(not p["limitations"] for p in group["comparisons"]))
        self.assertEqual(leader_decision(group, 2), ("c", "registered_margin_met"))
        self.assertIsNone(leader_decision(group, None)[0])
        for c in group["comparisons"]:
            c["left_injection_id"], c["right_injection_id"] = c["right_injection_id"], c["left_injection_id"]
            for side in ("positive_fold", "negative_fold"):
                c[side] = 1 / c[side]
        self.assertEqual(leader_decision(group, 2)[0], "c")
        group["comparisons"][-1]["negative_fold"] = .501
        self.assertIsNone(leader_decision(group, 2)[0])
        group["comparisons"][-1]["negative_fold"] = .5
        group["comparisons"][0]["limitations"] = ["intensity_unit_unverified"]
        self.assertIsNone(leader_decision(group, 2)[0])
        group["comparisons"].pop(0)
        self.assertIsNone(leader_decision(group, 2)[0])

    def test_blank_window_read_failure_and_area_review_provenance(self):
        self.add_covered_blank()
        self.review_measurements()
        self.batch["candidate_comparison"] = {"min_leader_fold": 2}
        self.assertEqual(self.result()["groups"][0]["observed_leader_injection_id"], "b")
        self.batch["samples"][-1]["method_id"] = "another method"
        self.assertIsNone(self.result()["groups"][0]["observed_leader_injection_id"])
        self.batch["samples"][-1]["method_id"] = "m"
        blank = self.peaks["coverage"].pop()
        self.assertIsNone(self.result()["groups"][0]["observed_leader_injection_id"])
        self.peaks["coverage"].append(blank)
        blank["rt_min"] = 1.01
        self.assertIsNone(self.result()["groups"][0]["observed_leader_injection_id"])
        blank["rt_min"] = .2
        self.peaks["channel_failures"] = [{**blank, "rt_min": .99, "rt_max": 1.01, "status": "channel_not_sampled"}]
        group, = self.result()["groups"]
        self.assertEqual(group["blank_check"]["bl"]["-"]["status"], "not_covered")
        self.assertIsNone(group["observed_leader_injection_id"])
        self.peaks["channel_failures"].clear()
        self.peaks["failures"] = [{"injection_id": "bl", "status": "read_failed"}]
        self.assertEqual(self.result()["groups"][0]["blank_check"]["bl"]["+"]["status"], "read_failed")
        self.peaks["failures"].clear()
        self.peaks["observations"][0]["area_review"].pop("evidence_ref")
        group, = self.result()["groups"]
        self.assertIsNone(group["observed_leader_injection_id"])
        self.assertIn("positive:ambiguous_or_unusable_area", group["members"][0]["issues"])

    def test_invalid_minimum_fold_requires_correction(self):
        for value in (1, 0, -2, True, "2", float("inf"), float("nan")):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "min_leader_fold"):
                self.batch["candidate_comparison"] = {"min_leader_fold": value}
                self.result()

    def test_target_coordinates_and_deterministic_peak_order(self):
        self.batch["reactions"]["r"]["product"].clear()
        self.batch["targets"] = [
            {"role": "candidate_product", "reaction_id": "r", "target_id": "t",
             "polarity": sign, "theoretical_mz": mass}
            for sign, mass in (("+", 201.1), ("-", 199.1))]
        prior = self.result()
        self.peaks["observations"].reverse()
        self.assertEqual(prior, self.result())
        self.assertEqual(prior["groups"][0]["target_id"], "t")
        self.peaks["coverage"][0]["mz"] = 201.21
        self.assertEqual(self.result()["samples"][0]["status"], "missing_target_channel")

    def test_unresolved_structural_alternatives_are_counted_once(self):
        self.batch["reactions"]["r"]["product"] = {"alternatives": [
            {"theoretical_M_plus_H": m, "theoretical_M_minus_H": m - 2}
            for m in (201.1, 201.1000000000001)]}
        self.assertEqual(len(self.result()["groups"]), 1)
        self.batch["targets"] = [
            {"role": "candidate_product", "reaction_id": "r", "target_id": name,
             "polarity": sign, "theoretical_mz": mass}
            for name, offset in (("x", 0), ("y", .1))
            for sign, mass in (("+", 201.1 + offset), ("-", 199.1 + offset))]
        group, = self.result()["groups"]
        self.assertEqual(group["candidate_target_ids"], ["x", "y"])

    def test_conflicting_masses_are_not_silently_treated_as_a_single_polarity(self):
        self.batch["reactions"]["r"]["product"] = {"alternatives": [
            {"theoretical_M_plus_H": mass, "theoretical_M_minus_H": 199.1} for mass in (201.1, 203.1)]}
        row = self.result()["samples"][0]
        self.assertEqual(row["status"], "ambiguous_target_masses")
        self.assertEqual(row["ambiguous_target_masses"]["r"]["+"], [201.1, 203.1])
