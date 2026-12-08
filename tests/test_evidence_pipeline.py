#!/usr/bin/env python3
"""Evidence acceptance/rejection checks; no native large calculation required."""
import copy
import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/evidence"))
from normalize import EvidenceError, normalize, read_json, sha256, verify_raw
from build_figures import build

CAPACITY = ROOT / "docs/vp/data/capacity-node384-20261207.json"
LEX = ROOT / "docs/vp/data/lex-capacity-node384-20261207.json"
SCALEUP = ROOT / "docs/vp/data/lex-scaleup-node384-20261207.json"


class EvidencePipeline(unittest.TestCase):
    def setUp(self):
        self.capacity = read_json(CAPACITY)
        self.lex = read_json(LEX)

    def test_recorded_sizes_and_distinct_classes(self):
        lex, spin, synthetic = normalize(self.capacity, CAPACITY.name)
        self.assertEqual(lex, [])
        self.assertEqual((len(spin), len(synthetic)), (4, 4))
        self.assertEqual(spin[-1]["dimension"], 2147483647)
        self.assertEqual(spin[-1]["solver_status"], "PASS")
        self.assertEqual(synthetic[-1]["records"], 11928515840)
        self.assertTrue(all(r["solver_status"] == "NOT_RUN" for r in synthetic))
        self.assertTrue(all(not r["performance_qualified"] for r in spin + synthetic))

    def test_missing_provenance_is_rejected(self):
        del self.lex["source"]["production_and_harness_match_commit"]
        with self.assertRaises(EvidenceError):
            normalize(self.lex, LEX.name)

    def test_failed_result_is_not_silently_dropped(self):
        self.capacity["spin_solver_results"][-1]["status"] = "FAIL"
        with self.assertRaisesRegex(EvidenceError, "not PASS"):
            normalize(self.capacity, CAPACITY.name)

    def test_timeout_is_not_a_valid_timing(self):
        self.lex["results"][-1]["timeout"] = True
        with self.assertRaisesRegex(EvidenceError, "incomplete"):
            normalize(self.lex, LEX.name)

    def test_capacity_pass_cannot_override_timeout_or_incomplete(self):
        for flag, value in (("timeout", True), ("incomplete", True), ("completed", False)):
            candidate = copy.deepcopy(self.capacity)
            candidate["spin_solver_results"][-1][flag] = value
            with self.assertRaises(EvidenceError):
                normalize(candidate, CAPACITY.name)

    def test_caption_defining_lex_fixture_is_enforced(self):
        for field, value in (("hamiltonian", "J=2 Ising"), ("symmetry", "translation only"),
                             ("spin_per_site", 1.0), ("spin_flips", 3.0),
                             ("basis", "colex")):
            candidate = copy.deepcopy(self.lex)
            candidate["fixture"][field] = value
            with self.assertRaisesRegex(EvidenceError, "fixture field"):
                normalize(candidate, LEX.name)

    def test_caption_defining_capacity_fixture_is_enforced(self):
        for field, value in (("solver", "ALG=3 dense"), ("symmetry", "translations"),
                             ("spin_per_site", 1.0), ("NODmin", True)):
            candidate = copy.deepcopy(self.capacity)
            candidate["spin_model"][field] = value
            with self.assertRaisesRegex(EvidenceError, "fixture field"):
                normalize(candidate, CAPACITY.name)

    def test_nan_is_rejected_before_export(self):
        self.lex["results"][-1]["cache_seconds"] = float("nan")
        with self.assertRaisesRegex(EvidenceError, "finite"):
            normalize(self.lex, LEX.name)

    def test_boolean_returncode_does_not_count_as_zero(self):
        self.capacity["synthetic_csr_results"][0]["returncode"] = False
        with self.assertRaisesRegex(EvidenceError, "integer zero"):
            normalize(self.capacity, CAPACITY.name)

    def test_counts_must_be_integers(self):
        self.capacity["synthetic_csr_results"][0]["records"] = 196611.0
        with self.assertRaisesRegex(EvidenceError, "must be an integer"):
            normalize(self.capacity, CAPACITY.name)

    def test_terminal_int64_offset_is_checked(self):
        self.capacity["synthetic_csr_results"][1]["terminal_offset"] = -2147483646
        with self.assertRaises(EvidenceError):
            normalize(self.capacity, CAPACITY.name)

    def test_missing_case_is_not_a_zero_measurement(self):
        self.lex["results"].pop()
        with self.assertRaisesRegex(EvidenceError, "coverage"):
            normalize(self.lex, LEX.name)

    def test_duplicate_case_is_rejected(self):
        self.lex["results"].append(copy.deepcopy(self.lex["results"][-1]))
        with self.assertRaisesRegex(EvidenceError, "duplicate lex case"):
            normalize(self.lex, LEX.name)

    def test_nested_basis_timer_cannot_be_added_twice(self):
        row = self.lex["results"][-1]
        row["basis_seconds"] += row["setup_seconds"]
        with self.assertRaisesRegex(EvidenceError, "nested basis timers"):
            normalize(self.lex, LEX.name)

    def test_top_level_stage_overlap_is_rejected(self):
        row = self.lex["results"][-1]
        row["cache_seconds"] = row["driver_seconds"]
        with self.assertRaisesRegex(EvidenceError, "parent timer"):
            normalize(self.lex, LEX.name)

    def test_hx_threshold_is_recomputed(self):
        self.lex["results"][-1]["hx_all_blocks_ge_0p2s"] = True
        with self.assertRaisesRegex(EvidenceError, "duration classification"):
            normalize(self.lex, LEX.name)

    def test_no_promotion_to_performance_or_solver_claim(self):
        for key, value in (("timing_qualification", "publication_performance_qualified"),
                           ("coverage", "solver_status")):
            candidate = copy.deepcopy(self.lex)
            candidate[key][value] = True if key == "timing_qualification" else "PASS"
            with self.assertRaises(EvidenceError):
                normalize(candidate, LEX.name)

    def test_unreviewed_raw_campaign_not_accepted(self):
        with self.assertRaisesRegex(EvidenceError, "unsupported evidence schema"):
            normalize({"status": "PASS", "summary": []}, "unreviewed.json")

    def test_nonobject_json_is_rejected(self):
        for value in ([], 1, None, "PASS"):
            with self.assertRaisesRegex(EvidenceError, "JSON object"):
                normalize(value, "invalid.json")

    def test_json_duplicate_and_nonfinite_constants_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.json"
            for value in ('{"x":1,"x":2}', '{"x":NaN}', '{"x":Infinity}'):
                path.write_text(value, encoding="utf-8")
                with self.assertRaises(EvidenceError):
                    read_json(path)

    def test_raw_file_integrity_and_absence(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "source_snapshot").mkdir()
            (root / "source_snapshot/s.f90").write_text("source", encoding="utf-8")
            (root / "run.log").write_text("PASS", encoding="utf-8")
            data = {"schema": self.lex["schema"],
                    "source": {"source_snapshot_sha256": {"s.f90": sha256(root / "source_snapshot/s.f90")}},
                    "independent_review": {"raw_file_sha256": {"run.log": sha256(root / "run.log")}}}
            self.assertEqual(verify_raw(data, root)["retained_files_checked"], 2)
            (root / "run.log").write_text("FAIL", encoding="utf-8")
            with self.assertRaisesRegex(EvidenceError, "hash mismatch"):
                verify_raw(data, root)
            (root / "run.log").unlink()
            with self.assertRaisesRegex(EvidenceError, "missing retained"):
                verify_raw(data, root)

    def test_overlapping_digest_maps_count_unique_files_but_check_both_entries(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "source_snapshot").mkdir()
            path = root / "source_snapshot/s.f90"
            path.write_text("source", encoding="utf-8")
            expected = sha256(path)
            data = {"schema": self.lex["schema"],
                    "source": {"source_snapshot_sha256": {"s.f90": expected}},
                    "independent_review": {"raw_file_sha256": {"source_snapshot/s.f90": expected}}}
            result = verify_raw(data, root)
            self.assertEqual(result["retained_files_checked"], 1)
            self.assertEqual(result["digest_entries_checked"], 2)
            data["independent_review"]["raw_file_sha256"]["source_snapshot/s.f90"] = "0" * 64
            with self.assertRaisesRegex(EvidenceError, "hash mismatch"):
                verify_raw(data, root)

    def test_csv_provenance_unknown_fields_and_manifest(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "new"
            manifest = build([LEX, CAPACITY], out, make_figures=False)
            self.assertEqual(manifest["rows"], {"lex_cases": 12, "spin_capacity": 4, "synthetic_capacity": 4})
            for name, expected in manifest["artifacts"].items():
                self.assertEqual(sha256(out / name), expected)
            with (out / "lex_cases.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            basis = next(r for r in rows if r["case"] == "L32-m3-basis")
            hx = next(r for r in rows if r["case"] == "L32-m3-hx")
            self.assertEqual(basis["cache_seconds"], "")
            self.assertAlmostEqual(float(hx["basis_seconds"]), 27.71849028894212)
            self.assertNotEqual(hx["basis_seconds"], basis["basis_seconds"])
            self.assertEqual(hx["source_id"], LEX.name)
            with self.assertRaisesRegex(EvidenceError, "output already exists"):
                build([LEX], out, make_figures=False)

    def test_render_failure_has_no_success_manifest(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "new"
            with mock.patch("render.figures", side_effect=RuntimeError("renderer unavailable")):
                with self.assertRaisesRegex(RuntimeError, "renderer unavailable"):
                    build([LEX], out, make_figures=True)
            self.assertEqual(read_json(out / "pipeline-failure.json")["status"], "FAIL")
            self.assertFalse((out / "manifest.json").exists())
            self.assertFalse((out / "SHA256SUMS").exists())


class ScaleupEvidence(unittest.TestCase):
    def setUp(self):
        self.scaleup = read_json(SCALEUP)

    def test_actual_coverage_and_solver_scope(self):
        rows, spin, synthetic = normalize(self.scaleup, SCALEUP.name)
        self.assertEqual((spin, synthetic), ([], []))
        self.assertEqual([r["length"] for r in rows], [16, 32, 36, 40, 44, 48, 50, 52])
        self.assertEqual([r["length"] for r in rows if r["solver_status"] == "PASS"], [16, 48, 50, 52])
        self.assertEqual(rows[-1]["dimension"], 69131728)
        self.assertEqual(rows[-1]["records"], 1313483174)
        self.assertLess(rows[-1]["dimension_fraction_int32"], 0.033)
        self.assertTrue(all(r["raw_dimension"] > 2147483647 for r in rows))
        self.assertTrue(all(r["hx_performance_eligible"] for r in rows))
        self.assertTrue(all(not r["performance_qualified"] and not r["ground_state_certified"] for r in rows))
        self.assertTrue(all(r["checkpoint_status"] == r["observables_status"] == "NOT_RUN" for r in rows))

    def test_harness_identity_is_separate_from_production_source(self):
        candidate = copy.deepcopy(self.scaleup)
        del candidate["source"]["harness_package"]
        with self.assertRaises(EvidenceError):
            normalize(candidate, SCALEUP.name)
        candidate = copy.deepcopy(self.scaleup)
        candidate["independent_review"]["harness_source_bytes_match_package"] = False
        with self.assertRaisesRegex(EvidenceError, "source review"):
            normalize(candidate, SCALEUP.name)

    def test_missing_eigenvectors_cannot_be_claimed_independently_replayed(self):
        self.scaleup["independent_review"]["full_eigenvector_residual_independently_recomputed"] = True
        with self.assertRaisesRegex(EvidenceError, "independent residual replay"):
            normalize(self.scaleup, SCALEUP.name)

    def test_wrapper_failure_cannot_be_overridden_by_campaign_pass(self):
        for key, value in (("status", "FAIL"), ("wrapper_returncode", 1), ("runner_returncode", 1),
                           ("wrapper_returncode", False), ("errors", ["interrupted"]),
                           ("errors", ""), ("timeout", True), ("incomplete", True),
                           ("completed", False), ("wrapper_error", "launch failed")):
            candidate = copy.deepcopy(self.scaleup)
            candidate["run"]["wrapper"][key] = value
            with self.assertRaises(EvidenceError):
                normalize(candidate, SCALEUP.name)

    def test_wrapper_must_contain_the_runner_time(self):
        self.scaleup["run"]["wrapper"]["wall_seconds"] = self.scaleup["run"]["wall_seconds"] - 1
        with self.assertRaisesRegex(EvidenceError, "wrapper duration"):
            normalize(self.scaleup, SCALEUP.name)

    def test_generic_review_count_matches_completed_native_gates(self):
        for count_key in ("native", "review", "both"):
            candidate = copy.deepcopy(self.scaleup)
            if count_key in ("native", "both"):
                candidate["coverage"]["generic_gates"]["executions"] = 1
            if count_key in ("review", "both"):
                candidate["independent_review"]["generic_executions_revalidated"] = 1
            with self.assertRaisesRegex(EvidenceError, "generic execution coverage"):
                normalize(candidate, SCALEUP.name)

    def test_hx_sample_maximum_is_bound_to_retained_case_review(self):
        self.scaleup["results"][-1]["hx_sample_max_absolute_error"] = 1e99
        with self.assertRaisesRegex(EvidenceError, "retained sample review"):
            normalize(self.scaleup, SCALEUP.name)

    def test_hx_review_uses_actual_native_relative_tolerance(self):
        for key, value in (("max_tolerance_fraction", 1.01), ("relative_tolerance", 3e-6),
                           ("rows", 1), ("max_tolerance_fraction", float("nan"))):
            candidate = copy.deepcopy(self.scaleup)
            candidate["independent_review"]["hx_case_rechecks"][-1][key] = value
            with self.assertRaises(EvidenceError):
                normalize(candidate, SCALEUP.name)

    def test_hx_reviews_cover_each_actual_case(self):
        candidate = copy.deepcopy(self.scaleup)
        candidate["independent_review"]["hx_case_rechecks"][-1]["case"] = "L54-m3-solve"
        with self.assertRaises(EvidenceError):
            normalize(candidate, SCALEUP.name)
        candidate = copy.deepcopy(self.scaleup)
        candidate["independent_review"]["retained_hx_comparisons_replayed"] -= 1
        with self.assertRaisesRegex(EvidenceError, "total comparison coverage"):
            normalize(candidate, SCALEUP.name)

    def test_record_count_respects_the_fixture_connectivity(self):
        for relation in ("below", "above"):
            candidate = copy.deepcopy(self.scaleup)
            row = candidate["results"][-1]
            row["records"] = row["dimension"] - 1 if relation == "below" else 19 * row["dimension"] + 1
            with self.assertRaisesRegex(EvidenceError, "row-width bounds"):
                normalize(candidate, SCALEUP.name)

    def test_solver_accuracy_failures_cannot_be_passed(self):
        for key, value in (("residual", 1.01e-6), ("psi_norm", 1.000000001),
                           ("rayleigh_shifted", -12.0), ("residual", -1e-16)):
            candidate = copy.deepcopy(self.scaleup)
            candidate["results"][-1][key] = value
            with self.assertRaisesRegex(EvidenceError, "accuracy gate"):
                normalize(candidate, SCALEUP.name)

    def test_nonfinite_or_boolean_solver_value_is_rejected(self):
        for key, value in (("residual", float("nan")), ("rayleigh_shifted", float("inf")),
                           ("psi_norm", True), ("solver_steps", 848.0)):
            candidate = copy.deepcopy(self.scaleup)
            candidate["results"][-1][key] = value
            with self.assertRaises(EvidenceError):
                normalize(candidate, SCALEUP.name)

    def test_physical_energy_requires_the_recorded_shift(self):
        for key in ("shift", "energy_physical"):
            candidate = copy.deepcopy(self.scaleup)
            candidate["results"][-1][key] += 1e-4
            with self.assertRaisesRegex(EvidenceError, "physical and shifted"):
                normalize(candidate, SCALEUP.name)

    def test_unexecuted_solver_is_not_a_zero_measurement(self):
        candidate = copy.deepcopy(self.scaleup)
        row = next(r for r in candidate["results"] if r["stage"] == "hx")
        row["residual"] = 0.0
        with self.assertRaisesRegex(EvidenceError, "Hx-only"):
            normalize(candidate, SCALEUP.name)

    def test_no_promotion_to_ground_state_or_interval_certificate(self):
        for key in ("ground_state_certified", "numerical_bounds_interval_certified"):
            candidate = copy.deepcopy(self.scaleup)
            candidate["coverage"][key] = True
            with self.assertRaises(EvidenceError):
                normalize(candidate, SCALEUP.name)
            candidate = copy.deepcopy(self.scaleup)
            candidate["results"][-1][key] = True
            with self.assertRaises(EvidenceError):
                normalize(candidate, SCALEUP.name)

    def test_checkpoint_and_observables_remain_unexecuted(self):
        for key in ("checkpoint_status", "observables_status"):
            candidate = copy.deepcopy(self.scaleup)
            candidate["coverage"][key] = "PASS"
            with self.assertRaises(EvidenceError):
                normalize(candidate, SCALEUP.name)
            candidate = copy.deepcopy(self.scaleup)
            candidate["results"][-1][key] = "PASS"
            with self.assertRaises(EvidenceError):
                normalize(candidate, SCALEUP.name)
    def test_numerical_bound_width_is_separate_and_consistent(self):
        self.scaleup["results"][-1]["ground_bracket_width"] = self.scaleup["results"][-1]["residual"]
        with self.assertRaisesRegex(EvidenceError, "analytic-bound"):
            normalize(self.scaleup, SCALEUP.name)

    def test_bound_lower_value_is_recomputed_even_when_width_is_consistent(self):
        row = self.scaleup["results"][-1]
        row["free_boson_lower_bound_shifted"] = -100.0
        row["ground_bracket_width"] = row["variational_upper_bound_shifted"] + 100.0
        with self.assertRaisesRegex(EvidenceError, "Gamma-sector"):
            normalize(self.scaleup, SCALEUP.name)

    def test_positive_shifted_energy_fails_the_native_bound_gate(self):
        row = self.scaleup["results"][-1]
        row["energy_shifted"] = row["rayleigh_shifted"] = 13.0
        row["energy_physical"] = row["shift"] + 13.0
        row["variational_upper_bound_shifted"] = 13.0 + 1e-9
        row["ground_bracket_width"] = row["variational_upper_bound_shifted"] - row["free_boson_lower_bound_shifted"]
        with self.assertRaisesRegex(EvidenceError, "Gamma-sector"):
            normalize(self.scaleup, SCALEUP.name)

    def test_solver_coverage_cannot_hide_a_missing_case(self):
        self.scaleup["results"].pop()
        with self.assertRaisesRegex(EvidenceError, "coverage"):
            normalize(self.scaleup, SCALEUP.name)

    def test_required_solver_cannot_be_optional_skip(self):
        self.scaleup["coverage"]["required_solver_lengths"].append(32)
        with self.assertRaisesRegex(EvidenceError, "mandatory coverage"):
            normalize(self.scaleup, SCALEUP.name)

    def test_completion_lengths_are_integer_sets(self):
        for value in ([16, 48, 50, 52, 52], [True, 48, 50, 52], [16, 48, 50, 52.0]):
            candidate = copy.deepcopy(self.scaleup)
            candidate["coverage"]["solver_completed_lengths"] = value
            with self.assertRaises(EvidenceError):
                normalize(candidate, SCALEUP.name)

    def test_source_and_caption_defining_fixture_is_enforced(self):
        for field, value in (("spin_flips", 3.0), ("solver", "dense"),
                             ("raw_ranks_and_csr_offsets", "signed int32"),
                             ("energy_shift", "zero"), ("hamiltonian", "Ising")):
            candidate = copy.deepcopy(self.scaleup)
            candidate["fixture"][field] = value
            with self.assertRaisesRegex(EvidenceError, "fixture field"):
                normalize(candidate, SCALEUP.name)

    def test_burnside_dimension_must_match_native_count(self):
        self.scaleup["independent_review"]["burnside_counts"][-1]["dimension"] += 1
        with self.assertRaisesRegex(EvidenceError, "Burnside"):
            normalize(self.scaleup, SCALEUP.name)

    def test_int32_indices_and_int64_offsets_are_separate(self):
        for key, value in (("dimension", 2147483648), ("records", 9223372036854775807)):
            candidate = copy.deepcopy(self.scaleup)
            candidate["results"][-1][key] = value
            with self.assertRaisesRegex(EvidenceError, "int32|int64"):
                normalize(candidate, SCALEUP.name)

    def test_timing_gate_and_spread_are_recomputed(self):
        for key, value in (("hx_all_blocks_ge_0p2s", False), ("hx_block_spread", 1.0),
                           ("hx_performance_eligible", False), ("hx_seconds", 0.1)):
            candidate = copy.deepcopy(self.scaleup)
            candidate["results"][-1][key] = value
            with self.assertRaises(EvidenceError):
                normalize(candidate, SCALEUP.name)

    def test_long_blocks_do_not_qualify_comparative_performance(self):
        self.scaleup["timing_qualification"]["publication_performance_qualified"] = True
        with self.assertRaisesRegex(EvidenceError, "performance study"):
            normalize(self.scaleup, SCALEUP.name)

    def test_repeated_blocks_are_not_independent_campaign_repeats(self):
        for value in (5, True):
            candidate = copy.deepcopy(self.scaleup)
            candidate["timing_qualification"]["independent_campaign_repetitions"] = value
            with self.assertRaisesRegex(EvidenceError, "repeat statistics"):
                normalize(candidate, SCALEUP.name)

    def test_solver_duration_is_inside_the_driver_parent(self):
        self.scaleup["results"][-1]["solver_seconds"] = self.scaleup["results"][-1]["driver_seconds"]
        with self.assertRaisesRegex(EvidenceError, "parent timer"):
            normalize(self.scaleup, SCALEUP.name)

    def test_timeout_and_missing_sample_proof_are_rejected(self):
        candidate = copy.deepcopy(self.scaleup)
        candidate["results"][-1]["timeout"] = True
        with self.assertRaises(EvidenceError):
            normalize(candidate, SCALEUP.name)
        candidate = copy.deepcopy(self.scaleup)
        del candidate["results"][-1]["proof_sha256"]["hx-samples.txt"]
        with self.assertRaisesRegex(EvidenceError, "sample digest"):
            normalize(candidate, SCALEUP.name)

    def test_export_keeps_campaigns_and_missing_solver_fields_separate(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "new"
            manifest = build([LEX, SCALEUP, CAPACITY], out, make_figures=False)
            self.assertEqual(manifest["rows"], {"lex_cases": 12, "lex_scaleup": 8,
                                                "spin_capacity": 4, "synthetic_capacity": 4})
            with (out / "lex_scaleup.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            hx = next(r for r in rows if r["length"] == "32")
            solver = next(r for r in rows if r["length"] == "52")
            self.assertEqual(hx["solver_seconds"], "")
            self.assertEqual(hx["residual"], "")
            self.assertEqual(solver["source_id"], SCALEUP.name)
            self.assertEqual(solver["performance_qualified"], "False")
            self.assertAlmostEqual(float(solver["residual"]), 1.2846743992918163e-14)
            captions = (out / "CAPTIONS.md").read_text()
            self.assertIn("## lex_dimensions", captions)
            self.assertIn("## scaleup_solver_checks", captions)
            self.assertIn("not an eigenpair residual", captions)
            self.assertEqual(read_json(out / "normalized.json")["sources"][SCALEUP.name]["evidence"], self.scaleup)


if __name__ == "__main__":
    unittest.main()
