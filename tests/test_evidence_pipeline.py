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


if __name__ == "__main__":
    unittest.main()
