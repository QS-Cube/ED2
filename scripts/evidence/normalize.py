"""Validate the reviewed PRESTO capacity evidence formats.

This is an evidence reader, not a producer of new native measurements.
The normalization path uses Python 3.6's standard library only.
"""
from __future__ import print_function

import copy
import hashlib
import json
import math
import re
import statistics
from pathlib import Path

INT32_MAX = 2147483647
INT64_MAX = 9223372036854775807
GIB = 1024 ** 3
SCHEMAS = ("ed2-capacity-evidence-derived-v1",
           "ed2-lex-capacity-evidence-derived-v1",
           "ed2-lex-scaleup-evidence-derived-v1")


class EvidenceError(ValueError):
    """An input cannot support this reader's explicitly limited claims."""


def require(condition, message):
    if not condition:
        raise EvidenceError(message)


def number(value, label, positive=False):
    require(type(value) in (int, float) and math.isfinite(value),
            label + " must be a finite number, not a boolean or string")
    require(value > 0 if positive else value >= 0, label + " is out of range")
    return value


def integer(value, label, minimum=1):
    require(type(value) is int and value >= minimum,
            label + " must be an integer >= " + str(minimum))
    return value


def text(value, label):
    require(isinstance(value, str) and bool(value.strip()), label + " is missing")
    return value


def digest(value, label, length=64):
    require(isinstance(value, str) and
            re.fullmatch("[0-9a-f]{%d}" % length, value) is not None,
            label + " is not a lowercase hexadecimal digest")
    return value


def hashes(mapping, label):
    require(isinstance(mapping, dict) and bool(mapping), label + " is missing")
    for name, value in mapping.items():
        p = Path(text(name, label + " path"))
        require(not p.is_absolute() and ".." not in p.parts,
                label + " contains an unsafe relative path")
        digest(value, label + "/" + name)


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def close(a, b, label):
    require(math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-10),
            label + " is inconsistent")


def passed(row, label, return_key="returncode"):
    require(isinstance(row, dict), label + " must be a JSON object")
    require(row.get("status") == "PASS", label + " is not PASS")
    require(type(row.get(return_key)) is int and row[return_key] == 0,
            label + " does not have an integer zero return code")


def _pairs(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate JSON field: " + key)
        result[key] = value
    return result


def _constant(value):
    raise EvidenceError("non-finite JSON constant: " + value)


def read_json(path):
    try:
        with Path(path).open(encoding="utf-8") as stream:
            return json.load(stream, object_pairs_hook=_pairs, parse_constant=_constant)
    except (ValueError, OSError) as exc:
        raise EvidenceError("%s: %s" % (path, exc))


def _provenance(data):
    require(isinstance(data, dict), "evidence must be a JSON object")
    require(data.get("schema") in SCHEMAS, "unsupported evidence schema; review a final archive first")
    source, run = data["source"], data["run"]
    passed(run, "campaign", "runner_returncode")
    text(source["repository"], "source repository")
    commit_key = ("production_and_harness_match_commit" if data["schema"] == SCHEMAS[1]
                  else "production_source_matches_commit")
    digest(source[commit_key], "production source commit", 40)
    hashes(source["source_snapshot_sha256"], "source snapshot hashes")
    archive = data["result_archive"]
    text(archive["filename"], "result archive filename")
    digest(archive["sha256"], "result archive digest")
    integer(archive["bytes"], "result archive bytes")
    text(run["compiler"], "compiler")
    require(isinstance(run["compiler_flags"], list) and run["compiler_flags"] and
            all(isinstance(v, str) for v in run["compiler_flags"]), "compiler flags are missing")
    number(run["wall_seconds"], "campaign duration", positive=True)
    integer(run["declared_memory_bytes"], "declared memory budget")
    text(run["started_utc"], "campaign start")
    text(run["ended_utc"], "campaign end")
    return source[commit_key]


def _case(row, label):
    passed(row, label)
    for flag in ("timeout", "incomplete"):
        require(flag not in row or row[flag] is False,
                label + " has an incomplete or timeout flag")
    require("completed" not in row or row["completed"] is True,
            label + " has a contradictory completion flag")
    d = integer(row["dimension"], label + " dimension")
    require(d <= INT32_MAX, label + " exceeds signed int32 index range")
    integer(row["peak_rss_kib"], label + " RSS KiB")
    number(row["wall_seconds"], label + " wall time", positive=True)


def _capacity(data, source_id):
    require(data["validation"]["source_hashes_match_recorded"] is True and
            data["validation"]["all_10_native_sources_match_repository"] is True,
            "capacity source review is incomplete")
    hashes(data["validation"]["raw_artifact_sha256"], "capacity raw hashes")
    model = data["spin_model"]
    capacity_contract = {
        "hamiltonian": "H = -S_1^z", "exact_spectrum": [-0.5, 0.5],
        "spin_per_site": 0.5, "NODmin": 1, "NODmax": "N",
        "basis_space": "All spin occupations except the all-up vacuum; D=2^N-1",
        "basis_method": "lex-v1, two_pass", "record_count": "E=D",
        "solver": "ALG=1 conventional Lanczos",
        "symmetry": "Identity group; L1=...=L6=1 and M1=...=M6=0"}
    for field, expected in capacity_contract.items():
        require(model[field] == expected and type(model[field]) is type(expected),
                "capacity fixture field %s differs from the reviewed v1 contract" % field)
    require(data["spin_model"]["checkpoint_read_write"] is False and
            data["spin_model"]["observables"] is False,
            "endpoint checkpoint/observable claims require a separate reviewed format")
    require(isinstance(data["spin_solver_results"], list) and data["spin_solver_results"],
            "missing diagonal-spin results")
    require(isinstance(data["synthetic_csr_results"], list) and data["synthetic_csr_results"],
            "missing synthetic CSR results")
    spin, synthetic = [], []
    for row in data["spin_solver_results"]:
        label = "spin-N%s" % row["spin_sites"]
        _case(row, label)
        n = integer(row["spin_sites"], label + " sites")
        require(n <= 31 and row["dimension"] == 2 ** n - 1, label + " dimension is inconsistent")
        integer(row["raw_dimension"], label + " raw dimension")
        integer(row["records"], label + " records")
        require(row["raw_dimension"] == row["dimension"] == row["records"],
                label + " must have D=raw D=E")
        integer(row["lanczos_iterations"], label + " Lanczos iterations")
        require(type(row["ground_energy"]) in (int, float) and math.isfinite(row["ground_energy"]),
                label + " has non-finite energy")
        require(row["expected_energy"] == -0.5 and abs(row["ground_energy"] + 0.5) <= 1e-9,
                label + " fails the energy criterion")
        require(number(row["residual"], label + " residual") <= 1e-6,
                label + " fails the residual criterion")
        integer(row["planned_peak_bytes"], label + " planned payload")
        normalized = copy.deepcopy(row)
        normalized.update(source_id=source_id, case=label,
                          evidence_class="diagonal_spin_eigensolve", solver_status="PASS",
                          checkpoint_status="NOT_RUN", observables_status="NOT_RUN",
                          peak_rss_bytes=row["peak_rss_kib"] * 1024,
                          performance_qualified=False)
        spin.append(normalized)
    for row in data["synthetic_csr_results"]:
        label = "synthetic-D%s-W%s" % (row["dimension"], row["row_width"])
        _case(row, label)
        w = integer(row["row_width"], label + " width")
        for field in ("records", "terminal_offset", "rowptr_extent", "last_target"):
            integer(row[field], label + " " + field)
        require(row["records"] == row["dimension"] * w, label + " record count is inconsistent")
        require(row["terminal_offset"] == row["records"] + 1 and
                row["rowptr_extent"] == row["dimension"] + 1 and
                row["last_target"] == row["dimension"], label + " integer boundary data are inconsistent")
        require(type(row["crosses_int32_offset"]) is bool and
                row["crosses_int32_offset"] == (row["terminal_offset"] > INT32_MAX),
                label + " int32 offset classification is inconsistent")
        integer(row["actual_threads"], label + " actual threads")
        integer(row["payload_bytes"], label + " payload bytes")
        require(isinstance(row["modes"], list) and bool(row["modes"]), label + " has no Hx checks")
        for mode in row["modes"]:
            number(mode["hx_seconds"], label + " Hx time", positive=True)
            require(number(mode["max_error"], label + " Hx error") <= 1e-12,
                    label + " fails the Hx error criterion")
        normalized = copy.deepcopy(row)
        normalized.update(source_id=source_id, case=label,
                          evidence_class="synthetic_csr_action", solver_status="NOT_RUN",
                          peak_rss_bytes=row["peak_rss_kib"] * 1024,
                          performance_qualified=False)
        synthetic.append(normalized)
    require(len({r["case"] for r in spin}) == len(spin), "duplicate diagonal-spin case")
    require(len({r["case"] for r in synthetic}) == len(synthetic), "duplicate synthetic case")
    return [], spin, synthetic


def _lex(data, source_id):
    require(data["run"]["audit_status"] == "PASS", "lex audit did not pass")
    integer(data["run"]["actual_threads_per_large_case"], "lex active threads")
    review, coverage = data["independent_review"], data["coverage"]
    require(review["source_snapshot_hashes_match"] is True and
            review["source_snapshot_bytes_match_commit"] is True, "lex source review is incomplete")
    hashes(review["raw_file_sha256"], "lex raw hashes")
    require(coverage["solver_status"] == coverage["checkpoint_status"] ==
            coverage["observables_status"] == "NOT_RUN", "lex v1 reader does not qualify solver results")
    require(coverage["generic_gates"]["status"] == coverage["blas_contract"] == "PASS",
            "lex generic or BLAS gate did not pass")
    lex_contract = {
        "sites": "N=L^3", "spin_per_site": 0.5, "spin_flips": 3,
        "hamiltonian": "J=1 isotropic nearest-neighbor Heisenberg on a periodic simple cubic lattice",
        "symmetry": "Gamma, trivial full Oh representation including inversion",
        "group_order": "48 L^3", "basis": "lex-v1, two_pass",
        "cache": "padded construction, parallel CSR conversion, padded release",
        "uniform_state_energy": "3 N / 4", "uniform_state_coefficients": "proportional to 1/list_r"}
    for field, expected in lex_contract.items():
        require(data["fixture"][field] == expected and type(data["fixture"][field]) is type(expected),
                "lex fixture field %s differs from the reviewed v1 contract" % field)
    qualification = data["timing_qualification"]
    require(qualification["publication_performance_qualified"] is False,
            "lex v1 evidence cannot become a qualified performance study")
    require(qualification["independent_campaign_repetitions"] == 1,
            "repeat statistics require a separately reviewed adapter")
    rows, pairs, blocks = [], {}, []
    require(isinstance(data["results"], list) and data["results"], "missing lex results")
    for row in data["results"]:
        label = text(row["case"], "lex case name")
        _case(row, label)
        require(row["timeout"] is False and row["solver_status"] == "NOT_RUN",
                label + " is incomplete or claims an unsupported solver stage")
        length = integer(row["length"], label + " L")
        stage = row["stage"]
        require(stage in ("basis", "hx"), label + " has an unknown stage")
        require(label == "L%d-m3-%s" % (length, stage), label + " is mislabeled")
        require((length, stage) not in pairs, "duplicate lex case: " + label)
        pairs[(length, stage)] = row
        sites = length ** 3
        require(type(row["raw_dimension"]) is int and
                row["raw_dimension"] == sites * (sites - 1) * (sites - 2) // 6,
                label + " raw dimension is inconsistent")
        hashes(row["proof_sha256"], label + " proof digests")
        require("basis.bin" in row["proof_sha256"], label + " lacks a basis digest")
        integer(row["table_bytes"], label + " resident lex table")
        require(integer(row["peak_table_bytes"], label + " peak lex table") >= row["table_bytes"],
                label + " lex table peak is smaller than its resident payload")
        for name in ("basis_seconds", "setup_seconds", "basis_enumeration_seconds", "driver_seconds"):
            number(row[name], label + " " + name,
                   positive=name in ("basis_seconds", "driver_seconds"))
        close(row["setup_seconds"] + row["basis_enumeration_seconds"], row["basis_seconds"],
              label + " nested basis timers")
        if "peak_rss_gib" in row:
            close(row["peak_rss_gib"], row["peak_rss_kib"] / float(1024 ** 2), label + " RSS conversion")
        measured = row["basis_seconds"]
        normalized = copy.deepcopy(row)
        if stage == "hx":
            integer(row["records"], label + " stored records")
            require("hx.bin" in row["proof_sha256"], label + " lacks an Hx digest")
            require(number(row["analytic_relative_residual"], label + " analytic residual") <= 1e-12,
                    label + " fails the analytic eigenstate residual criterion")
            number(row["cache_seconds"], label + " cache time", positive=True)
            number(row["hx_seconds"], label + " Hx time", positive=True)
            case_blocks = row["hx_blocks"]
            require(isinstance(case_blocks, list) and len(case_blocks) == qualification["hx_blocks_per_case"],
                    label + " Hx block count is inconsistent")
            for index, block in enumerate(case_blocks, 1):
                require(type(block["block"]) is int and block["block"] == index, label + " Hx block order is inconsistent")
                integer(block["repetitions"], label + " action repetitions")
                number(block["seconds"], label + " block duration", positive=True)
            blocks.extend(case_blocks)
            close(statistics.median(b["seconds"] / b["repetitions"] for b in case_blocks),
                  row["hx_seconds"], label + " median block time per action")
            require(type(row["hx_all_blocks_ge_0p2s"]) is bool and
                    row["hx_all_blocks_ge_0p2s"] == all(b["seconds"] >= 0.2 for b in case_blocks),
                    label + " Hx duration classification is inconsistent")
            measured += row["cache_seconds"] + sum(b["seconds"] for b in case_blocks)
        else:
            require(not any(k in row for k in ("cache_seconds", "hx_seconds", "hx_blocks", "records")),
                    label + " basis-only process contains unsupported Hx measurements")
        require(measured <= row["driver_seconds"] + 1e-8 and
                row["driver_seconds"] <= row["wall_seconds"] + 1e-8,
                label + " non-overlapping measured stages exceed their parent timer")
        normalized.update(source_id=source_id, evidence_class="interacting_basis_hx",
                          sites=sites, peak_rss_bytes=row["peak_rss_kib"] * 1024,
                          measured_nonoverlap_seconds=measured,
                          driver_uninstrumented_seconds=max(0.0, row["driver_seconds"] - measured),
                          performance_qualified=False)
        rows.append(normalized)
    for stage, key in (("basis", "basis_completed_lengths"), ("hx", "hx_completed_lengths")):
        completed = coverage[key]
        require(isinstance(completed, list) and len(set(completed)) == len(completed) and
                sorted(completed) == sorted(k[0] for k in pairs if k[1] == stage),
                stage + " completion coverage is inconsistent")
    require(set(coverage["basis_completed_lengths"]) == set(coverage["hx_completed_lengths"]),
            "this paired figure adapter requires both completed stages for every L")
    counts = {r["length"]: r for r in review["burnside_counts"]}
    require(len(counts) == len(review["burnside_counts"]), "duplicate Burnside count")
    for length in coverage["basis_completed_lengths"]:
        a, b = pairs[(length, "basis")], pairs[(length, "hx")]
        require(length in counts and counts[length]["basis_hash_identical"] is True and
                a["dimension"] == b["dimension"] == counts[length]["dimension"] and
                a["proof_sha256"]["basis.bin"] == b["proof_sha256"]["basis.bin"],
                "basis/Hx/independent dimension disagreement at L%d" % length)
        integer(counts[length]["dimension"], "Burnside dimension")
    require(len(blocks) == qualification["hx_blocks_total"] and
            sum(b["seconds"] >= 0.2 for b in blocks) == qualification["hx_blocks_meeting_0p2_seconds"],
            "campaign Hx block qualification is inconsistent")
    return sorted(rows, key=lambda r: (r["length"], r["stage"])), [], []


def _finite(value, label):
    require(type(value) in (int, float) and math.isfinite(value),
            label + " must be finite, not a boolean or string")
    return value


def _lengths(value, label):
    require(isinstance(value, list) and bool(value), label + " is missing")
    for length in value:
        integer(length, label + " length")
    require(len(set(value)) == len(value), label + " contains duplicate lengths")
    return set(value)


def _scaleup(data, source_id):
    """Read the reviewed scaleup campaign, keeping solver coverage explicit.

    The cubic m=3 formulas qualify this recorded fixture, not the general native
    implementation. Source and packaged harness identities are deliberately
    separate: the scaleup driver was not part of the production-source commit.
    """
    run, source = data["run"], data["source"]
    require(run["audit_status"] == "PASS", "scaleup audit did not pass")
    wrapper = run["wrapper"]
    passed(wrapper, "scaleup wrapper", "wrapper_returncode")
    passed(wrapper, "scaleup wrapped runner", "runner_returncode")
    require(type(wrapper["errors"]) is list and wrapper["errors"] == [],
            "scaleup wrapper contains errors")
    for record, label in ((run, "campaign"), (wrapper, "wrapper")):
        for flag in ("timeout", "incomplete"):
            require(record.get(flag, False) is False, "scaleup " + label + " is incomplete or timed out")
        require(record.get("completed", True) is True and record.get("wrapper_error") is None,
                "scaleup " + label + " has contradictory completion metadata")
    require(number(wrapper["wall_seconds"], "scaleup wrapper duration", positive=True) >= run["wall_seconds"],
            "scaleup wrapper duration is smaller than the runner duration")
    integer(run["actual_threads_per_large_case"], "scaleup active threads")
    text(run["memory_note"], "scaleup memory definition")
    package = source["harness_package"]
    text(package["filename"], "scaleup harness package name")
    digest(package["sha256"], "scaleup harness package digest")
    integer(package["bytes"], "scaleup harness package bytes")
    review, coverage = data["independent_review"], data["coverage"]
    for key in ("source_snapshot_hashes_match", "production_source_bytes_match_commit",
                "harness_source_bytes_match_package"):
        require(review[key] is True, "scaleup source review is incomplete: " + key)
    hashes(review["raw_file_sha256"], "scaleup raw hashes")
    require(review["full_large_output_hash_recomputed"] is False,
            "deleted scaleup bulk outputs cannot be independently rehashed")
    require(review["full_eigenvector_residual_independently_recomputed"] is False,
            "absent full eigenvectors cannot support an independent residual replay")
    require(coverage["checkpoint_status"] == coverage["observables_status"] == "NOT_RUN",
            "scaleup v1 does not qualify checkpoint or observable calculations")
    require(coverage["ground_state_certified"] is False,
            "residual and numerical energy bracket do not certify the lowest eigenpair")
    require(coverage.get("numerical_bounds_interval_certified", False) is False,
            "floating-point bound padding is not interval certification")
    require(coverage["generic_gates"]["status"] == coverage["blas_contract"] == "PASS" and
            coverage["solver_status"] == "PASS", "scaleup generic, BLAS or solver gate did not pass")
    generic_count = integer(coverage["generic_gates"]["executions"], "scaleup generic gate count")
    require(generic_count == integer(review["generic_executions_revalidated"], "revalidated generic gates") == 25,
            "scaleup generic execution coverage is inconsistent")
    contract = {
        "sites": "N=L^3", "spin_per_site": 0.5, "spin_flips": 3,
        "hamiltonian": "J=1 isotropic nearest-neighbor Heisenberg on a periodic simple cubic lattice",
        "symmetry": "Gamma, trivial full Oh representation including inversion",
        "group_order": "48 L^3", "basis": "lex-v1, two_pass",
        "cache": "padded construction, parallel CSR conversion, padded release",
        "uniform_state_energy": "3 N / 4", "uniform_state_coefficients": "proportional to 1/list_r",
        "solver": "ALG=1 conventional Lanczos", "energy_shift": "3 N / 4",
        "reduced_indices": "signed int32", "raw_ranks_and_csr_offsets": "signed int64"}
    for field, expected in contract.items():
        require(data["fixture"][field] == expected and type(data["fixture"][field]) is type(expected),
                "scaleup fixture field %s differs from the reviewed v1 contract" % field)
    qualification = data["timing_qualification"]
    require(qualification["publication_performance_qualified"] is False,
            "one scaleup campaign cannot become a qualified performance study")
    require(type(qualification["independent_campaign_repetitions"]) is int and
            qualification["independent_campaign_repetitions"] == 1,
            "scaleup repeat statistics require a separately reviewed adapter")
    integer(qualification["hx_blocks_per_case"], "scaleup Hx blocks per case")
    integer(qualification["hx_blocks_total"], "scaleup total Hx blocks")
    integer(qualification["hx_blocks_meeting_0p2_seconds"], "scaleup eligible Hx blocks", 0)
    require(qualification["hx_blocks_per_case"] == 5, "scaleup v1 requires five Hx blocks per case")
    rows, seen, blocks, solved = [], set(), [], set()
    hx_reviews = review["hx_case_rechecks"]
    require(isinstance(hx_reviews, list) and bool(hx_reviews), "retained Hx case reviews are missing")
    hx_by_case = {}
    for item in hx_reviews:
        name = text(item["case"], "Hx review case")
        require(name not in hx_by_case, "duplicate retained Hx case review")
        require(integer(item["rows"], "retained Hx comparison count") == 66,
                "retained Hx comparison coverage is incomplete")
        number(item["max_absolute_error"], "retained Hx maximum absolute error")
        require(type(item["relative_tolerance"]) is float and item["relative_tolerance"] == 3e-12,
                "retained Hx tolerance differs from the native oracle contract")
        require(number(item["max_tolerance_fraction"], "retained Hx maximum tolerance fraction") <= 1,
                "retained Hx sample error exceeds the native tolerance")
        hx_by_case[name] = item
    require(integer(review["retained_hx_comparisons_replayed"], "retained Hx total comparison count") ==
            66 * len(hx_reviews), "retained Hx total comparison coverage is inconsistent")
    solver_fields = ("solver_seconds", "solver_steps", "energy_shifted", "energy_physical",
                     "rayleigh_shifted", "psi_norm", "residual", "shift",
                     "free_boson_lower_bound_shifted", "variational_upper_bound_shifted",
                     "ground_bracket_width")
    require(isinstance(data["results"], list) and data["results"], "missing scaleup results")
    for row in data["results"]:
        label = text(row["case"], "scaleup case name")
        _case(row, label)
        for key in ("ground_state_certified", "numerical_bounds_interval_certified", "performance_qualified"):
            require(row.get(key, False) is False, label + " contains an unsupported " + key + " claim")
        for key in ("checkpoint_status", "observables_status"):
            require(row.get(key, "NOT_RUN") == "NOT_RUN", label + " contains an unsupported " + key + " claim")
        require(row["timeout"] is False and row["basis_status"] == row["hx_status"] == "PASS",
                label + " has an incomplete basis or Hx stage")
        length = integer(row["length"], label + " L")
        stage = row["stage"]
        require(stage in ("hx", "solve") and label == "L%d-m3-%s" % (length, stage),
                label + " is mislabeled or has an unknown stage")
        require(length not in seen, "duplicate scaleup case at L%d" % length)
        seen.add(length)
        sites = length ** 3
        require(type(row["raw_dimension"]) is int and
                row["raw_dimension"] == sites * (sites - 1) * (sites - 2) // 6 and
                row["raw_dimension"] <= INT64_MAX, label + " raw dimension is inconsistent")
        records = integer(row["records"], label + " stored records")
        require(records < INT64_MAX, label + " terminal CSR offset exceeds int64")
        require(row["dimension"] <= records <= 19 * row["dimension"],
                label + " stored record count exceeds the reviewed fixture row-width bounds")
        hashes(row["proof_sha256"], label + " proof digests")
        require({"basis.bin", "hx-samples.txt"} <= set(row["proof_sha256"]),
                label + " lacks a basis or Hx sample digest")
        integer(row["table_bytes"], label + " resident lex table")
        require(integer(row["peak_table_bytes"], label + " peak lex table") >= row["table_bytes"],
                label + " lex table peak is smaller than its resident payload")
        for name in ("basis_seconds", "setup_seconds", "basis_enumeration_seconds",
                     "cache_seconds", "driver_seconds", "hx_seconds"):
            number(row[name], label + " " + name, positive=True)
        close(row["setup_seconds"] + row["basis_enumeration_seconds"], row["basis_seconds"],
              label + " nested basis timers")
        require(number(row["analytic_relative_residual"], label + " analytic residual") <= 1e-11,
                label + " fails the uniform-state residual criterion")
        number(row["hx_sample_max_absolute_error"], label + " Hx sample error")
        require(label in hx_by_case and math.isclose(row["hx_sample_max_absolute_error"],
                hx_by_case[label]["max_absolute_error"], rel_tol=1e-12, abs_tol=1e-25),
                label + " Hx maximum error disagrees with its retained sample review")
        require(integer(row["sample_checks"], label + " basis sample count") == 33 and
                integer(row["hx_sample_checks"], label + " Hx sample count") == 66,
                label + " has incomplete retained sample checks")
        case_blocks = row["hx_blocks"]
        require(isinstance(case_blocks, list) and len(case_blocks) == 5,
                label + " Hx block count is inconsistent")
        per_action = []
        for index, block in enumerate(case_blocks, 1):
            require(type(block["block"]) is int and block["block"] == index,
                    label + " Hx block order is inconsistent")
            integer(block["repetitions"], label + " action repetitions")
            number(block["seconds"], label + " block duration", positive=True)
            per_action.append(block["seconds"] / block["repetitions"])
        blocks.extend(case_blocks)
        close(statistics.median(per_action), row["hx_seconds"], label + " median Hx time")
        spread = max(per_action) / min(per_action)
        close(number(row["hx_block_spread"], label + " Hx block spread", positive=True),
              spread, label + " Hx spread")
        duration_pass = all(b["seconds"] >= 0.2 for b in case_blocks)
        require(type(row["hx_all_blocks_ge_0p2s"]) is bool and
                row["hx_all_blocks_ge_0p2s"] == duration_pass,
                label + " Hx duration classification is inconsistent")
        require(type(row["hx_performance_eligible"]) is bool and
                row["hx_performance_eligible"] == (duration_pass and spread <= 1.1),
                label + " runner timing eligibility is inconsistent")
        measured = row["basis_seconds"] + row["cache_seconds"] + sum(b["seconds"] for b in case_blocks)
        if stage == "solve":
            require(row["solver_status"] == "PASS", label + " solver did not pass")
            solved.add(length)
            integer(row["solver_steps"], label + " solver steps")
            number(row["solver_seconds"], label + " solver duration", positive=True)
            for name in solver_fields:
                _finite(row[name], label + " " + name)
            require(0 <= row["residual"] <= 1e-6 and abs(row["psi_norm"] - 1) <= 1e-10 and
                    abs(row["energy_shifted"] - row["rayleigh_shifted"]) <= 1e-8,
                    label + " fails the returned-vector accuracy gate")
            require(row["shift"] == 3 * sites / 4.0 and
                    abs(row["energy_physical"] - (row["energy_shifted"] + row["shift"])) <= 1e-8,
                    label + " physical and shifted energies are inconsistent")
            lower, upper = row["free_boson_lower_bound_shifted"], row["variational_upper_bound_shifted"]
            # This discrete formula belongs only to the reviewed cubic m=3,
            # total-momentum-zero fixture. The padding is not interval arithmetic.
            cosine = [math.cos(2 * math.pi * k / length) for k in range(length)]
            expected_lower = -9 + 3 * min(cosine[a] + cosine[b] + cosine[(-a - b) % length]
                                          for a in range(length) for b in range(length)) - 1e-10
            require(abs(lower - expected_lower) <= 1e-12 and upper <= 1e-8,
                    label + " violates the recorded Gamma-sector analytic energy bounds")
            require(abs(upper - (row["rayleigh_shifted"] + 1e-9)) <= 1e-10 and
                    upper >= lower and row["ground_bracket_width"] >= 0 and
                    abs(row["ground_bracket_width"] - (upper - lower)) <= 1e-10,
                    label + " numerical analytic-bound comparison is inconsistent")
            measured += row["solver_seconds"]
        else:
            require(row["solver_status"] == "NOT_RUN" and not any(k in row for k in solver_fields),
                    label + " Hx-only case contains unsupported solver results")
        require(measured <= row["driver_seconds"] + 1e-8 and
                row["driver_seconds"] <= row["wall_seconds"] + 1e-8,
                label + " non-overlapping measured stages exceed their parent timer")
        normalized = copy.deepcopy(row)
        normalized.update(source_id=source_id, evidence_class="interacting_scaleup_eigensolve" if stage == "solve"
                          else "interacting_scaleup_basis_hx", sites=sites,
                          checkpoint_status="NOT_RUN", observables_status="NOT_RUN",
                          ground_state_certified=False, numerical_bounds_interval_certified=False,
                          peak_rss_bytes=row["peak_rss_kib"] * 1024,
                          dimension_fraction_int32=row["dimension"] / float(INT32_MAX),
                          records_exceed_int32=records > INT32_MAX,
                          measured_nonoverlap_seconds=measured,
                          driver_uninstrumented_seconds=max(0.0, row["driver_seconds"] - measured),
                          performance_qualified=False)
        rows.append(normalized)
    for key, actual in (("basis_completed_lengths", seen), ("hx_completed_lengths", seen),
                        ("solver_completed_lengths", solved)):
        require(_lengths(coverage[key], key) == actual, key + " coverage is inconsistent")
    require(set(hx_by_case) == {r["case"] for r in rows}, "retained Hx case coverage is inconsistent")
    for key, actual in (("required_basis_lengths", seen), ("required_hx_lengths", seen),
                        ("required_solver_lengths", solved)):
        require(_lengths(coverage[key], key) <= actual, key + " mandatory coverage is incomplete")
    counts = review["burnside_counts"]
    require(isinstance(counts, list) and len(counts) == len(rows), "scaleup Burnside coverage is incomplete")
    by_length = {}
    for count in counts:
        length = integer(count["length"], "Burnside length")
        require(length not in by_length, "duplicate Burnside length")
        integer(count["dimension"], "Burnside dimension")
        integer(count["burnside_sum"], "Burnside fixed-set sum")
        require(count["burnside_sum"] == count["dimension"] * 48 * length ** 3,
                "Burnside dimension and group order are inconsistent")
        by_length[length] = count
    for row in rows:
        require(row["length"] in by_length and by_length[row["length"]]["dimension"] == row["dimension"],
                "native basis and independent dimension disagree at L%d" % row["length"])
    require(len(blocks) == qualification["hx_blocks_total"] and
            sum(b["seconds"] >= 0.2 for b in blocks) == qualification["hx_blocks_meeting_0p2_seconds"],
            "scaleup Hx block qualification is inconsistent")
    return sorted(rows, key=lambda r: r["length"]), [], []


def normalize(data, source_id):
    """Return normalized tables; no failed or unknown records are discarded."""
    try:
        _provenance(data)
        if data["schema"] == SCHEMAS[0]:
            return _capacity(data, source_id)
        if data["schema"] == SCHEMAS[2]:
            return _scaleup(data, source_id)
        return _lex(data, source_id)
    except (KeyError, TypeError) as exc:
        raise EvidenceError("missing or malformed evidence field: %s" % exc)


def verify_raw(data, root):
    """Rehash only retained files; deleted bulk streams are never claimed checked."""
    root = Path(root).resolve()
    maps = [("source_snapshot/", data["source"]["source_snapshot_sha256"])]
    if data["schema"] == SCHEMAS[0]:
        maps.append(("", data["validation"]["raw_artifact_sha256"]))
    else:
        maps.append(("", data["independent_review"]["raw_file_sha256"]))
    checked, digest_entries = set(), 0
    for prefix, mapping in maps:
        for relative, expected in sorted(mapping.items()):
            label = prefix + relative
            path = (root / label).resolve()
            require(root in path.parents, "raw path escapes evidence directory: " + label)
            require(path.is_file(), "missing retained evidence file: " + label)
            require(sha256(path) == expected, "raw evidence hash mismatch: " + label)
            checked.add(label)
            digest_entries += 1
    return {"status": "PASS", "retained_files_checked": len(checked), "files": sorted(checked),
            "digest_entries_checked": digest_entries,
            "bulk_deleted_streams_rehashed": False}
