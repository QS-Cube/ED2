#!/usr/bin/env python3
"""Build all capacity figure data from reviewed records without transcription."""
from __future__ import print_function

import argparse
import csv
import json
import platform
import sys
from pathlib import Path

from normalize import EvidenceError, normalize, read_json, require, sha256, verify_raw


LEX_FIELDS = ["source_id", "case", "evidence_class", "length", "sites", "stage", "status",
              "raw_dimension", "dimension", "records", "solver_status", "performance_qualified",
              "setup_seconds", "basis_enumeration_seconds", "basis_seconds", "cache_seconds",
              "hx_seconds", "hx_all_blocks_ge_0p2s", "driver_seconds", "wall_seconds",
              "measured_nonoverlap_seconds", "driver_uninstrumented_seconds",
              "peak_rss_kib", "peak_rss_bytes", "table_bytes", "peak_table_bytes",
              "analytic_relative_residual"]
SPIN_FIELDS = ["source_id", "case", "evidence_class", "spin_sites", "status", "dimension",
               "raw_dimension", "records", "solver_status", "checkpoint_status", "observables_status",
               "ground_energy", "residual", "lanczos_iterations", "wall_seconds", "peak_rss_kib",
               "peak_rss_bytes", "planned_peak_bytes", "performance_qualified"]
SYNTHETIC_FIELDS = ["source_id", "case", "evidence_class", "status", "dimension", "row_width",
                    "records", "rowptr_extent", "terminal_offset", "last_target",
                    "crosses_int32_offset", "actual_threads", "solver_status", "wall_seconds",
                    "peak_rss_kib", "peak_rss_bytes", "payload_bytes", "performance_qualified"]
SCALEUP_FIELDS = LEX_FIELDS + ["basis_status", "hx_status", "checkpoint_status", "observables_status",
                             "solver_seconds", "solver_steps", "energy_shifted", "energy_physical",
                             "rayleigh_shifted", "shift", "residual", "psi_norm",
                             "free_boson_lower_bound_shifted", "variational_upper_bound_shifted",
                             "ground_bracket_width", "ground_state_certified",
                             "numerical_bounds_interval_certified", "dimension_fraction_int32",
                             "records_exceed_int32", "hx_block_spread", "hx_performance_eligible"]


def write_json(path, data):
    path.write_text(json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def captions(bundle):
    lines = ["# Reproducible capacity figure captions", "",
             "These exports describe recorded capacity and correctness observations. "
             "They do not establish comparative performance, strong scaling, or a general "
             "interacting eigensolve at the signed-int32 endpoint.", ""]
    if bundle["lex_cases"]:
        origin = next(v for v in bundle["sources"].values()
                      if v["evidence"]["schema"] == "ed2-lex-capacity-evidence-derived-v1")
        data = origin["evidence"]
        lengths = data["coverage"]["hx_completed_lengths"]
        lines += ["## lex_dimensions", "",
                  "Raw retained dimension and constructed symmetry-basis dimension for the "
                  "periodic cubic spin-1/2 nearest-neighbor Heisenberg model (J=1), three spin flips, "
                  "Gamma and the trivial full Oh representation. L = %s. " % ", ".join(map(str, lengths)) +
                  "Both basis and cached Hamiltonian-action stages completed; no eigensolver, "
                  "checkpoint or observable calculation was run. Points are completed cases, not "
                  "extrapolated capacity limits.", "",
                  "## lex_memory", "",
                  "Per-child Linux wait4 peak RSS for the Hx process, and the resident lex-table "
                  "array payload. The table payload is part of the process memory and must not "
                  "be added to RSS. Neither curve represents scheduler allocation or all "
                  "filesystem page-cache memory. " + data["run"]["memory_note"], "",
                  "## lex_diagnostic_timings", "",
                  "Left: basis and cache construction times from each same Hx child process; "
                  "group setup and enumeration are nested within basis time and are not summed "
                  "again. The separately executed basis-only cases remain in the CSV/JSON but "
                  "are not spliced into these Hx process timings. Right: the median of each "
                  "measured block's time divided by its own action count. " +
                  data["timing_qualification"]["note"] + " Actual native teams used %d threads. " %
                  data["run"]["actual_threads_per_large_case"] +
                  "No spread or speedup is inferred from this one campaign.", ""]
    if bundle.get("lex_scaleup"):
        origin = next(v for v in bundle["sources"].values()
                      if v["evidence"]["schema"] == "ed2-lex-scaleup-evidence-derived-v1")
        data = origin["evidence"]
        lengths = data["coverage"]["hx_completed_lengths"]
        solvers = data["coverage"]["solver_completed_lengths"]
        lines += ["## scaleup_dimensions_memory", "",
                  "One completed scaleup campaign for the periodic cubic spin-1/2 nearest-neighbor "
                  "Heisenberg fixture (J=1), three spin flips, Gamma and trivial full Oh symmetry. "
                  "Basis and cached Hx completed at L = %s. " % ", ".join(map(str, lengths)) +
                  "Left: unreduced three-spin-flip sector and constructed reduced dimensions, with the signed-int32 "
                  "index endpoint as a reference. Right: whole child-process peak RSS and resident "
                  "lex-table payload. The payload is already included in RSS; the two curves must "
                  "not be added. Points are actual completed cases, not extrapolated limits. " +
                  data["run"]["memory_note"], "",
                  "## scaleup_diagnostic_timings", "",
                  "Left: basis and cache times in each same Hx/solver child; the conventional-Lanczos "
                  "stage is shown only where it ran, at L = %s. " % ", ".join(map(str, solvers)) +
                  "A missing solver point means NOT_RUN, never zero time. Group setup and basis "
                  "enumeration are included in basis time, not added again. Right: median block "
                  "time per Hx, from five blocks per child. " + data["timing_qualification"]["note"] +
                  " Native teams used %d threads. " % data["run"]["actual_threads_per_large_case"] +
                  "Duration/spread eligibility is a within-child diagnostic gate, not a repeat "
                  "study or measured speedup. The L52 timing increase is retained without assigning "
                  "a hardware or software cause.", "",
                  "## scaleup_solver_checks", "",
                  "Returned-vector checks for the completed conventional-Lanczos cases only. "
                  "Left: absolute residual norm and the difference between the reported shifted "
                  "energy and a fresh Hx Rayleigh quotient. The acceptance thresholds are "
                  "residual <= 1e-6 J, energy/Rayleigh difference <= 1e-8 J, and norm error <= 1e-10. "
                  "Right: the runner's numerical comparison width between an analytic free-boson "
                  "lower bound and Rayleigh value plus 1e-9 J. This width is not an eigenpair residual, "
                  "a statistical error bar, or an interval-certified ground-state energy error. "
                  "A small residual alone does not prove that the selected state is the lowest "
                  "eigenstate. Checkpoint and observable calculations were not run.", ""]
    if bundle["spin_capacity"] or bundle["synthetic_capacity"]:
        origin = next(v for v in bundle["sources"].values() if "lex" not in v["evidence"]["schema"])
        data = origin["evidence"]
        lines += ["## capacity_memory", "",
                  "Left: the analytic diagonal spin fixture H=-S_1^z, all spin-1/2 occupations "
                  "except the all-up vacuum (D=2^N-1), identity symmetry, ordinary native basis, "
                  "cache/CSR and conventional Lanczos. This operator has only two distinct "
                  "eigenvalues. Right: separately allocated synthetic CSR action checks, with "
                  "three or 37 records per row and no eigensolver. The vertical dotted line is "
                  "D=2,147,483,647. RSS is the individual child high-water mark; the two panels "
                  "are different fixture classes, not competing algorithms. " +
                  data["validation"]["peak_rss_definition"], ""]
    lines += ["## Source identities and processing", ""]
    for key, origin in sorted(bundle["sources"].items()):
        data = origin["evidence"]
        source = data["source"]
        commit = source.get("production_and_harness_match_commit", source.get("production_source_matches_commit"))
        lines += ["- `%s`: reviewed JSON SHA-256 `%s`; native source `%s@%s`; "
                  "result archive `%s` SHA-256 `%s`. Retained raw-file check: `%s`." %
                  (key, origin["input_sha256"], source["repository"], commit,
                   data["result_archive"]["filename"], data["result_archive"]["sha256"],
                   origin["raw_verification"]["status"])]
    lines += ["", "All complete input metadata and raw-file digest maps are retained in "
              "`normalized.json`. Missing CSV measurements are empty fields, not zero. "
              "The artifact manifest identifies the exact normalizer/renderer bytes and "
              "export dependencies. Rebuilding figures does not rerun the native calculation "
              "or independently recover deleted bulk basis/Hx streams.", ""]
    return "\n".join(lines)


def build(inputs, out, raw_roots=None, make_figures=True):
    raw_roots = raw_roots or {}
    bundle = {"schema": "ed2-capacity-figure-data-v1", "sources": {},
              "lex_cases": [], "spin_capacity": [], "synthetic_capacity": []}
    schemas = set()
    for path in sorted(map(Path, inputs), key=lambda p: p.name):
        require(path.name not in bundle["sources"], "duplicate input basename: " + path.name)
        data = read_json(path)
        tables = normalize(data, path.name)
        require(data["schema"] not in schemas, "only one reviewed campaign per schema is supported")
        schemas.add(data["schema"])
        verified = ({"status": "NOT_REQUESTED", "retained_files_checked": 0,
                     "bulk_deleted_streams_rehashed": False} if path.name not in raw_roots
                    else verify_raw(data, raw_roots[path.name]))
        bundle["sources"][path.name] = {"input_sha256": sha256(path), "evidence": data,
                                      "raw_verification": verified}
        if data["schema"] == "ed2-lex-scaleup-evidence-derived-v1":
            bundle.setdefault("lex_scaleup", []).extend(tables[0])
        else:
            for key, rows in zip(("lex_cases", "spin_capacity", "synthetic_capacity"), tables):
                bundle[key].extend(rows)
    require(bool(schemas), "at least one audited input is required")
    require(set(raw_roots) <= set(bundle["sources"]), "raw directory has no matching input basename")
    out = Path(out)
    require(not out.exists(), "output already exists; use a fresh output directory")
    out.mkdir(parents=True)
    try:
        write_json(out / "normalized.json", bundle)
        for filename, rows, fields in (("lex_cases.csv", bundle["lex_cases"], LEX_FIELDS),
                                       ("spin_capacity.csv", bundle["spin_capacity"], SPIN_FIELDS),
                                       ("synthetic_capacity.csv", bundle["synthetic_capacity"], SYNTHETIC_FIELDS)):
            write_csv(out / filename, rows, fields)
        if bundle.get("lex_scaleup"):
            write_csv(out / "lex_scaleup.csv", bundle["lex_scaleup"], SCALEUP_FIELDS)
        (out / "CAPTIONS.md").write_text(captions(bundle), encoding="utf-8")
        renderer = {"status": "NOT_REQUESTED"}
        if make_figures:
            from render import figures
            renderer = figures(bundle, out)
            renderer["status"] = "PASS"
        code = Path(__file__).resolve().parent
        manifest = {"schema": "ed2-evidence-export-manifest-v1", "status": "PASS",
                    "claims": "Recorded capacity/correctness; all timings diagnostic",
                    "python_version": platform.python_version(), "renderer": renderer,
                    "source_json_sha256": {k: v["input_sha256"] for k, v in bundle["sources"].items()},
                    "producer_sha256": {name: sha256(code / name) for name in
                                        ("build_figures.py", "normalize.py", "render.py")},
                    "rows": {k: len(bundle[k]) for k in
                             ("lex_cases", "spin_capacity", "synthetic_capacity", "lex_scaleup") if k in bundle},
                    "artifacts": {p.name: sha256(p) for p in sorted(out.iterdir()) if p.is_file()}}
        write_json(out / "manifest.json", manifest)
        (out / "SHA256SUMS").write_text("".join("%s  %s\n" % (sha256(p), p.name)
                                                for p in sorted(out.iterdir()) if p.is_file()), encoding="utf-8")
        return manifest
    except Exception as exc:
        for name in ("manifest.json", "SHA256SUMS"):
            if (out / name).exists():
                (out / name).unlink()
        write_json(out / "pipeline-failure.json", {"status": "FAIL", "error": str(exc)})
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", action="append", help="Reviewed capacity evidence JSON; repeat for distinct schemas")
    parser.add_argument("--out", required=True, help="New output directory; existing paths are refused")
    parser.add_argument("--no-figures", action="store_true", help="Use only the Python standard library")
    parser.add_argument("--verify-raw", action="append", default=[], metavar="INPUT_BASENAME=RUN_DIR",
                        help="Rehash retained source and raw files in an extracted result directory")
    args = parser.parse_args()
    try:
        raw_roots = {}
        for spec in args.verify_raw:
            require("=" in spec, "--verify-raw requires INPUT_BASENAME=RUN_DIR")
            name, directory = spec.split("=", 1)
            require(name and directory and name not in raw_roots, "invalid or duplicate --verify-raw mapping")
            raw_roots[name] = directory
        root = Path(__file__).resolve().parents[2]
        inputs = args.input or [root / "docs/vp/data/capacity-node384-20261207.json",
                                root / "docs/vp/data/lex-capacity-node384-20261207.json",
                                root / "docs/vp/data/lex-scaleup-node384-20261207.json"]
        manifest = build(inputs, args.out, raw_roots, not args.no_figures)
        print("ED2_EVIDENCE_EXPORT_PASS " + json.dumps(manifest["rows"], sort_keys=True))
        return 0
    except (EvidenceError, OSError, ImportError) as exc:
        print("ED2_EVIDENCE_EXPORT_FAIL: " + str(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
