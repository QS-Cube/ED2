#!/usr/bin/env python3
"""Qualify generic cache controls against disabled and frozen-main binaries.

Reuse the independent dense-H fixtures, verify complete ordered CSR records
and two complex H*x vectors for every case, and require old/new bit identity
within each layout. Cross-layout fast-math differences retain the established
numeric tolerance. This is a small-system correctness test, not a capacity or
performance claim.
"""
import argparse
import itertools
import json
import os
from pathlib import Path
import re
import subprocess

from cpc_cache_hotpath_regression import CASES, LAYOUTS, inputs, difference
from cpc_coeff_cache_bound_regression import parse_values, sha
from cpc_csr_main_regression import COLUMNS


CONTROLS = ("ED2_CACHE_OCCUPATIONS", "ED2_CSR_SPOOL_FIRST_TOUCH", "ED2_CSR_PARALLEL_PACK")


def run(driver, work, case, layout, team, controls, timeout, succeeds=True, diagnostic=None):
    dimension = inputs(work, case, layout)
    env = {key: value for key, value in os.environ.items() if not key.startswith("ED2_")}
    csr, release, direct = LAYOUTS[layout]
    env.update(ED2_CSR_COMPLEX_CACHE=csr, ED2_CSR_RELEASE_PADDED_CACHE=release,
               ED2_CSR_DIRECT_BUILD=direct, ED2_CACHE_COEFF_BOUND="1",
               ED2_CSR_DIRECT_BATCH_ROWS="7",
               ED2_CSR_DIRECT_METHOD="spool" if layout == "spool" else "two_pass",
               OMP_NUM_THREADS=str(team), OMP_DYNAMIC="FALSE",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    env.update(controls)
    with (work / "input.dat").open("rb") as inp:
        proc = subprocess.run([str(driver)], cwd=str(work), stdin=inp, env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=timeout)
    log = proc.stdout.decode(errors="replace")
    (work / "stdout.log").write_text(log)
    assert (proc.returncode == 0) == succeeds, (work, proc.returncode, log[-2500:])
    if diagnostic:
        assert diagnostic in log, (work, "missing diagnostic", diagnostic, log[-2500:])
    if not succeeds:
        return {"expected_failure": diagnostic, "returncode": proc.returncode}
    assert log.count("CPC_CSR_DENSE_REFERENCE_PASS") == 2, (work, "dense reference proofs")
    assert "CPC_CSR_H_VECTOR_DIM={}".format(dimension) in log
    assert "CPC_CSR_H_VECTOR_COUNT=2" in log
    arrays = work / "csr_arrays.bin"
    assert arrays.exists() == (csr == "1")
    proof = work / "csr_matvec_bits.txt"
    values = parse_values(proof)
    assert len(values) == 2 * dimension
    match = re.search(r"^ED2_CACHE_OCCUPATION_ROWS (\d+)$", log, re.MULTILINE)
    rows = int(match.group(1)) if match else None
    match = re.search(r"^ED2_CACHE_OCCUPATION_PEAK_BYTES (\d+)$", log, re.MULTILINE)
    peak = int(match.group(1)) if match else None
    if peak is not None:
        assert peak <= min(65536 * team, 8 * 1024 * 1024), (work, "histogram limit")
    return {"hx_sha256": sha(proof), "csr_sha256": sha(arrays) if arrays.exists() else None,
            "inputs": [sha(work / name) for name in COLUMNS], "values": values,
            "dimension": dimension, "occupation_rows": rows, "occupation_peak_bytes": peak}


def identical(reference, candidate, label):
    for name in ("inputs", "dimension", "csr_sha256", "hx_sha256"):
        assert reference[name] == candidate[name], (label, name, "strict cross-build/control difference")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--driver", type=Path, required=True)
    parser.add_argument("--reference-driver", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", default="1,4")
    parser.add_argument("--timeout", type=int, default=180)
    parser.add_argument("--allow-fp-reassociation", action="store_true")
    args = parser.parse_args()
    driver = args.driver.resolve(strict=True)
    reference = args.reference_driver.resolve(strict=True)
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    teams = [int(t) for t in args.threads.split(",")]
    assert teams and all(t > 0 for t in teams)
    disabled = dict((name, "0") for name in CONTROLS)
    records = []
    rejections = []
    run_count = 0
    for case, team in itertools.product(CASES, teams):
        baseline = None
        for layout in LAYOUTS:
            if case == "vacuum" and layout == "partial":
                continue
            name = "{}-t{}-{}".format(case, team, layout)
            old = run(reference, root / (name + "-reference"), case, layout, team, {}, args.timeout)
            off = run(driver, root / (name + "-disabled"), case, layout, team, disabled, args.timeout)
            on = run(driver, root / (name + "-default"), case, layout, team, {}, args.timeout)
            run_count += 3
            identical(old, off, name + " disabled versus main")
            identical(off, on, name + " defaults versus disabled")
            assert off["occupation_rows"] == 0 and off["occupation_peak_bytes"] == 0
            if case == "mixed_tensor" and layout != "uncached":
                assert on["occupation_rows"] > 0, (name, "histogram fast path not exercised")
                assert on["occupation_peak_bytes"] > 0
            elif case in ("vacuum", "one_flip", "one_slot", "sparse", "zero") or layout == "uncached":
                assert on["occupation_rows"] == 0, (name, "bounded/sparse fallback not exercised")
            if baseline is None:
                baseline = on
            delta, scale = difference(baseline["values"], on["values"])
            if layout in ("partial", "uncached"):
                assert delta <= 1e-10 * scale, (name, "cross-layout", delta)
            elif args.allow_fp_reassociation:
                assert delta <= 1e-12 * scale, (name, "cross-layout", delta)
            else:
                assert baseline["hx_sha256"] == on["hx_sha256"], (name, "cross-layout bits")
            # Independently disable each applicable accelerator with the
            # others enabled, which exercises the actual generic fallback.
            controls = ["ED2_CACHE_OCCUPATIONS"] if layout != "uncached" else []
            if layout == "spool":
                controls.append("ED2_CSR_SPOOL_FIRST_TOUCH")
            if layout in ("retained", "released"):
                controls.append("ED2_CSR_PARALLEL_PACK")
            for control in controls:
                item = run(driver, root / (name + "-without-" + control), case, layout, team,
                           {control: "0"}, args.timeout)
                run_count += 1
                identical(on, item, name + " " + control)
            records.append(dict(case=case, threads=team, layout=layout,
                                **dict((key, value) for key, value in on.items() if key != "values")))
        print("CAPACITY_CSR_CONTROLS_PASS case={} threads={}".format(case, team), flush=True)
    active = {"ED2_CACHE_OCCUPATIONS": "padded", "ED2_CSR_SPOOL_FIRST_TOUCH": "spool",
              "ED2_CSR_PARALLEL_PACK": "retained"}
    inactive = {"ED2_CACHE_OCCUPATIONS": "uncached", "ED2_CSR_SPOOL_FIRST_TOUCH": "two_pass",
                "ED2_CSR_PARALLEL_PACK": "spool"}
    for control in CONTROLS:
        for number, invalid in enumerate(("2", "", "1" * 40)):
            label = "reject-{}-{}".format(control, number)
            item = run(driver, root / label, "mixed_tensor", active[control], teams[0],
                       {control: invalid}, args.timeout, succeeds=False, diagnostic=control)
            run_count += 1
            rejections.append(dict(control=control, value=invalid, **item))
        name = "inactive-{}".format(control)
        item = run(driver, root / name, "mixed_tensor", inactive[control], teams[0],
                   {control: "invalid-ignored"}, args.timeout)
        run_count += 1
        ref = next(row for row in records if row["case"] == "mixed_tensor" and
                   row["threads"] == teams[0] and row["layout"] == inactive[control])
        identical(ref, item, name)
    result = {"status": "PASS", "native_runs": run_count, "case_layout_thread_conditions": len(records),
              "strict_main_comparisons": len(records), "expected_rejections": rejections,
              "crossbuild_policy": "strict_bits", "records": records,
              "driver_sha256": sha(driver), "reference_driver_sha256": sha(reference),
              "scope": "small generic fixtures; not a physical near-INT32_MAX allocation"}
    (root / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print("CAPACITY_CSR_OPTIMIZATIONS_PASS runs={}".format(run_count), flush=True)


if __name__ == "__main__":
    main()
