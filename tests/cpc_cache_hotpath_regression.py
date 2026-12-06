#!/usr/bin/env python3
"""Dense-H and optional cross-build proofs for cached Hamiltonian hot paths.

Exercise repeated site occupations, zero/one occupation slots, empty
Hamiltonians, sparse interactions, and full/partial/absent row caches.
The native driver independently constructs a dense Hamiltonian for every
case and emits two complete nonreal H*x vectors plus ordered CSR arrays.
An optional reference executable must match the candidate bit for bit
within the same layout. Fast-math runs may opt into the existing 1e-12
relative H*x tolerance across different full-cache layouts; old/new
comparisons within one layout and all CSR bytes must still match exactly.
"""
import argparse
import itertools
import json
import os
from pathlib import Path
import re
import subprocess

from cpc_coeff_cache_bound_regression import model_inputs, parse_values, sha
from cpc_csr_main_regression import COLUMNS, deck


CASES = ("mixed_tensor", "vacuum", "one_flip", "one_slot", "sparse", "zero")
LAYOUTS = {
    "padded": ("0", "0", "0"),
    "retained": ("1", "0", "0"),
    "released": ("1", "1", "0"),
    "two_pass": ("1", "1", "1"),
    "spool": ("1", "1", "1"),
    "partial": ("0", "0", "0"),
    "uncached": ("0", "0", "0"),
}


def parameters(work, **values):
    file = work / "input.dat"
    text = file.read_text()
    for name, value in values.items():
        text, count = re.subn(r"\b" + name + r"\s*=\s*[-+]?\d+",
                             "{}={}".format(name, value), text)
        assert count == 1, (name, count)
    file.write_text(text)


def inputs(work, case, layout):
    deck(work, 4, 0.12)
    model_inputs(work, 4, "full_tensor")
    dimension = 36
    if case in ("vacuum", "one_flip", "one_slot"):
        model_inputs(work, 4, "u1_xxz")
        limits = {"vacuum": (0, 0, 1), "one_flip": (1, 1, 4),
                  "one_slot": (0, 1, 5)}
        lower, upper, dimension = limits[case]
        parameters(work, NODmin=lower, NODmax=upper)
    elif case == "sparse":
        # Many empty sites, only one physical bond and one longitudinal
        # field. Fixed two-flip sector keeps the independent dense H small.
        parameters(work, NOS=16, NODmin=2, NODmax=2, NO_one=1, NO_two=1)
        (work / "spins.dat").write_text("0.5\n" * 16)
        (work / "caps.dat").write_text("1\n" * 16)
        (work / "bonds.dat").write_text("1 16 -0.87 -0.87 1.09 0 0 -0.17 0 0 0\n")
        (work / "fields.dat").write_text("16 0 0 -0.13\n")
        dimension = 120
    elif case == "zero":
        parameters(work, NO_one=0, NO_two=0)
        (work / "bonds.dat").write_text("")
        (work / "fields.dat").write_text("")
    else:
        assert case == "mixed_tensor"
    if layout == "partial":
        assert dimension > 1
        parameters(work, wk_dim=max(1, dimension // 2))
    elif layout == "uncached":
        parameters(work, wk_dim=0)
    return dimension


def run(driver, work, case, layout, threads, timeout):
    dimension = inputs(work, case, layout)
    env = {key: value for key, value in os.environ.items()
           if not key.startswith("ED2_")}
    csr, release, direct = LAYOUTS[layout]
    env.update(ED2_CSR_COMPLEX_CACHE=csr, ED2_CSR_RELEASE_PADDED_CACHE=release,
               ED2_CSR_DIRECT_BUILD=direct, ED2_CACHE_COEFF_BOUND="1",
               ED2_CSR_DIRECT_BATCH_ROWS="7",
               ED2_CSR_DIRECT_METHOD="spool" if layout == "spool" else "two_pass",
               OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with (work / "input.dat").open("rb") as inp:
        proc = subprocess.run([str(driver)], cwd=work, stdin=inp, env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              timeout=timeout)
    log = proc.stdout.decode(errors="replace")
    (work / "stdout.log").write_text(log)
    assert proc.returncode == 0, (work, proc.returncode, log[-2500:])
    assert log.count("CPC_CSR_DENSE_REFERENCE_PASS") == 2, (
        work, "independent dense Hamiltonian proof missing")
    assert "CPC_CSR_H_VECTOR_DIM={}".format(dimension) in log
    assert "CPC_CSR_H_VECTOR_COUNT=2" in log
    assert ("CPC_CSR_PADDED_RELEASE_PASS" in log) == (release == "1")
    proof = work / "csr_matvec_bits.txt"
    values = parse_values(proof)
    assert len(values) == 2 * dimension
    arrays = work / "csr_arrays.bin"
    assert arrays.exists() == (csr == "1"), (work, "CSR proof mode mismatch")
    return {"hx_sha256": sha(proof),
            "csr_sha256": sha(arrays) if arrays.exists() else None,
            "inputs": [sha(work / name) for name in COLUMNS],
            "dimension": dimension, "values": values}


def difference(reference, candidate):
    assert len(reference) == len(candidate)
    scale = max(1.0, max(abs(z) for z in reference))
    return max(abs(a - b) for a, b in zip(reference, candidate)), scale


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--driver", type=Path, required=True)
    parser.add_argument("--reference-driver", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", default="1,4")
    parser.add_argument("--timeout", type=int, default=180)
    parser.add_argument("--allow-fp-reassociation", action="store_true")
    args = parser.parse_args()
    threads = [int(value) for value in args.threads.split(",")]
    assert threads and all(value > 0 for value in threads)
    driver = args.driver.resolve(strict=True)
    reference = args.reference_driver.resolve(strict=True) if args.reference_driver else None
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    records = []
    for case, team in itertools.product(CASES, threads):
        outputs = {}
        for layout in LAYOUTS:
            if case == "vacuum" and layout == "partial":
                continue
            name = "{}-t{}-{}".format(case, team, layout)
            item = run(driver, root / name, case, layout, team, args.timeout)
            if reference:
                old = run(reference, root / ("reference-" + name),
                          case, layout, team, args.timeout)
                assert old["inputs"] == item["inputs"], (name, "cross-build input difference")
                assert old["csr_sha256"] == item["csr_sha256"], (name, "cross-build CSR difference")
                assert old["hx_sha256"] == item["hx_sha256"], (name, "cross-build H*x bits differ")
            outputs[layout] = item
        full = outputs["padded"]
        assert len({item["csr_sha256"] for item in outputs.values()
                    if item["csr_sha256"] is not None}) == 1, (case, team, "ordered CSR differs")
        for layout, item in outputs.items():
            delta, scale = difference(full["values"], item["values"])
            # Uncached physical rows multiply individual diagonal terms by
            # x before summing; cached rows multiply the accumulated diagonal.
            # That established difference requires tolerance across layouts.
            if layout in ("partial", "uncached"):
                assert delta <= 1e-10 * scale, (case, team, layout, delta)
            elif args.allow_fp_reassociation:
                assert delta <= 1e-12 * scale, (case, team, layout, delta)
            else:
                assert full["hx_sha256"] == item["hx_sha256"], (case, team, layout, "H*x bits differ")
            records.append(dict(case=case, threads=team, layout=layout,
                                max_delta_from_padded=delta,
                                **{key: value for key, value in item.items() if key != "values"}))
        print("CACHE_HOTPATH_PHYSICS_PASS case={} threads={} layouts={}".format(
            case, team, len(outputs)), flush=True)
    summary = {"status": "PASS", "candidate_runs": len(records),
               "crossbuild_pairs": len(records) if reference else 0,
               "dense_vector_proofs": 2 * len(records) * (2 if reference else 1),
               "crossbuild_policy": "strict_bits",
               "cross_layout_policy": "fast_math_numeric" if args.allow_fp_reassociation else "strict_bits",
               "driver": str(driver), "driver_sha256": sha(driver),
               "reference_driver": str(reference) if reference else None,
               "reference_driver_sha256": sha(reference) if reference else None,
               "records": records}
    (root / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("CACHE_HOTPATH_REGRESSION_PASS runs={} crossbuild_pairs={}".format(
        len(records), summary["crossbuild_pairs"]), flush=True)


if __name__ == "__main__":
    main()
