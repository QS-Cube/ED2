#!/usr/bin/env python3
"""Recheck reviewed PRESTO V4/V5 retained tables, not native archive replay."""
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[2] / "docs" / "vp" / "data"
SYMS = ("translation", "reflections", "full_oh")
THREADS = (1, 2, 4, 8, 16, 24, 32, 48, 64, 96)
DIMS = {4: dict(zip(SYMS, (651, 172, 44))), 12: dict(zip(SYMS, (496809, 68061, 12010)))}
METRICS = ("wall_s", "phase_input_end_s", "phase_basis_end_s",
           "phase_cache_end_s", "phase_solve_end_s", "phase_finish_s",
           "internal_total_s", "peak_rss_mib", "lex_setup_s", "lex_enumeration_s")

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def load(name):
    with (DATA / name).open(newline="") as f:
        return list(csv.DictReader(f))

def number(r, k):
    x = float(r[k])
    require(math.isfinite(x), "nonfinite " + k)
    return x

def main():
    meta = json.loads((DATA / "basis-v5-31552-31554-provenance.json").read_text())
    require(meta["status"] == "PASS" and meta["schema"] == "ed2-presto-basis-v5-archive-reviewed-v2", "evidence scope")
    names = {"basis-v5-31552-runs.csv", "basis-v5-31553-runs.csv", "basis-v5-31554-runs.csv",
             "basis-v5-31553-paired.csv", "basis-v5-31552-31554-summary.csv"}
    require(set(meta["file_sha256"]) == names, "file inventory")
    for name, digest in meta["file_sha256"].items():
        require(hashlib.sha256((DATA / name).read_bytes()).hexdigest() == digest, "file digest " + name)
    jobs = {"31552": ("smoke", 4, ("v4", "v5"), (1, 4), 72, 36),
            "31553": ("compare96", 12, ("v4", "v5"), (96,), 48, 18),
            "31554": ("scaling", 12, ("v5",), THREADS, 144, 90)}
    grouped = defaultdict(list)
    all_rows = []
    expected = set()
    for job, (mode, length, variants, threads, total, timed) in jobs.items():
        rows = load("basis-v5-" + job + "-runs.csv")
        require(len(rows) == total and len({r["id"] for r in rows}) == total, "record coverage")
        require(Counter(r["phase"] for r in rows) == {"gate": 24, "production": total - 24}, "phase counts")
        require(sum(r["phase"] == "production" and r["warmup"] == "False" for r in rows) == timed, "timed coverage")
        jobname = mode + "_" + job + ".jpmjpr1911"
        expected.update((jobname, s, v, p) for s in SYMS for v in variants for p in threads)
        for r in rows:
            require(r["status"] == "PASS" and int(r["returncode"]) == 0
                    and r["actual_team"] == r["threads"] and r["hostname"] == "node03"
                    and r["pbs_jobid"] == job + ".jpmjpr1911", "runtime identity")
            require(r["exe_sha256"] == meta["source"][r["basis_variant"]]["recorded_executable_sha256"], "binary receipt")
            N, n, L = int(r["N"]), int(r["n"]), int(r["L"])
            require(N == L**3 and int(r["raw_dim"]) == math.comb(N, n)
                    and int(r["lex_candidates"]) == math.comb(N-1, n-1), "dimension")
            require(int(r["dim"]) == int(r["expected_dim"]) == int(r["start_dimension"]), "projected dimension")
            require(0 <= number(r, "residual") <= 1e-5 and abs(number(r, "E")-number(r, "rayleigh")) <= 1e-8, "recorded physics")
            require(all(number(r, k) > 0 for k in METRICS), "positive timing/RSS")
            require(math.isclose(sum(number(r, k) for k in METRICS[1:6]), number(r, "internal_total_s"), rel_tol=1e-12, abs_tol=1e-12), "phase interval accounting")
            require(number(r, "peak_rss_mib") == int(r["peak_rss_kib"])/1024, "RSS units")
            if r["phase"] == "production":
                require(L == length and n == 3 and int(r["momentum_index"]) == L//2
                        and r["momentum_label"] == "R (pi,pi,pi)" and r["start_protocol"] == "fixed_marshall_raw_v1"
                        and r["basis_variant"] in variants and int(r["threads"]) in threads
                        and int(r["dim"]) == DIMS[L][r["symmetry"]]
                        and int(r["iterations"]) == (15 if L == 4 else 35)
                        and r["warmup"] == ("True" if int(r["rep"]) == 0 else "False"), "production fixture")
                grouped[jobname, r["symmetry"], r["basis_variant"], int(r["threads"])].append(r)
        all_rows.extend(rows)
    require(set(grouped) == expected and len(grouped) == 48 and len(all_rows) == 264, "condition coverage")
    require(max(number(r, "residual") for r in all_rows) == meta["max_residual_J"]
            and max(abs(number(r, "E")-number(r, "rayleigh")) for r in all_rows) == meta["max_ritz_rayleigh_delta_J"], "receipt aggregates")
    summary = load("basis-v5-31552-31554-summary.csv")
    indexed = {(r["job"], r["symmetry"], r["basis_variant"], int(r["threads"])): r for r in summary}
    require(len(summary) == len(indexed) == 48 and set(indexed) == expected, "summary coverage")
    timed_groups = {}
    for key, rs in grouped.items():
        require(len(rs) == 4 and {int(r["rep"]) for r in rs} == {0, 1, 2, 3}, "repeat coverage")
        q = indexed[key]
        require(q["eligible_for_timing"] == "True" and int(q["passed"]) == int(q["planned"]) == 4
                and int(q["repetitions"]) == 3 and all(int(q[k]) == 0 for k in ("failed", "missing", "skipped", "timeouts")), "eligibility")
        t = sorted((r for r in rs if int(r["rep"]) > 0), key=lambda r: int(r["rep"]))
        timed_groups[key] = t
        for k in METRICS:
            a = [number(r, k) for r in t]
            for label, f in (("min", min), ("median", median), ("max", max)):
                require(number(q, k + "_" + label) == f(a), "summary mismatch " + str(key) + " " + k)
        require(number(q, "energy_min") == min(number(r, "E") for r in t)
                and number(q, "energy_max") == max(number(r, "E") for r in t)
                and number(q, "residual_max") == max(number(r, "residual") for r in t)
                and int(q["basis_dimension"]) == int(t[0]["dim"]), "physics summary")
    pair = load("basis-v5-31553-paired.csv")
    by_pair = {(r["symmetry"], int(r["rep"])): r for r in pair}
    require(len(pair) == len(by_pair) == 9 and set(by_pair) == {(s, i) for s in SYMS for i in (1, 2, 3)}, "pair coverage")
    for s in SYMS:
        a = timed_groups["compare96_31553.jpmjpr1911", s, "v4", 96]
        b = timed_groups["compare96_31553.jpmjpr1911", s, "v5", 96]
        result = []
        for i, (x, y) in enumerate(zip(a, b), 1):
            z = by_pair[s, i]
            require(x["rep"] == y["rep"] == str(i) and x["basis_chunk"] == y["basis_chunk"]
                    and number(x, "E") == number(y, "E") and number(z, "E_delta") == 0, "matched trial")
            for label, metric in (("setup_ratio", "lex_setup_s"), ("basis_ratio", "phase_basis_end_s"), ("wall_ratio", "wall_s")):
                require(number(z, label) == number(x, metric)/number(y, metric), "paired ratio")
            result.append(z)
        print(s, "paired medians", [median(number(z, k) for z in result) for k in ("setup_ratio", "basis_ratio", "wall_ratio")])
    print("ED2_BASIS_V5_TABLES_PASS: 264 trials, 48 groups, 144 timed records, 9 matched pairs; native archive not replayed")

if __name__ == "__main__":
    main()
