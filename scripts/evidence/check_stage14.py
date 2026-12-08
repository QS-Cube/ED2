#!/usr/bin/env python3
"""Validate retained Stage 14 tables; does not execute binaries or replay raw archives."""
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[2] / "docs" / "vp" / "data"
HASHES = {
    "stage14-trials": "806745674ef95f005ec1f49175957c3f6e2b0f89c34b3eed192085679671dd6d",
    "stage14-summary": "d5b21dbe13abcc388d66913f4107c1896b5222bf74505b7f3773f7d071536d60",
    "stage14-pairs": "32031c30402cb062049298bcd7f041d50914f00b90addaf809ce7cc0b1c072fd",
    "stage14-31851-trials": "f065ee83d4292847426844a74491fa6dbb5d21f5e8de02d4b602205914cbfcac",
    "stage14-31851-summary": "65190607d4a53512ad7ac69faade1a97262a72ac41da06056806e0985703beef",
    "stage14-31851-pairs": "b365503a00d679290e71318966b5e82dd7d38d788208bac3900247a178812954",
}
LANES = ("default", "lex_padded", "lex_csr_spool")
OLD = ("ed2_main", "ed2_pr16", "quspin", "xdiag_external_oh")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def load(name):
    p = DATA / (name + ".csv")
    check(hashlib.sha256(p.read_bytes()).hexdigest() == HASHES[name], "digest " + name)
    with p.open(newline="") as f:
        return list(csv.DictReader(f))


def n(row, key):
    value = float(row[key])
    check(math.isfinite(value), "nonfinite " + key)
    return value


def eq(a, b):
    check(math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-15), "aggregation mismatch")


def series(rows, key):
    return [n(r, key) for r in rows]


def main():
    old = load("stage14-trials")
    check(len(old) == 50 and sum(r["status"] == "PASS" for r in old) == 49
          and sum(r["status"] == "BASIS_ONLY" for r in old) == 1, "historical coverage")
    for r in old:
        check(n(r, "dimension") == n(r, "expected_dimension") and n(r, "process_wall_s") > 0
              and n(r, "rss_kib") > 0, "historical trial")
        if r["status"] == "PASS":
            check(0 <= n(r, "oracle_delta_J") <= 2.49e-9 and n(r, "residual") >= 0, "historical physics")
    full = [r for r in old if r["profile"] == "full1000"]
    check(len(full) == 16, "historical full cohort")
    summary = load("stage14-summary")
    check(tuple(r["lane"] for r in summary) == OLD, "historical lanes")
    for r in summary:
        lane = [x for x in full if x["lane"] == r["lane"]]
        xs = [x for x in lane if x["phase"] == "measure"]
        check(len(xs) == 3 and len(lane) == 4 and n(r, "n") == 3, "historical counts")
        check(all(x["job"] == r["job"] and x["host"] == r["host"] for x in xs), "historical host")
        for key, suffix, scale in (("process_wall_s", "wall", 1), ("rss_kib", "rss", 1024)):
            unit = "s" if suffix == "wall" else "mib"
            v = series(xs, key)
            for stat, f in (("median", median), ("min", min), ("max", max)):
                eq(n(r, suffix + "_" + stat + "_" + unit), f(v) / scale)
        eq(n(r, "max_direct_residual_J"), max(series(xs, "residual")))
        eq(n(r, "max_oracle_delta_J"), max(series(xs, "oracle_delta_J")))
        eq(n(r, "energy_min"), min(series(xs, "E0")))
        eq(n(r, "energy_max"), max(series(xs, "E0")))
    pairs = load("stage14-pairs")
    paired = {x["run"]: x for x in old if x["job"] == "27879.jpmjpr1911"}
    check(len(pairs) == 4 and len(paired) == 8, "historical pairs")
    for r in pairs:
        a, b = paired[r["main_run"]], paired[r["pr16_run"]]
        check(a["lane"] == "ed2_main" and b["lane"] == "ed2_pr16" and a["host"] == b["host"] == r["host"], "historical pair identity")
        eq(n(r, "speedup"), n(a, "process_wall_s") / n(b, "process_wall_s"))
        eq(n(r, "main_wall_s"), n(a, "process_wall_s"))
        eq(n(r, "pr16_wall_s"), n(b, "process_wall_s"))
        eq(n(r, "energy_delta_J"), abs(n(a, "E0") - n(b, "E0")))
    now = load("stage14-31851-trials")
    plan = [("warmup", 0, l) for l in LANES] + [("measure", i, l) for i, order in enumerate(itertools.permutations(LANES), 1) for l in order]
    check(len(now) == 21, "current coverage")
    for i, (r, want) in enumerate(zip(now, plan), 1):
        check((r["phase"], int(r["repetition"]), r["lane"]) == want and n(r, "index") == i, "current order")
        check(n(r, "threads") == 16 and n(r, "raw_dimension") == 166167000 and n(r, "dimension") == 4299
              and n(r, "lanczos_steps") in (65, 70) and n(r, "rss_kib") > 0 and n(r, "process_wall_s") > 0, "current fixture")
        eq(n(r, "oracle_abs_delta_J"), abs(n(r, "energy_J") - 847.3078940655171))
        check(n(r, "oracle_abs_delta_J") <= 1e-7 and abs(n(r, "energy_J") - n(r, "rayleigh_J")) <= 1e-7
              and 0 <= n(r, "residual_J") <= 1e-5, "current physics")
        check(r["representation"] == ("colex-v1" if r["lane"] == "default" else "lex-v1"), "representation")
        check(r["csr_records"] == ("235865" if r["lane"] == "lex_csr_spool" else ""), "CSR count")
    measured = [r for r in now if r["phase"] == "measure"]
    summary = load("stage14-31851-summary")
    check(tuple(r["lane"] for r in summary) == LANES, "current lanes")
    for r in summary:
        xs = [x for x in measured if x["lane"] == r["lane"]]
        check(len(xs) == 6 and n(r, "n") == 6, "current count")
        for k, col, f in (("wall_median_s", "process_wall_s", median), ("wall_min_s", "process_wall_s", min),
                          ("wall_max_s", "process_wall_s", max), ("rss_median_kib", "rss_kib", median),
                          ("max_residual_J", "residual_J", max), ("steps_min", "lanczos_steps", min),
                          ("steps_max", "lanczos_steps", max)):
            eq(n(r, k), f(series(xs, col)))
    pairs = load("stage14-31851-pairs")
    check([int(r["repetition"]) for r in pairs] == list(range(1, 7)), "current pairs")
    for r in pairs:
        t = {x["lane"]: n(x, "process_wall_s") for x in measured if x["repetition"] == r["repetition"]}
        eq(n(r, "default_over_lex_padded"), t["default"] / t["lex_padded"])
        eq(n(r, "default_over_lex_csr_spool"), t["default"] / t["lex_csr_spool"])
        eq(n(r, "lex_padded_over_lex_csr_spool"), t["lex_padded"] / t["lex_csr_spool"])
    # These fields are derived from retained tables. Archive/source identities
    # and audit receipts require the separate raw-archive re-audit.
    provenance = json.loads((DATA / "stage14-provenance.json").read_text())
    check(provenance["schema"] == "ed2-stage14-retained-tables-v1", "provenance schema")
    historical, current = provenance["historical"], provenance["current"]
    for key, value in (("trials", len(old)),
                       ("solved", sum(r["status"] == "PASS" for r in old)),
                       ("basis_only", sum(r["status"] == "BASIS_ONLY" for r in old))):
        eq(n(historical, key), value)
    eq(n(historical, "max_oracle_delta_J"),
       max(n(r, "oracle_delta_J") for r in old if r["status"] == "PASS"))
    for key, value in (("trials", len(now)), ("measured", len(measured)),
                       ("warmups", sum(r["phase"] == "warmup" for r in now))):
        eq(n(current, key), value)
    eq(n(current, "max_oracle_delta_J"), max(series(now, "oracle_abs_delta_J")))
    eq(n(current, "max_native_residual_J"), max(series(now, "residual_J")))
    eq(n(current, "energy_span_J"), max(series(now, "energy_J")) - min(series(now, "energy_J")))
    eq(n(current, "paired_default_over_lex"), median(series(pairs, "default_over_lex_padded")))
    eq(n(current, "paired_default_over_lex_csr"), median(series(pairs, "default_over_lex_csr_spool")))
    print("ED2_STAGE14_TABLES_PASS: 50 historical trials; 21 current trials; separate ratios and derived provenance")


if __name__ == "__main__":
    main()
