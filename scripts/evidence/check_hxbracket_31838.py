#!/usr/bin/env python3
"""Check retained timing/NUMA tables, not a replay of native arrays or the raw archive."""
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[2] / "docs" / "vp" / "data"
PREFIX = "hxbracket-31838-"
SCHEDULES = (
    (1, 8, 32, 8, 1, 8, 1, 64, 1, 8, 1, 8, 96, 8, 1),
    (8, 1, 64, 1, 8, 1, 8, 96, 8, 1, 8, 1, 32, 1, 8),
    (1, 8, 96, 8, 1, 8, 1, 32, 1, 8, 1, 8, 64, 8, 1),
)
HASHES = {
    "brackets": "305ff25797c12ddf8ec0fede58a40d148c23bb8f2ce866a188dd26250f8d58e9",
    "numa-residency": "d2ac3cb1f7194e1e8828510eb2f5b6eca3ee968bc86da2eaa7e16993e72238bd",
    "timing-blocks": "d16f9979ee05aa81f1c36968158f54541a489b201e8a5fefabe8668de9f5a5ad",
    "timings": "177a35e0c7703cb86415818f7cd6a588ab5a1259a52132a874e2fbf88b0a5034",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load(name):
    path = DATA / (PREFIX + name + ".csv")
    require(hashlib.sha256(path.read_bytes()).hexdigest() == HASHES[name], "digest " + name)
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def num(row, key):
    x = float(row[key])
    require(math.isfinite(x), "nonfinite " + key)
    return x


def near(a, b):
    return math.isclose(a, b, rel_tol=1e-14, abs_tol=1e-15)


def flag(row, key):
    require(row[key] in ("True", "False"), "invalid flag " + key)
    return row[key] == "True"


def key(row):
    return int(row["repetition"]), int(row["visit"])


def main():
    cfg = json.loads((DATA / (PREFIX + "provenance.json")).read_text())
    require(cfg["source_commit"] == "138162edcf22b88eb997201a97bd1e86f2555327"
            and cfg["qualification"] == "DIAGNOSTIC_GLOBAL_ANCHORS_FAILED"
            and cfg["normalized_csv_sha256"] == HASHES, "scope")
    expected = {(i, j): t for i, schedule in enumerate(SCHEDULES, 1)
                for j, t in enumerate(schedule, 1)}
    visits, blocks = load("timings"), load("timing-blocks")
    by_visit = {key(r): r for r in visits}
    require(len(visits) == len(by_visit) == 45 and set(by_visit) == set(expected), "visit coverage")
    grouped = defaultdict(list)
    for r in blocks:
        require(key(r) in expected and int(r["threads"]) == expected[key(r)], "block identity")
        grouped[key(r)].append(r)
    require(len(blocks) == 225 and set(grouped) == set(expected), "block coverage")
    times, eligible = {}, {}
    for k, r in by_visit.items():
        require(int(r["threads"]) == expected[k] and int(r["length"]) == 10
                and int(r["flips"]) == 4 and int(r["dimension"]) == 901044
                and int(r["records"]) == 22456558 and num(r, "warm_seconds") >= 2
                and int(r["warm_reps"]) > 0 and int(r["peak_rss_kib"]) > 0, "fixture/visit")
        rs = grouped[k]
        require(len(rs) == 5 and {int(b["block"]) for b in rs} == set(range(1, 6))
                and len({int(b["reps"]) for b in rs}) == 1, "block set")
        vals = []
        for b in rs:
            reps, seconds = int(b["reps"]), num(b, "seconds")
            require(int(b["length"]) == 10 and int(b["flips"]) == 4
                    and reps > 0 and seconds > 0, "block values")
            vals.append(seconds/reps)
            require(near(vals[-1], num(b, "seconds_per_action")), "per-action time")
        times[k] = median(vals)
        spread = max(vals)/min(vals)
        eligible[k] = all(num(b, "seconds") >= 1 for b in rs) and spread <= 1.15
        require(near(times[k], num(r, "hx_s")) and near(spread, num(r, "block_spread"))
                and flag(r, "eligible") == eligible[k], "visit gate")
    require({k for k, ok in eligible.items() if not ok} == {(2, 7)}
            and sum(num(b, "seconds") >= 1 for b in blocks) == 224, "timing exclusions")
    pairs = load("brackets")
    by_pair = {(int(r["repetition"]), int(r["bracket"]), int(r["reference_threads"])): r for r in pairs}
    require(len(pairs) == len(by_pair) == 18 and set(by_pair) ==
            {(i, j, a) for i in (1, 2, 3) for j in (1, 2, 3) for a in (1, 8)}, "pair coverage")
    refs = defaultdict(list)
    valid_pairs = 0
    for (i, j, a), r in by_pair.items():
        target = 5*j-2
        pre = next(v for v in (target-2, target-1) if expected[i, v] == a)
        post = next(v for v in (target+1, target+2) if expected[i, v] == a)
        t = expected[i, target]
        require((int(r["pre_visit"]), int(r["target_visit"]), int(r["post_visit"]), int(r["threads"]))
                == (pre, target, post, t), "bracket order")
        x, y, z = times[i, pre], times[i, post], times[i, target]
        drift, base = max(x, y)/min(x, y), math.sqrt(x*y)
        anchor_ok = eligible[i, pre] and eligible[i, post] and drift <= 1.15
        target_ok = eligible[i, target]
        ok = anchor_ok and target_ok
        require(all(near(num(r, k), v) for k, v in (("pre_s", x), ("post_s", y), ("target_s", z),
                ("anchor_drift", drift), ("reference_s", base))) and flag(r, "anchor_eligible") == anchor_ok
                and flag(r, "target_eligible") == target_ok and flag(r, "eligible") == ok, "bracket gate")
        if anchor_ok:
            refs[a].append(base)
        if ok:
            valid_pairs += 1
            require(near(num(r, "speedup"), base/z) and near(num(r, "relative_efficiency"), base/z*a/t), "paired ratio")
        else:
            require(r["speedup"] == r["relative_efficiency"] == "", "excluded pair must have no ratio")
    require(valid_pairs == 12, "paired eligibility")
    for a, count, spread in ((1, 7, 1.1751706260368866), (8, 5, 1.0357645868973948)):
        values = refs[a]
        require(len(values) == count and near(max(values)/min(values), spread)
                and not (len(values) == 9 and max(values)/min(values) <= 1.15), "global anchor gate")
    rows = load("numa-residency")
    vm = {(int(r["repetition"]), int(r["visit"]), r["snapshot"]): r for r in rows}
    require(len(rows) == len(vm) == 93 and set(vm) ==
            {(i, 0, "after_build") for i in (1, 2, 3)} |
            {(i, j, side) for i, j in expected for side in ("pre", "post")}, "NUMA coverage")
    for (i, j, side), r in vm.items():
        counts = [int(r["N"+str(k)]) for k in range(4)]
        require(all(n >= 0 for n in counts) and sum(counts) == int(r["anonymous_pages"]) == 109652
                and int(r["page_kib"]) == 4 and r["mapping_start"] == vm[i, 0, "after_build"]["mapping_start"]
                and int(r["threads"]) == (expected[i, j] if j else 96)
                and near(num(r, "node0_fraction"), counts[0]/109652), "VMA residency")
    require([int(vm[1, 0, "after_build"]["N"+str(k)]) for k in range(4)] == [26623, 28160, 27136, 27733]
            and [int(vm[1, 1, "post"]["N"+str(k)]) for k in range(4)] == [109652, 0, 0, 0], "example residency")
    print("ED2_HXBRACKET_31838_TABLES_PASS: 45 visits, 225 blocks, 93 snapshots, 12/18 pairs; both global anchors FAILED")


if __name__ == "__main__":
    main()
