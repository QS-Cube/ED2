#!/usr/bin/env python3
"""Check recovered aggregate structure; not a raw archive audit."""
import csv
import json
import math
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "docs" / "vp" / "data"
SYMS = ("translation", "reflections", "full_oh")
THREADS = (1, 2, 4, 8, 16, 24, 32, 48, 64, 96)
DIMS = {4: dict(zip(SYMS, (651, 172, 44))), 12: dict(zip(SYMS, (496809, 68061, 12010)))}

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def main():
    meta = json.loads((DATA / "basis-v5-31552-31554-provenance.json").read_text())
    require(meta["status"] == "RECOVERED_AGGREGATES_ONLY", "scope")
    with (DATA / "basis-v5-31552-31554-recovered-summary.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    expected = {(j, s, v, p)
                for j, vs, ps in (
                    ("smoke_31552.jpmjpr1911", ("v4", "v5"), (1, 4)),
                    ("compare96_31553.jpmjpr1911", ("v4", "v5"), (96,)),
                    ("scaling_31554.jpmjpr1911", ("v5",), THREADS))
                for s in SYMS for v in vs for p in ps}
    indexed = {}
    for row in rows:
        j, s, v, p = row["job"], row["symmetry"], row["basis_variant"], int(row["threads"])
        key = (j, s, v, p)
        require(key in expected and key not in indexed, "group coverage")
        indexed[key] = row
        length = 4 if j.startswith("smoke") else 12
        require(int(row["L"]) == length and int(row["N"]) == length**3
                and int(row["basis_dimension"]) == DIMS[length][s], "dimensions")
        require(int(row["n"]) == 3 and int(row["passed"]) == int(row["planned"]) == 4
                and row["eligible_for_timing"] == "True"
                and all(int(row[k]) == 0 for k in ("failed", "missing", "timeouts", "skipped")), "eligibility")
        require(int(row["iterations_min"]) == int(row["iterations_max"]) == (15 if length == 4 else 35), "steps")
        require(0 <= float(row["residual_max"]) < 1e-6
                and math.isfinite(float(row["energy_min"]))
                and float(row["energy_min"]) == float(row["energy_max"]), "reported physics")
        for field in row:
            if field.endswith("_median"):
                prefix = field[:-7]
                vals = [float(row[prefix + "_" + suffix]) for suffix in ("min", "median", "max")]
                require(all(math.isfinite(x) and x >= 0 for x in vals) and vals == sorted(vals), "range: " + field)
    require(set(indexed) == expected and len(rows) == meta["groups"] == 48, "conditions")
    require(sum(int(r["passed"]) for r in rows) == meta["reported_passed_executions"] == 192
            and sum(int(r["n"]) for r in rows) == meta["timed_samples"] == 144, "counts")
    for s in SYMS:
        a = indexed["compare96_31553.jpmjpr1911", s, "v4", 96]
        b = indexed["compare96_31553.jpmjpr1911", s, "v5", 96]
        require(a["energy_min"] == b["energy_min"], "matched energy")
        ratios = [float(a[k]) / float(b[k]) for k in ("lex_setup_s_median", "phase_basis_end_s_median", "wall_s_median")]
        times = [float(indexed["scaling_31554.jpmjpr1911", s, "v5", p]["wall_s_median"]) for p in THREADS]
        best = min(range(len(times)), key=times.__getitem__)
        print("{}: median ratios {}; best threads {}, speedup {:.4f}".format(
            s, ", ".join("{:.4f}".format(x) for x in ratios), THREADS[best], times[0]/times[best]))
    print("RECOVERED_AGGREGATES_PASS: 48 groups, 144 timed samples, 192 reported passed executions; raw archive not verified")

if __name__ == "__main__":
    main()
