# Rebuild capacity tables and figures

The reviewed capacity records feed one export command for manuscript,
supplement and documentation figures. Numeric tables are generated from the
same JSON records as the figures. The export keeps source identities,
measurement scopes and evidence limitations alongside each result.

This pipeline currently reads the two reviewed formats:

| Input | Accepted evidence | Figure scope |
| --- | --- | --- |
| `data/capacity-node384-20261207.json` | Job 31692, diagonal-spin eigensolves and separate synthetic CSR action checks | RSS versus completed dimension, with the two fixture classes in separate panels |
| `data/lex-capacity-node384-20261207.json` | Job 31700, cubic three-spin-flip basis and cached Hx checks through L32 | Dimensions, RSS/table payload, and explicitly diagnostic stage timings |

See the [single-node capacity record](single-node-capacity.md) and
[lex capacity record](lex-capacity-results.md) for the scientific scope.
Neither input establishes a general interacting eigensolve at the int32
endpoint. The lex record contains no eigensolver execution. Its short Hx
blocks and single campaign do not qualify a comparative performance claim.

## Generate the exports

From the repository root, use a new output directory:

```bash
python3 scripts/evidence/build_figures.py --out evidence-figures
```

Normalization and CSV/JSON export use the Python standard library and support
Python 3.6 or later. Rendering additionally requires Matplotlib; the used
Python and Matplotlib versions are recorded in the manifest. Generate only
the data and captions on a Python installation without Matplotlib:

```bash
python3 scripts/evidence/build_figures.py --out evidence-tables --no-figures
```

`--input PATH` selects one reviewed JSON record and can be repeated for the
two different schemas. The default inputs are the two files listed above.
Existing output directories are refused to prevent stale and new figures
from being mixed.

| Output | Content |
| --- | --- |
| `normalized.json` | Complete original evidence metadata and digest maps, plus normalized rows with explicit evidence classes |
| `lex_cases.csv` | Both basis-only and Hx child records; missing stage measurements are empty |
| `spin_capacity.csv` | Diagonal-spin basis/cache/conventional-Lanczos observations |
| `synthetic_capacity.csv` | Synthetic CSR observations with explicit `solver_status=NOT_RUN` |
| `lex_dimensions`, `lex_memory`, `lex_diagnostic_timings`, `capacity_memory` | Vector PDF and SVG figures plus PNG previews, when the relevant input is present |
| `CAPTIONS.md` | Captions with measurement qualifications, source commit and archive identities |
| `manifest.json`, `SHA256SUMS` | Input, producer and generated-artifact hashes, versions and export status |

The manifest hash and producer hashes identify the exact export procedure.
PDF/SVG timestamps are omitted, and SVG element identifiers use a fixed salt.
Different plotting-library versions may still produce different file bytes;
the manifest records those versions. A reproducible numeric table does not
require identical rendered bytes across different library versions.

## Optional retained-file verification

The committed derived JSON identifies the reviewed archives and retained raw
files. By default the export validates the record structure and numerical
consistency and labels raw-file rehashing `NOT_REQUESTED`. To rehash an
available, already extracted result directory, supply its JSON basename:

```bash
python3 scripts/evidence/build_figures.py \
  --input docs/vp/data/lex-capacity-node384-20261207.json \
  --verify-raw lex-capacity-node384-20261207.json=/path/to/lex-capacity-node384-31700.jpmjpr1911 \
  --out verified-lex-figures
```

Every retained raw-file digest and source-snapshot digest named in that input
must match. Missing or modified files fail the export. This check does not
rehash deleted bulk basis/Hx streams, recover removed executables, or turn
the source's recorded archive digest into a fresh verification of the
compressed archive. Those distinctions remain in the metadata and captions.

## Timing and memory rules

The diagnostic timing figure uses basis and cache times from the **same Hx
child process**. The separately executed basis-only process remains in the
tables and is not spliced into an end-to-end measurement. Setup and
enumeration are subphases of basis construction; they are checked against
their parent timer and never added to it a second time. The Hx statistic is
the median of the three per-block action means, not a confidence interval or
an independent campaign repeat.

The normalizer checks that these non-overlapping measured phases fit inside
the recorded driver time and exposes the remaining uninstrumented duration.
Child RSS and array payload are distinct measurements: resident lex tables
are already part of the process memory, so the two curves must not be added.
No comparison speedup or thread-scaling efficiency is synthesized.

Failed, timed-out, incomplete, malformed and unknown-schema input causes a
nonzero exit. The reader also rejects duplicate cases, conflicting coverage,
invalid digests, non-finite numbers, inconsistent integer endpoints, and an
attempt to promote these records into unsupported solver/performance claims.
A failed render writes `pipeline-failure.json` and leaves no successful final
manifest. Review and retain that failure before using a new output directory.

## Adding later results

A progress log, a runner `PASS` line, or an unfamiliar `summary.csv` is not
accepted as a reviewed record. A new campaign first needs its final status,
complete source/input provenance, numeric checks, completed-stage definition
and measurement qualifications. Add a documented reader and regression cases
when that evidence differs from the present formats; do not relabel a newer
solver campaign with the basis/Hx-only schema. The current export command
does not assume that any pending PRESTO campaign has completed.

Acceptance tests run without a compiler or plotting library:

```bash
python3 tests/test_evidence_pipeline.py
```

The tests cover evidence rejection as well as accepted sizes and exact table
provenance. For future timing studies, retain the broader requirements in the
[benchmark methodology](benchmark-methodology.md).
