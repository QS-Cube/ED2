# PRESTO: configurable lex symmetry capacity

The `lex_capacity` campaign qualifies the opt-in lex resource limits on the
ordinary production basis and cache paths. The production algorithms remain
independent of particle count and lattice geometry. Cubic three-spin-flip
inputs are **test fixtures**, chosen to cross the former ordered-word/table
limits while fitting a single PRESTO node.

The [recorded PRESTO results](../vp/lex-capacity-results.md) document job
31700: all six L16–32 bases and optional cached matrix actions completed.
That archived campaign did not run an eigensolver. The protocol below and
its optional-stage contract are separate from later scale-up harnesses.

## What a PASS means

A complete `node384` run must pass:

1. The existing typed LP64 BLAS/LAPACK contract.
2. Twenty-four small exhaustive basis executions: six mixed-spin,
   nontransitive, nonzero-character or deliberately relabelled/irregular
   symmetry problems; both colex and lex; default and explicit lex limits.
3. A full mixed-spin, nontransitive complex-character matrix comparison with
   an independent product-spin operator oracle.
4. Every requested cubic basis at `L = 16, 18, 20, 24, 28, 32`, with three spin
   flips, the trivial character, translations and the full 48-element cubic
   point group.

Every large dimension is checked against an independent integer Burnside
calculation. Each large basis additionally checks ascending unique raw ranks,
positive finite normalization factors, hashes the full native rank/norm arrays,
and retains 33 deterministic samples verified with an independent affine-group
oracle. Sample checks are not a proof of every large basis row; the exhaustive
generic small tests and unchanged exact production algorithm provide the
complementary coverage.

The mandatory campaign concerns **symmetry setup and basis construction**.
Optional cached `H*x` runs begin only after the basis ladder. They check the
known isotropic ferromagnetic descendant (`E = 3*N/4`) and record three timing
blocks plus two complex-probe fingerprints. `hx_completed_lengths` explicitly
lists their coverage; skipped large optional cases do not imply that their
Hamiltonians were constructed. No large eigensolver, eigenstate convergence,
observables or restart is exercised (`solver_status = NOT_RUN`). The native
`driver_seconds` is elapsed fixture-driver time, not end-to-end diagonalization.

## Profiles

| Profile | PBS queue | CPUs | Requested memory | Walltime | Runner budget | Required cubic bases |
| --- | --- | ---: | ---: | --- | ---: | --- |
| `smoke` | `debug` | 4 | 8 GiB | 00:45:00 | 2,400 s | L3, L4 |
| `node384` | `standard` | 96 | 320 GiB | 12:00:00 | 39,600 s | L16, L18, L20, L24, L28, L32 |

Both profiles request `place=exclhost`. The 320-GiB request leaves physical
headroom on the reported 384-GB PRESTO nodes. The runner further limits modeled
array payload to 75% of the effective allocation minus a reserve, observes
cgroup limits/headroom and `MemAvailable`, and sets a per-child address-space
limit. These are complementary checks; modeled payload is not total RSS.

The runner uses one child at a time, sets `OMP_PROC_BIND=spread` and
`OMP_PLACES=cores`, and limits BLAS to one thread. Small oracle fixtures use at
most four OpenMP workers. Runtime/compiler/library/affinity evidence is retained.

## Running from a source checkout

```bash
export ED2_FC=gfortran
export ED2_FCFLAGS='-O2 -fopenmp'
export ED2_LDFLAGS=''
export ED2_LIBS='-llapack -lblas'
export BLASDIR="${BLASDIR:-$HOME/ED2_XDiag_benchmark_20261120/ed2_latest_main_presto_20261120/blas_private/lib}"
export ED2_LEX_CAPACITY_COMPUTE_PYTHON=/bin/python3

JOBID=$(bash tests/large_capacity/lex_capacity_submit.sh node384)
bash tests/large_capacity/lex_capacity_status.sh
```

The standalone delivery provides equivalent top-level `submit.sh` / `status.sh`
wrappers, so one submission runs the complete bounded campaign:

```bash
JOBID=$(bash submit.sh node384)
bash status.sh
```

`JOBID` contains only the PBS identifier. The wrapper prints the submission
configuration and output directory on standard error. Compute-node Python is
chosen independently of login-node Python; Python 3.6 and its standard library
are sufficient. The known private BLAS directory is passed to compilation and
runtime through `-L`, rpath and `LD_LIBRARY_PATH`.

A fresh login shell can recover the latest result without `$RUN` or `$JOBID`:

```bash
bash status.sh
RUN=$(python3 -c 'import json; print(json.load(open("results/latest-lex-capacity.json"))["run"])')
tail -n 30 -F "$RUN.job.log"
```

`Ctrl-C` stops `tail`, not the queued or running PBS job. `qstat` may stop listing
finished jobs on PRESTO, so final status comes from the saved JSON evidence.

## Bounds and phase gating

For each fixture, the harness explicitly sets:

- `ED2_REPRESENTATIVE=lex` and `ED2_BASIS_BUILD=two_pass`;
- `ED2_LEX_MAX_WORDS` to at least `48*L^3`;
- `ED2_LEX_MAX_STABILIZER=4096`;
- a conservative table allowance at least `16*N*(N+1) + 64 MiB`;
- `ED2_MEMORY_LIMIT_BYTES` to the effective array-payload budget.

These are per-case settings in archived `case.json`, not changed application
defaults. The harness does not silently fall back to colex or alter the requested
symmetry sector. The largest requested L32 basis has dimension 3,800,113; this
campaign extends the symmetry/site range, not the already separate int32
endpoint test.

Native setup/table/basis timings are recorded separately. Before advancing,
the runner checks the current memory headroom and extrapolates from previous
measured basis cost. A conservative per-case deadline and the global deadline
bound unexpected growth. If a mandatory basis cannot run, remaining larger
bases are explicitly skipped and the run is `PARTIAL`. It does not keep trying
larger cases after the same resource limit has been reached.

Optional cache/Hx timing estimates include the still-present scan of every
model bond per retained row. This cost can grow much faster than the final CSR
memory. The runner uses measured cache cost, remaining time and memory to decide
whether the next optional fixture is reasonable. Timings are exploratory,
serial observations, not statistical speedup claims. The `hx_all_blocks_ge_0p2s`
field records whether every block is long enough for the intended timing floor.

## Evidence

Each job writes:

- `job-status.json`, `wrapper-status.json` and `audit.json`;
- `runtime.json`, `build.json` and exact source/harness snapshots with SHA-256;
- independent generic-gate evidence and a Burnside preflight;
- per-case inputs, requested settings, phase output, measured peak RSS,
  deterministic sample oracles and complete-array hashes;
- `summary.csv` and a final `results/lex-capacity-<profile>-<jobid>.tar.gz`.

The full rank/norm and Hx binary streams are temporary. Their lengths and hashes
are checked before deletion to keep the evidence archive small. Failure logs
and completed results remain available. No binary hash should be interpreted as
an independent numerical oracle by itself.

Exit codes are `0` for the defined mandatory contract passing, `2` for partial or
interrupted coverage, and `1` for a correctness/build/wrapper failure. Optional
Hx coverage and `solver_status` must always accompany a reported PASS.

## Local checks

```bash
python3 tests/large_capacity/lex_capacity_test.py
python3 tests/large_capacity/lex_capacity.py \
  --profile smoke --out /absolute/new/output/path \
  --memory-gib 2 --cpu-limit 2 --budget-seconds 600
```

The test runner does not submit PBS jobs. Its controller tests cover exact small
orbit counts, exhaustive rank inversion, sampled-oracle agreement with explicit
full group enumeration, resource headroom, child timeout, profile limits and
fresh-shell status recovery.
