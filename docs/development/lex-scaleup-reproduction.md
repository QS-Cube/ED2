# Reproducing the frozen lex scaleup experiment

The explicit `tests/large_capacity/lex_scale.py` command reproduces the
experiment used for PRESTO job **31702.jpmjpr1911**. It builds the ordinary ED2
modules with a separate test driver, generates the symmetry basis and CSR
cache, checks Hamiltonian actions, and runs the production Lanczos routine for
selected sizes. It is a fixed scientific experiment with a source hash
contract. It does not change the production solver or the existing
`lex_capacity.py` / PBS capacity commands.

For the measured results and their evidence limits, see the
[scaleup results](../vp/lex-scaleup-results.md). The smaller earlier campaign
is documented in [lex capacity results](../vp/lex-capacity-results.md).

## Source and historical reference data

The scaleup Python runner and Fortran driver were copied without changing
their bytes from the retained source snapshot of job 31702:

| File | SHA-256 of the runner used on PRESTO |
|---|---|
| `lex_scale.py` | `d873636f36bf0289cb5d29800029f8491d61670a3458d8ccb4630d24333ad865` |
| `lex_scale_driver.f90` | `57ca87c656da19e1b2116882faa7670eb0af18089957357daaef0ef4d6473f54` |

The result archive has SHA-256
`aa04fead78e71721101d5b6164de47b91eb491dbe4d7817a5f5c6c2ae38853f8`.
The original distribution has SHA-256
`1af87b245089a352dfe3b08b58d4010b6b1647cad37df83d50bb56f44d9638f7`.
These identify different artifacts: the first contains completed run evidence,
and the second contains the files prepared before that run.

Three unchanged historical inputs are stored under
`tests/large_capacity/lex_scale_data/`:

- `SOURCE_MANIFEST.json` records the original distribution and the validation
  known when it was prepared. Its statements that the new PRESTO campaign and
  harness CI had not yet run are historical, not the current qualification
  status of the repository.
- `planned-capacity.json` contains exact expected counts and the original
  fixture-specific capacity estimates for L16--L52.
- `presto-31700-reference.json` retains the earlier source hashes and the L16
  and L32 basis fingerprints. The historical build paths in this file are
  provenance, not commands to execute on a new machine.

The shared build helper copies these files to the historical snapshot names
`SOURCE_MANIFEST.json` and `validation/*.json` expected by the unchanged runner.
It also retains the repository data paths in the snapshot so the new helper
and tests can be run from that snapshot. `build.json` records both the copied
file hashes and the three `source_origin_paths` mappings.

Before any native validation, the runner requires all eight compiled ED2
modules to match the source hashes in the 31700 reference. Those are the
production modules from commit
`e50f13767778321644d02a63782eb6d5d1ab4ed5`, also used unchanged in 31702. A
future production source change intentionally causes this fixed experiment
to fail its source check. Updating a reference requires a new reviewed
experiment; removing the check would change the meaning of this reproducer.

The shared helper changes only build selection, snapshot provenance, and
progress forwarding. Its default `build(...)` still selects
`lex_capacity_driver.f90`. Only `build(..., scale=True)` selects the new
driver. The existing PBS capacity entry point is not redirected to scaleup.

## Small native reproduction

Use the pinned historical checkout below (the last merge containing the
unchanged production files and frozen reproducer). Even an output-format-only
change to a compiled module invalidates the original source hash contract.
Current-source native basis and solver checks are separate; neither the
reference hashes nor the frozen runner are relaxed.

```bash
git worktree add --detach ../ed2-frozen-scaleup c1ba7585b8479be6b0698cc1f55f3f8d7d473d11
cd ../ed2-frozen-scaleup
```

Use a fresh output directory; the command refuses an existing one.

```bash
export ED2_FC=gfortran
export ED2_FCFLAGS='-O2 -fopenmp'
export ED2_LDFLAGS=''
export ED2_LIBS='-llapack -lblas'

python3 -B tests/large_capacity/lex_scale_test.py
python3 -B tests/large_capacity/lex_scale.py \
  --profile smoke --out "$PWD/results/lex-scale-smoke" \
  --memory-gib 2 --cpu-limit 2 --budget-seconds 600
```

The Python code uses the Python 3.6 standard library and Linux process/RSS
facilities. It builds its own executables and snapshots; a prebuilt `QS3ED2`
is not required. `BLASDIR`, when set, is used for both link search and the
runtime library path, as in the earlier capacity runner. BLAS/LAPACK must use
LP64 integers.

For Intel ifx with sequential oneMKL, initialize the compiler environment and
use:

```bash
export ED2_FC=ifx
export ED2_FCFLAGS='-O2 -qopenmp -fp-model precise -qmkl=sequential'
export ED2_LDFLAGS=''
export ED2_LIBS=''

python3 -B tests/large_capacity/lex_scale.py \
  --profile smoke --out "$PWD/results/lex-scale-ifx-smoke" \
  --memory-gib 2 --cpu-limit 2 --budget-seconds 600
```

The smoke profile first checks 25 general fixtures, including mixed local
spins, nontransitive symmetry, complex characters, and a projected physical
matrix. It then completes L3 and L4 basis, CSR/Hx, and solver phases. For these
small models it independently constructs the full reduced matrix and compares
the minimum eigenvalue. It also checks the returned native eigenvector with
a fresh matrix action.

The GNU13/14 and ifx CI jobs run this native smoke from the pinned historical
checkout, retain its complete evidence archive, and run the current-source
capacity and physics tests separately. Build-selection unit
tests check the legacy default, explicit scaleup driver choice, and metadata
mapping. A native zero exit code without the required phase evidence is tested
to remain a failure. These small checks qualify the harness and compiler
paths; they do not repeat the large PRESTO campaign on CI hardware.

## Large PRESTO reproduction

The following command belongs inside an allocated compute-node job. The
31702 campaign used 96 physical CPU cores, a declared 320 GiB memory budget,
and a 39,600-second internal time budget. Its modeled major-array budget was
239 GiB. Actual runtime and memory depend on the machine and libraries.

```bash
python3 -u tests/large_capacity/lex_scale.py \
  --profile node384 \
  --out "$PWD/results/lex-scale-node384-$PBS_JOBID" \
  --memory-gib 320 --cpu-limit 96 --budget-seconds 39600
```

This is an explicit runner command. The existing
`tests/large_capacity/lex_capacity_submit.sh` remains the earlier capacity
campaign and does not select this experiment. The original scaleup
distribution also retains the exact PBS wrapper used for job 31702.

| Profile | Sizes | Required solver sizes |
|---|---|---|
| `smoke` | L3, L4 | L3, L4 |
| `pilot` | L8, L16 | L8, L16 |
| `node384` | L16, L32, L36, L40, L44, L48; optional L50, L52 | L16, L48 |

All required sizes must complete basis and Hx checks. L50 and L52 execute the
solver when their time and memory estimates permit them to start. An optional
case that actually runs and fails a numerical check is a failure; being
optional does not excuse a numerical mismatch. Completed stages are recorded
separately when a later stage is interrupted.

The controller emits phase messages, native Lanczos progress, and periodic
RSS/time messages. The existing `remaining_budget` progress field refers to
the current child deadline, capped by the campaign deadline, so it can rise
between cases. The final `job-status.json`, `audit.json`, `summary.csv`, and
printed `EVIDENCE` path are the completion records. Direct CLI execution does
not create the additional `wrapper-status.json` owned by the original PBS
wrapper.

## Meaning of the checks

The large fixture is a periodic simple-cubic, spin-1/2, nearest-neighbor
isotropic Heisenberg model with J=1, three spin flips, and Gamma/full-O_h
symmetry. The production basis and matrix routines remain general. The
fixture-specific counting, memory planning, and independent physical checks
are confined to the test harness.

For each size the runner checks an exact integer Burnside count, basis rank
and normalization samples, a basis-stream hash, native CSR invariants, the
uniform SU(2)-descendant state, and 33 selected rows for each of two complex
test vectors. L16/L32 additionally require the earlier PRESTO basis hash.

For a solver case, the test driver subtracts the polarized-state energy
`3*N/4` from the first physical diagonal record in each row, calls the
unchanged production Lanczos routine, and restores that shift for the
reported physical energy. It checks:

- absolute residual at most `1e-6 J`;
- norm error at most `1e-10`;
- eigenvalue/Rayleigh difference at most `1e-8 J`.

The small-fixture dense comparison and the large-fixture residual serve
different purposes. A small residual alone does not establish that an
eigenpair is the ground state. The additional free-boson lower estimate and
variational upper estimate constrain this particular fixed-momentum model;
their floating-point margins are not interval-arithmetic certificates and
do not prove a minimum across all symmetry sectors.

The five Hx timing blocks check duration and within-process spread. Passing
that diagnostic does not establish independently repeated performance or
parallel scaling. The memory planner bounds selected payload estimates;
`wait4` reports the child's peak RSS separately. Do not add a resident table
payload to a peak RSS that already includes it.

The runner deletes transient full basis streams after recording hashes and
sample checks. It does not retain the large returned eigenvector, perform
large checkpoint round trips, or compute two-point correlations. The
archive therefore preserves the native checks and sampled comparisons, not
the bytes needed for a new full-vector residual evaluation. These limits
are part of the experiment's evidence contract.
