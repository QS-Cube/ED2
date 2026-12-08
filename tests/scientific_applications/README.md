# Native scientific-application reproduction

This suite runs the complete small input recipes in
`docs/vp/mixed_spin_plateau.md` and `docs/vp/symmetry_breaking_response.md`
through a **built `QS3ED2` executable**. It independently constructs dense
reference matrices from local ladder matrix elements. It imports neither ED2
production code nor the existing ED2 basis/row-generator test oracles.

## Run

Python 3.6 or later and a compatible NumPy installation are required. Use a
fresh output directory: native outputs append, so an existing result directory
is rejected rather than reused.

```bash
python3 tests/scientific_applications/run_native.py \
  --exe "$PWD/build/source/QS3ED2" \
  --out "$PWD/scientific-applications-results" \
  --source-root "$PWD"
```

Adjust the executable path for the build layout. `--build-info build.json`
attaches the JSON record from `capture_build.py` below. The runner verifies
that its executable and Fortran source hashes still match that receipt.
The executable hash and all production `.f90` hashes are always recorded;
the runner does not infer a compiler from an executable's filename.

For a configured in-tree build, capture that information before the run:

```bash
python3 tests/scientific_applications/capture_build.py \
  --source-root "$PWD" --exe "$PWD/source/QS3ED2" \
  --out "$PWD/application-build.json"
python3 tests/scientific_applications/run_native.py \
  --exe "$PWD/source/QS3ED2" --source-root "$PWD" \
  --build-info "$PWD/application-build.json" \
  --out "$PWD/scientific-applications-results"
```

`capture_build.py` requires unambiguous literal assignments for `FC`, `FCFLAGS`,
`LIBS`, and `LDFLAGS` in the configured `source/Makefile`; it rejects missing,
continued, or unresolved values. It executes the configured compiler's
`--version`, records build-configuration hashes and the executable hash, and
captures `ldd` output when available. It does not infer a compiler from an
unrelated executable on `PATH`. For an out-of-tree configured build, also pass
`--build-root /absolute/build`. Actual binary/build correspondence remains tied
to the recorded build commands; resolved library paths are not library hashes.

To validate only the independent references and exact documentation fixtures:

```bash
python3 tests/scientific_applications/run_native.py \
  --reference-only --out "$PWD/scientific-applications-reference"
```

This mode exits successfully when its reference checks complete, but records
`status=REFERENCE_ONLY`, `passed=0`, and `native_cases_executed=0`. It is **not**
native reproduction evidence.

## Scope: 77 native cases

| Cases | Purpose |
| --- | --- |
| 36 identity-only mixed-spin sectors | All `n=0,...,L` for `L=2,3,4` unit cells and alternating spins `(S,1/2)`, `S=1/2,1,3/2`; determine the upper crossing against every higher magnetization, not only the adjacent sector. |
| 1 additional four-site sector | Complete the analytic `S=1`, `n=0,1,2,3` energy/dimension table. |
| 4 mixed-spin symmetry cases | Execute the exact published `L=2,S=1,n=2` deck in colex and lex; also compare the noncommuting translation/inversion action at `L=3` with identity-only results in both representations. |
| 30 staggered-response cases | Five windows `[0,1]`, `[1,2]`, `[0,2]`, `[0,3]`, `[0,4]`, each at source `0.1`, `0`, `+/-0.001`, and `+/-0.0005`. |
| 1 response representation check | Execute the exact `[0,2]`, source `0.1` published deck with lex enabled, in addition to the default colex case. |
| 5 uniform-response cases | Full-space rotation identities at source `0`, `+/-0.1`, and `+/-0.001`. |

The largest dense reference dimension is 188. All runs use the documented
`ALG=3` dense solver, one OpenMP thread and one BLAS worker. User `ED2_*`
environment settings are removed before each native execution, then only the
selected `ED2_REPRESENTATIVE` value is set. This suite does not tune a production
default or assume a three-particle or cubic-lattice model.

## What is compared

Every native case must return zero and report the independently expected raw
and reduced dimensions. The **entire selected spectrum**, including consecutive
eigenvalue indices and finite values, is checked with absolute tolerance
`2e-11 J`. Response cases also compare every site's three local spin components
with tolerance `2e-11`.

The derived checks include the analytic four-site energies, all nine upper
magnetization boundaries, agreement between identity and trivial dihedral
ground energies, energy evenness and magnetization oddness in the source,
central-difference responses, and the uniform-field rotation identity.
Two preset source scales give Richardson extrapolations to the exact
zero-source staggered susceptibilities. The tolerances are `5e-7` for the
magnetization derivative and `5e-6` for the energy curvature (which divides
small energy differences by the squared source). These are validation
tolerances, not statistical error bars or a thermodynamic extrapolation.

The recipes keep `wr_wf=0`. Their native wavevectors are therefore not retained,
and **a native eigenvector residual is not measured by this suite**. The
reference's retained-space residual and omitted-window leakage are labeled
`reference_retained_residual` and `reference_leakage`; they must not be reported
as native residuals. Agreement of native energies and observables is the native
claim. The five response windows describe a four-site cycle of coordination
two, not a square-lattice coordination-four benchmark.

## Evidence and failure behavior

The output directory contains:

- `audit.json`: status, planned/completed/passed/failed/not-run counts and
  tolerances; updated after each case. `PASS` is written only after every case
  and every derived check pass. A timeout is a failed case, never an omitted
  or zero-duration measurement. An interruption remains `INCOMPLETE`.
- `provenance.json`: executable, source and runner hashes; source commit and
  working-tree state; Python, NumPy and platform metadata; supplied build info.
- `document-fixtures.json`: document and exact fixture hashes. The runner fails
  if any fixture differs from the published fenced input blocks or the expected
  file set. Both empty input files are kept explicitly where needed.
- `trials.csv`: native comparisons and elapsed times for operational diagnosis.
  These elapsed times are not performance measurements.
- `derived.json`: finite-model physical checks; emitted only after all required
  cases pass (or all independent references complete in reference-only mode).
- `cases/<case>/`: original input deck, lists, native stdout and outputs, hashes,
  and `comparison.json`. Relative input paths avoid Fortran's fixed path limits.

The runner returns nonzero on failure and refuses to derive a result from a
failed or incomplete case family. No archived large-size illustration or
historical response exponent is requalified by these small-model checks.
