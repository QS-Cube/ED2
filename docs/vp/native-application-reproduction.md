# Native reproduction of the scientific application inputs

The small examples in the [mixed-spin plateau](mixed_spin_plateau.md) and
[transverse response](symmetry_breaking_response.md) pages have an executable
comparison suite. It runs the ordinary `QS3ED2` program with the published
input decks and compares its output with an independent product-space
Hamiltonian. The suite makes the numerical examples repeatable after changes
to the code, compiler or documentation.

The suite covers finite rings and occupation windows. It does not recover
the original data behind the archived figures, establish a thermodynamic
extrapolation, or measure performance. Those questions retain the evidence
requirements stated on the application pages.

## Run the native comparison

Build ED2 normally, install NumPy in the Python environment used for the
comparison, and run from the source root:

```bash
python3 -B tests/scientific_applications/capture_build.py \
  --source-root "$PWD" --exe "$PWD/source/QS3ED2" \
  --out "$PWD/application-build.json"
python3 -B tests/scientific_applications/run_native.py \
  --exe "$PWD/source/QS3ED2" \
  --source-root "$PWD" \
  --build-info "$PWD/application-build.json" \
  --out "$PWD/application-reproduction"
```

The build receipt and output directory must be new. The receipt reads the
configured compiler and flags from `source/Makefile`, records the compiler
version and resolved library paths, and binds them to the source and
executable hashes. For an out-of-tree build, pass its directory with
`capture_build.py --build-root`. Each case has its own working directory,
so native files opened for append cannot mix results from different runs.
The runner uses one OpenMP worker and one BLAS worker, clears inherited
`ED2_*` options in each native subprocess, and sets the requested
representative convention explicitly. Python 3.6 or later and NumPy are
required; the reference calculation's largest matrix has dimension 188.

The exact NAMELIST and text-list blocks in the two application pages are
checked against fixtures before execution. A changed published recipe
therefore requires a matching reviewed fixture update. The input digests,
source digests and executable digest are retained with the results.

## Checks performed

| Family | Native execution and independent comparison |
|---|---|
| Mixed-spin plateau | Nine combinations of unit-cell count $L=2,3,4$ and spin $S=1/2,1,3/2$, with all fixed occupation sectors needed to check the first competing field crossing |
| Published four-site plateau input | The complete printed deck; identity-only and translation/inversion ground energies; both colex and optional lex representatives |
| Noncommuting symmetry input | Six-site alternating-spin ring with translation and inversion; complete spectrum compared with an independently enumerated orbit basis |
| Staggered response | All five printed occupation windows at source $0.1J$, plus zero and both signs of two smaller source strengths |
| Susceptibility | Magnetization and energy central differences, source-sign symmetry and a two-step extrapolation compared with the exact finite-space susceptibility |
| Uniform response | Full-space energies and magnetizations compared with the exact rotation of the applied field |

All cases use dense `ALG=3`, so the complete selected spectrum can be
compared rather than relying on a stopping rule for a single Ritz value.
The reference operator uses explicit local ladder matrix elements. It does
not import ED2's basis construction, cached Hamiltonian action or test
oracles. Trivial symmetry sectors are formed independently by orbit
traversal. All local magnetization components in the response cases are
checked against the same independent finite-space ground state.

The default absolute acceptance tolerances are $2\times10^{-11}J$ for
eigenvalues and $2\times10^{-11}$ for local spin expectation values. The
extrapolated susceptibility tolerances are $5\times10^{-7}$ from
magnetization and $5\times10^{-6}$ from energy. Energy differences amplify
roundoff by the inverse source squared, which is why the two estimates
have separate thresholds. These thresholds qualify these small fixtures;
they are not general error guarantees for large ED2 runs.

The exact published decks have `wr_wf=0`. Consequently the suite does not
report a residual reconstructed from a native saved wavefunction. The
retained-space residual and truncation leakage in its reference records
belong to the independent dense calculation. This distinction is preserved
in the machine-readable results.

## Evidence and compiler configurations

A successful native campaign reports `status: PASS` in `audit.json` and
has a passing comparison for every planned case. A reference-only run
reports `REFERENCE_ONLY`; it is never a native pass. Failed, timed-out and
unexecuted cases remain explicit. The main output files are:

| File | Purpose |
|---|---|
| `audit.json` | Campaign status, planned/completed/passed counts and tolerances |
| `provenance.json` | Source and executable hashes, Python/NumPy and build information |
| `document-fixtures.json` | Published-document and exact input hashes |
| `trials.csv` | Per-case status, dimensions and comparison errors |
| `derived.json` | Field crossings, susceptibility estimates and rotation checks |
| `cases/*/` | Input files, native standard output, numerical output and detailed comparison |

The GNU 13/14 and Intel ifx/LP64 oneMKL workflows execute this suite and
retain these files in their normal audit artifacts. Retrieve the artifact
for the exact revision and compiler under consideration. A workflow's
existence is not evidence of a successful run, and a result from one
compiler should not be attributed to another. The corresponding workflow
files are `.github/workflows/main-generic-csr.yml` and
`.github/workflows/intel-oneapi-ifx-mkl.yml`.

To check the independent reference and the published input fixtures without
executing ED2:

```bash
python3 -B tests/scientific_applications/run_native.py \
  --source-root "$PWD" --reference-only \
  --out "$PWD/application-reference"
```

For larger scientific campaigns, use the same separation of input
provenance, numerical acceptance and interpretation described in the
[reproducibility methodology](benchmark-methodology.md). Final PRESTO
solver results and the [full 1000-site release example](../reference/release-qualification.md)
remain separate evidence sets.
