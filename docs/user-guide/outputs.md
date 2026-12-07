# ED2 output files

ED2 writes energies and observables as text, and optional wavefunctions as
**Fortran unformatted binary**. Output names and column order matter when
processing the results. The writers are defined in
[`input_param.f90`](https://github.com/ueda1984/ED2/blob/e50f13767778321644d02a63782eb6d5d1ab4ed5/source/input_param.f90)
and [`get_expectation_values.f90`](https://github.com/ueda1984/ED2/blob/e50f13767778321644d02a63782eb6d5d1ab4ed5/source/get_expectation_values.f90)
at the capacity-enabled fork revision documented here. Check the exact source
revision when using an older release or the upstream distribution.

## Files and repeated runs

| Input setting | File | Behavior |
| --- | --- | --- |
| A completed diagonalization | `OUTDIR` + `eigenvalues.dat` | Appends eigenstate index and energy. |
| `cal_lm=1` | `OUTDIR` + `local_mag.dat` | Appends local magnetizations for one vector. |
| `cal_cf=1` | `OUTDIR` + `two_body_cf_xyz.dat` | Appends Cartesian correlations for the requested pairs. |
| `cal_cf=1` | `OUTDIR` + `two_body_cf_z+-.dat` | Appends nine complex correlations as real/imaginary pairs. |
| `wr_wf=1` | `FILE_wf` + `wfN.bin`, and `energy.dat` | Writes saved eigenvectors and their energy table. |
| Shell redirection | e.g. `output.dat` | Captures standard output only; the user chooses the name. |

`OUTDIR` and `FILE_wf` are prefixes: include a trailing `/` for a directory,
and create that directory before running. No timestamp or run delimiter is
inserted in the appended tables. Repeating a calculation in the same output
directory can therefore concatenate several runs into one file. Use a new
output directory or deliberately archive/remove previous result files.
The supplied example scripts manage their own output directories; inspect the
script before rerunning it if you need to preserve a prior result.

A restart with `re_wf=1` reads saved energies and vectors. It does not append a
new `eigenvalues.dat` table in the iterative paths. `eigvec` is not an input
flag; wavefunction output is controlled by `wr_wf`.

## Text-number format

The current writers for `eigenvalues.dat`, `energy.dat`, `local_mag.dat`
and both two-body correlation tables use `ES24.15E3` for real-valued fields.
The exponent marker `E` and its three digits are always present for finite
values, including very small or large magnitudes. Read these files as
whitespace-delimited columns rather than by fixed character offsets: the
observable and eigenvalue fields are one character wider than in older builds.
The 15 fractional digits, column order and binary checkpoint layout are
unchanged. The formatted `energy.dat` remains readable by the Fortran restart
reader. Older outputs and some legacy diagnostic logs may omit the `E` for a
three-digit exponent (for example, `1.043689820353216-308`); interpret such
historical tokens using Fortran notation rather than replacing them with zero.
This output-format change does not alter any eigensolver or observable formula.

## Energy eigenvalues

`eigenvalues.dat` has two columns:

| Column | Meaning |
| --- | --- |
| 1 | Computed eigenstate index, starting at 1 for each run |
| 2 | Energy in the same units as the Hamiltonian coefficients |

`ALG=1` writes one energy, `ALG=2` writes `NOE`, and `ALG=3` writes the full
spectrum of the **selected projected space**. Energies within each successful
run are in ascending order. The first value is the lowest reported
eigenvalue or Ritz estimate in that space. For iterative solvers, establish
convergence and inspect the residual before interpreting it as the sector
ground-state energy; a small residual alone establishes proximity to an
eigenvalue, not that it is the lowest one. A sector ground state is the
full-system ground state only if the chosen space contains it. Compare other
symmetry sectors when a global ground state is required.

## Local magnetization

`local_mag.dat` has four columns:

| Column | Meaning |
| --- | --- |
| 1 | Site `i` |
| 2 | `⟨S_i^x⟩` |
| 3 | `⟨S_i^y⟩` |
| 4 | `⟨S_i^z⟩` |

The main program evaluates one vector, normally the lowest state. It averages
symmetry-equivalent sites using the supplied permutation operations. This
requires valid symmetries of the model. The magnitude of a small nonzero value
must be judged against solver accuracy and model scales; `1e-8` is not a
universal definition of zero. Degenerate states can have different local
moments even when their energies agree.

## Cartesian two-site correlations

`two_body_cf_xyz.dat` has **11 real columns**. The order is column-major in
the spin-component tensor, with the component on the first site varying fastest:

| Column | Meaning |
| --- | --- |
| 1 | Site `i` |
| 2 | Site `j` |
| 3 | `⟨S_i^x S_j^x⟩` |
| 4 | `⟨S_i^y S_j^x⟩` |
| 5 | `⟨S_i^z S_j^x⟩` |
| 6 | `⟨S_i^x S_j^y⟩` |
| 7 | `⟨S_i^y S_j^y⟩` |
| 8 | `⟨S_i^z S_j^y⟩` |
| 9 | `⟨S_i^x S_j^z⟩` |
| 10 | `⟨S_i^y S_j^z⟩` |
| 11 | `⟨S_i^z S_j^z⟩` |

This ordering is especially important for DM models, where off-diagonal
correlations need not be symmetric. Rows follow the requested pairs in
`FILE_two_cf`. If a pair is internally sorted, the writer restores the original
site order and transposes the tensor accordingly. Use distinct sites; the
implementation is a two-site formula, not a general same-site operator-product
calculator.

## Correlations in the ladder-operator basis

The filename is `two_body_cf_z+-.dat`, but the exact serialized order below
must be used. For `S^±=S^x±iS^y`, each complex value is written as two adjacent
real columns, **real part then imaginary part**. There are 20 numeric columns:

| Columns | Meaning |
| --- | --- |
| 1, 2 | Sites `i, j` |
| 3, 4 | `Re, Im ⟨S_i^z S_j^z⟩` |
| 5, 6 | `Re, Im ⟨S_i^- S_j^z⟩` |
| 7, 8 | `Re, Im ⟨S_i^+ S_j^z⟩` |
| 9, 10 | `Re, Im ⟨S_i^z S_j^-⟩` |
| 11, 12 | `Re, Im ⟨S_i^- S_j^-⟩` |
| 13, 14 | `Re, Im ⟨S_i^+ S_j^-⟩` |
| 15, 16 | `Re, Im ⟨S_i^z S_j^+⟩` |
| 17, 18 | `Re, Im ⟨S_i^- S_j^+⟩` |
| 19, 20 | `Re, Im ⟨S_i^+ S_j^+⟩` |

The Cartesian file keeps the real parts after the basis conversion. For
distinct sites the Cartesian products are Hermitian, so imaginary parts should
vanish in an accurately normalized state. The correlation routine averages
pair orbits generated by the supplied operations; this is not an automatic
check that those symmetries are valid.

## Saved wavefunctions and restart

With `wr_wf=1`, files are named `wf1.bin`, `wf2.bin`, and so on, under
`FILE_wf`. A separate `basis.bin` contains basis metadata, and
`energy.dat` is a separate text table with state indices and energies.
Keep all files from the same calculation together. Each newly written
vector embeds its own basis metadata (convention, dimensions, sector,
spins/caps, generators, representative labels and normalization factors).
Neither the vector nor the sidecar describes the complete Hamiltonian.

In development builds containing the single-node capacity update, the
writer is selected by `ED2_CHECKPOINT_FORMAT`:

| Writer setting | Format |
| --- | --- |
| `auto` (default) | V2 for reduced dimension up to 65,536; V3 above 65,536 |
| `v2` | Six metadata records followed by one complex vector record |
| `v3` | Bounded representative and coefficient chunks with a completion record in each vector file |

V2 and V3 store 64-bit representative labels; the reduced dimension and
site indices retain their 32-bit representation. V3 checks chunk order,
record framing, completeness and finite values; it avoids allocating a
full duplicate rank/normalization array on the verification path.
It is an I/O-memory improvement, not compression. One new vector file
contains approximately `32*D` payload bytes (basis and coefficients),
and the sidecar adds approximately `16*D` bytes, excluding the other
metadata and native record framing.

The reader detects the format in each vector file independently of the
writer option. It also accepts matching tagged V1 files with 32-bit
labels and historical untagged vectors in the colex convention. The
latter have weaker provenance; do not infer model or basis identity
from the length alone. Lex restarts require matching metadata embedded
in each vector file. Older executables cannot read newer formats they
do not implement. Do not force V2 merely to avoid a compatibility
diagnostic: for large files it can require substantial extra memory.
Check the executable revision and retain the original checkpoint.
See [format layout and compatibility](../development/integer-kinds.md#checkpoint-compatibility)
and [single-node capacity](../development/near-int32-capacity.md).
These options are in the development capacity update; check the release
or upstream revision before relying on them.

The vector components use ED2's ordered **symmetry-adapted representative
basis** when spatial symmetries are enabled. They are not directly amplitudes
for every product state of the unreduced Hilbert space. To interpret or restart
a vector, retain the exact model files, sector, occupation limits, local spins,
source revision, and compatible compiler/runtime binary format. The binary
format is not a portable interchange or archival format.

`ALG=1` saves/reads vector 1. `ALG=2` saves/reads `i_vec_min..i_vec_max` and
uses `NOE` for the energy table. With a TRLan restart, `i_vec_min=1` is
required whenever local magnetizations or correlations are requested; an
excited-state-only restart is rejected to avoid mislabeling its observables.
`ALG=3` writes all vectors if requested, but does not implement the
`re_wf=1` restart path. Existing saved files can be overwritten.

## Standard output and convergence

For example:

```bash
../../source/QS3ED2 < input.dat > output.dat 2> error.log
```

The log includes echoed input, the product-space and projected dimensions,
cache diagnostics for iterative solvers, and solver iteration information.
Read both the log and standard error: some legacy Fortran `stop` paths do not
provide a reliable nonzero process status.

The conventional Lanczos log prints `⟨ψ|H|ψ⟩` and
`|1-⟨H⟩²/⟨H²⟩|`. The latter is a dimensionless variance-related diagnostic,
not a residual norm; it is ill-conditioned near zero energy and is omitted
when the denominator vanishes. The explicit line
`Residual norm ||H psi - E psi||` reports the Euclidean residual norm.
TRLan likewise prints `Residual norm for state N` for each reported eigenpair,
in addition to relative energy changes and `⟨ψ|H|ψ⟩`.

The residuals are diagnostics, not the stopping criterion: both iterative
solvers still use changes in Ritz energies. Exhausting the iteration/restart
limit before this test succeeds now causes a nonzero error exit, rather than
writing final result files. The one-step Lanczos limit also rejects an
unconverged vector. `TRLan Krylov breakdown` is a nonzero
error exit; use dense `ALG=3` for small degenerate spaces that this
single-vector restart algorithm cannot handle.

For a normalized saved vector, an independent check can evaluate

$$
r = \|H\psi-E\psi\|_2,
\qquad
\epsilon_{\mathrm{norm}} = |\langle\psi|\psi\rangle-1|.
$$

Use residuals with a stated energy scale and tolerance, compare small systems
with dense diagonalization, and allow for arbitrary phases or rotations
inside a degenerate eigenspace. Preserve the source commit, compiler flags,
BLAS/LAPACK versions, thread counts, full input deck, and result files alongside
the scientific analysis.

## Reading a calculation log

Read the log in execution order, and identify the last completed phase.
The following markers are used by current development builds; some are
specific to an enabled option. An absent optional marker is not by
itself an error, but verify that a requested option was actually used.

| Log marker | Meaning |
| --- | --- |
| `THS =` | Raw retained product-space dimension, before spatial projection (64-bit count) |
| `THS(k) =` | Reduced basis dimension used by the eigensolver |
| `ED2_BASIS_CONVENTION` | Coordinate convention, colex-v1 or lex-v1 |
| `ED2_LEX_CERTIFICATE` | Lex group/character certificate or explicit failure; not a physical symmetry test |
| `ED2_LEX_SETUP_SECONDS` | Group preparation time in lex mode |
| `ED2_LEX_CANDIDATES` | Anchored candidate count; not the final reduced dimension |
| `ED2_BASIS_BUILD` | Selected retained or two-pass basis construction in the capacity-enabled build |
| `Current MNTE`, `Optimal MNTE` | Selected row-capacity setting and sizing hint from generated cached rows; the latter is conservative and not a proof for other inputs |
| `Hamiltonian action: csr-complex cache entries=` | Ordered record count and CSR-array payload; duplicates and stored zeros count |
| `ED2_CSR_DIRECT_ROWS_GENERATED` | Number of physical row generations during direct cache construction, not H*x calls |
| `ED2_CSR_DIRECT_SPOOL_BYTES` | Temporary stream payload in direct mode |
| `peak_cache_payload_upper_bytes=` | Main simultaneous cache-array payload bound, not process peak RSS |
| `itr, ene, conv:` / `tritr, ene(NOK), max_conv, flag:` | Iterative solver energy-change progress |
| `Residual norm` | Explicit final eigensolver residual, if a fresh iterative solve reaches this diagnostic |
| `ED2_WAVEFUNCTION_BASIS verified` | Tagged basis metadata matched the current basis; not a proof of Hamiltonian identity or eigenpair accuracy |

A fixed occupation count with physically conserved magnetization
specifies an invariant sector. Otherwise, the raw space itself may
already be truncated. A small reduced dimension is not proof that
the requested spatial symmetries are valid. A completed solver in
one sector does not determine the global ground state across sectors.

The printed `total lanczos step` is a solver-specific counter, not
a measured count of all Hamiltonian applications. Cache construction,
solver iterations, final diagnostics and observable evaluation are
different work. When benchmarking, retain the actual action count
if instrumented, the complete phase timings, source revision,
thread placement and memory measurement definition. Do not treat
a cache payload marker as scheduler memory usage.

## Troubleshooting by symptom

| Symptom or diagnostic | First checks and corrective action |
| --- | --- |
| Input file cannot be opened | Run from the intended directory. Check paths, case, list counts, the 100-character input string limit and existing output directories with trailing slashes. |
| `Occupation bounds define an empty raw space` | Check the total occupation interval against local caps; verify each cap and spin. |
| `THS = 0: the requested symmetry sector is empty` | The projected sector has no retained states. Check character labels and valid state stabilizers. Do not force a nonempty sector by weakening the physics. |
| `Requested lex representative convention could not be certified` | Read the preceding certificate reason. Check permutations, declared periods, local caps, characters and group resource limits. Explicit lex selection does not silently fall back. |
| `Basis counting table exceeds the int64 range` | The counting recurrence exceeds the supported raw-count range. A smaller projected dimension alone does not fix this. Use a physically justified space or a different implementation. |
| `outside the nonnegative 32-bit index range of this LP64 build` | Read the preceding context to identify which index or count is too large. A 64-bit raw rank or CSR offset does not remove reduced-index or LP64 limits. Do not compile with a blanket default-integer-8 option. |
| `MNTE is too small!!` | Increase the explicit row capacity or select automatic capacity. With automatic capacity, investigate an unexpected guard failure rather than suppress it. |
| `requires fully cached matrix` | For a CSR path, set `wk_dim=-1` (or ensure it covers every reduced row) and verify memory. For partial caching disable full-cache-only CSR options. |
| `ED2_CSR_DIRECT_BUILD requires ...` | Check both complex CSR and padded-release prerequisites; direct mode also requires a full cache. |
| `modeled array payload ... exceeds ED2_MEMORY_LIMIT_BYTES=` | The development memory guard refused a modeled allocation. Review the phase budget and available RAM; do not simply remove the guard. |
| `allocation failed`, OOM kill or job termination | Check the scheduler and process logs, actual RAM/cgroup limit, phase, solver vectors, cache construction and scratch filesystem. A job killed by the OS may not print a Fortran error. |
| `Lanczos iteration limit reached before convergence` | Review the energy-change history, target accuracy and available iteration budget. Increase iterations only if justified. |
| `Lanczos numerical near-breakdown cannot certify an invariant subspace` | Check avoidable constant energy offsets and model scales. Use an independent solver or dense reference when feasible. Do not accept the failed result. |
| `TRLan Krylov breakdown` | The continuation direction is numerically unresolved. Check subspace size and degeneracy; use dense diagonalization if feasible. More restart cycles do not supply missing independent starting directions. |
| `TRLan restart limit reached before convergence` | Check retained-state energy changes, residuals from successful comparison runs, effective NOM/NOK, and available memory before increasing the limits. |
| `Wavefunction representative convention does not match` or another basis mismatch | Recreate the original basis/sector and representative convention from the saved input; otherwise compute a fresh vector or use a verified coordinate transformation. Do not edit the metadata to bypass the check. |
| V3 framing, chunk order or completion-marker error | Preserve the original files. Check transfer integrity, native byte/record format, writer/reader revisions and job completion; regenerate a damaged checkpoint. |
| Correct exit status but unexpected physics | Check the model, signs, occupation truncation, spatial symmetries, residual and independent small-system reference before treating it as a valid result. |

The capacity-enabled development source provides
`ED2_MEMORY_LIMIT_BYTES` for modeled array payloads and
`ED2_BASIS_BUILD=two_pass` for lower basis-construction memory.
Neither guarantees a complete allocation or bounds every runtime
allocation. See [capacity planning and qualification](../development/near-int32-capacity.md)
and the [performance and memory guide](performance-and-memory.md).
For older executable revisions, consult their supported controls.

## A minimal run acceptance checklist

- Check exit status, both stdout and stderr, the expected completed
  phases and all requested output files. Do not rely on a separator
  line as a success marker.
- Check the raw and reduced dimensions against the intended space,
  actual solver and cache options, and absence of unexpected warnings
  or rejection diagnostics.
- Require finite energies, the expected row/state counts, and
  residuals and normalization consistent with the scientific target.
  For a fresh iterative run inspect every reported residual; a
  checkpoint-only read does not repeat those solver checks.
- Check observables against the model's exact identities when
  applicable and compare a suitable independent reference. Treat
  degenerate states and truncation errors separately.
- Archive the input files, environment, source and executable identity,
  logs and results together. Use a clean output directory so stale
  data from a failed run cannot be mistaken for new output.

For large capacity qualification, the development test suite reports
PASS, PARTIAL, INCOMPLETE and FAIL separately. In particular, a
small shifted-offset test or a physically allocated synthetic CSR
kernel does not establish that a spin-model eigensolve of that
dimension completed. Consult the actual run's evidence and
[release qualification](../reference/release-qualification.md).
