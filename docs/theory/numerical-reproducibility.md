# Numerical validation and reproducibility

[Theory and algorithms overview](algorithms.md) · [Symmetry-adapted basis](symmetry-adapted-basis.md) · [Hamiltonian construction and caching](hamiltonian-construction.md) · [Lanczos and thick-restart solvers](iterative-solvers.md)

## OpenMP and numerical reproducibility

Numerical agreement, physical correctness and reproducible execution
are related but distinct objectives. This section describes how to
assess a result in the retained space, compare different basis and
cache implementations, and record evidence. It does not assert that
every check below is automatically performed by ED2.

### Validate the space and operator before the eigensolve

First establish the intended Hamiltonian, spin magnitudes, bond
orientation, fields, occupation caps and symmetry character. A group
certificate or a successful execution does not establish physical
symmetry. A converged solver for an incorrectly specified Hamiltonian
or symmetry sector can return a numerically accurate but physically
irrelevant result.

For small problems, construct the spin operators and product-space
Hamiltonian independently, and project them into the same retained
space. Compare the dimension, Hermiticity, matrix elements or
Hamiltonian action, and the low-energy spectrum. With genuinely
complex interactions or characters, use complex test vectors;
a comparison restricted to real vectors or real parts is insufficient
as a general regression strategy.

Compare physical observables as well as energies. For example, if
the retained space fixes the total lowering number to $n$, the
normalized state has

$$
\sum_i\langle S_i^z\rangle=\sum_i S_i-n .
$$

For different sites $i$ and $j$, operator adjunction implies

$$
\langle S_i^- S_j^+\rangle
=\overline{\langle S_i^+ S_j^-\rangle}.
$$

The two quantities need not be individually real or equal. Such
additional identities require the corresponding state and model
symmetries. Check the actual operator ordering and output columns
against the [output guide](../user-guide/outputs.md).
Do not symmetrize numerical results simply to match an archived table.

### Normalization, residuals and truncation

For a reported eigenpair $(E,u)$, check that the energy and vector
are finite and record

$$
\epsilon_{\rm norm}=|u^\dagger u-1|,\qquad
\rho=\|Hu-Eu\|_2 .
$$

For several vectors, let $U$ collect the columns and assess
$U^\dagger U-I$ in a stated matrix norm. Use the residual together
with the target energy scale and separation from other eigenvalues.
A zero residual establishes an eigenpair, not necessarily the
lowest eigenpair. A relative Ritz-energy stopping tolerance is
not an absolute residual tolerance.

For an occupation-truncated calculation, let $P$ project onto the
retained product space, with $u=Pu$, and let $H_{\rm full}$ denote
the untruncated physical Hamiltonian. In exact arithmetic,

$$
\|(H_{\rm full}-E I)u\|_2^2 =
\|(P H_{\rm full}P-E I)u\|_2^2+
\|(I-P)H_{\rm full}u\|_2^2 .
$$

The terms are orthogonal. A small residual in the retained space
does not bound the second term, which measures coupling to excluded
configurations. When the retained space is invariant, the second
term vanishes. Otherwise, check the effect of increasing the
occupation window and local caps on the energies and observables.
Do not interpret the internal solver residual as a truncation-error
certificate. The identity assumes that the reduced calculation
faithfully represents the retained operator, apart from numerical
roundoff; any coefficient omission is a separate modeling issue.

### Comparing wavefunctions and degenerate eigenspaces

Place the vectors in a common orthonormal basis before comparison.
For different representative conventions this includes the
permutation and phase transformation; equal lengths alone do not
establish equal coordinates. Alternatively use an explicitly
constructed common product-space embedding for small problems.

For normalized vectors $u,v$ describing an isolated nondegenerate
eigenstate, the overlap magnitude and phase-aligned distance satisfy

$$
f=|u^\dagger v|,\qquad
\min_{|\omega|=1}\|u-\omega v\|_2^2=2(1-f).
$$

These remove the arbitrary global phase. A component-wise comparison
without phase alignment can fail even for the same physical state.

For a degenerate or numerically unresolved cluster of $k$ states,
individual vectors may rotate by a unitary matrix within the cluster.
Let $U,V$ contain orthonormal bases for the two candidate subspaces
with the same $k$, in common coordinates. Compare their projectors,
or equivalently their small overlap matrix $M=U^\dagger V$:

$$
\|UU^\dagger-VV^\dagger\|_F^2
=2k-2\|M\|_F^2 .
$$

The singular values of $M$ are the cosines of the principal angles.
No explicit $D\times D$ projector is needed. When the subspaces
nearly coincide, subtraction in the formula can lose precision;
the equivalent expression $2\|V-U(U^\dagger V)\|_F^2$ avoids
subtracting two nearly equal scalar norms. Verify orthonormality
before using these identities, and verify that the number of
returned states covers the full cluster being compared.

One can also check the invariant-subspace residual

$$
R=HU-U(U^\dagger HU).
$$

A small $R$ tests invariance, not whether the subspace contains
the desired eigenvalues. Compare the projected eigenvalues and,
where appropriate, their separation from the rest of the spectrum.
These are recommended independent checks, not additional built-in
ED2 stopping criteria.

If a state is degenerate, its individual observables can depend on
the chosen eigenvector. When the physical question calls for an
equal-weight mixture of a complete cluster, use
$\operatorname{Tr}(U^\dagger O U)/k$ for an observable $O$.
It is independent of rotations within that subspace. ED2's
standard ground-state observables instead use the first supplied
vector; they do not automatically form this mixture.

### Mathematical agreement versus bitwise identity

A changed implementation can represent the same Hermitian operator
without preserving every floating-point bit. The comparison policy
must be specified before inspecting results.

| Comparison | Appropriate evidence |
| --- | --- |
| Same ordered cache layout, same input and controlled build | Exact structural fingerprints and bitwise action comparison when the optimization promises unchanged arithmetic |
| Different representative conventions | A verified coordinate map and agreement of projected operators, spectra and physically equivalent states |
| Different accumulation orders or compiler arithmetic policies | Stated numerical tolerances, finite-value checks and independent reference results |
| Iterative eigensolves with random starting vectors | Energies, residuals, normalization, overlaps or subspaces, and relevant observables |

Ordered-cache regression tests preserve duplicate targets and explicit
zero records. Partial or uncached actions can accumulate diagonal
contributions differently from fully cached rows; even a mathematically
equivalent action need not match bitwise. For a same-coordinate
numerical comparison, a possible criterion is

$$
\|a-b\|_\infty\le
\mathrm{atol}+\mathrm{rtol}\,\|b\|_\infty .
$$

Choose the absolute tolerance (in the quantity's units), relative
tolerance, norm and reference before the test. Record the observed
error and scale. In particular, do not choose a large total-energy
offset as the reference scale when resolving small gaps or energy
differences. A same-source dense ED2 calculation can detect a solver
or storage discrepancy; a separately constructed physical Hamiltonian
provides a stronger check of model and projection conventions.

### OpenMP, compiler and library effects

ED2 uses shared-memory OpenMP and has no MPI decomposition. BLAS may
have its own threads; control these separately to avoid nested
oversubscription. Hamiltonian rows can be evaluated independently,
but other operations use inner products, norms and reductions.
Different schedules, actual team sizes, compiler transformations
and BLAS implementations can change rounding. The iterative solvers
also use random initial vectors. Identical input parameters are not
a promise of identical trajectories or bitwise wavefunctions.

Record the compiler and version, actual compile/link flags,
BLAS/LAPACK implementation and LP64 ABI, requested and effective
OpenMP and BLAS thread counts, CPU placement and affinity. Fast-math
reassociation (for example GNU `-Ofast`) is a different numerical
policy from a controlled `-O2` build. Passing one policy does not
establish the same result for another. See
[validated compiler backends](../reference/backend-validation.md)
for the configurations with recorded evidence.

### Validation layers and evidence scope

The development source contains several complementary checks.
Consult the source revision and test logs for their actual status
and coverage; listing a test or workflow is not evidence that a
particular executable has passed it.

| Layer | Example in the development tree | What it establishes |
| --- | --- | --- |
| Execution smoke | `make check` | Basic execution and expected output checks, not independent physical accuracy |
| Independent physics | `tests/audit_physics_regression.py` | Small-system NumPy reference energies, magnetizations and correlations, plus dedicated solver/degeneracy checks |
| Little-group spectra and returned vectors | `tests/audit_pointgroup_spectra.py` | Independent spin-half fixed-population XXZ projections, character-trace dimensions, all dense eigenpairs, checkpoint metadata, and raw-space residuals; ring inversion, square Gamma/M/X, 4x4 and 6x6 two-flip sectors, controlled empty-sector rejection, and selected conventional/thick-restarted Lanczos checks; real one-dimensional characters only |
| Basis and projected operator | `tests/lex_basis/validate_v4.py` | Independent bounded-state/word enumeration, projected matrices, representative phase map and optional NumPy eigenpair checks |
| Cache arithmetic | `tests/cpc_cache_hotpath_regression.py` | Ordered-cache and complex action checks; same-layout cross-build fingerprints when a reference executable is supplied |
| Integer and storage boundaries | `tests/integer_kinds/validate_rank64.py` and `validate_cache_bounds.py` | Rank/count checks, explicit rejection and small shifted-offset addressing tests |
| Large calculation | Full example or physical capacity run | Only the actual model, allocation, kernel and phases completed in that run |

The [8 December little-group qualification record](../reference/backend-validation.md#independent-little-group-qualification-8-december-2026)
records 444 expected outcomes across three compiler backends, with
independent raw-space residuals for every returned eigenvector in the
tested sectors. It separates intentional empty-sector rejection from
successful eigensolves and retains the exact source and CI identifiers.

A bounds-checked execution at a large logical offset may require only
a few allocated records; it is not a large-memory run. An analytic
dimension estimate is not a native basis construction. An allocated
synthetic CSR action is not a spin-Hamiltonian eigensolve. An expected
rejection can be a successful negative test, but it is not a successful
eigensolve. Keep these distinctions when reporting capacity, and
identify incomplete, failed and timed-out cases separately from
completed measurements.

Use the [independent small-system validation instructions](../getting-started/installation.md#independent-small-system-physics-checks)
and [release qualification](../reference/release-qualification.md)
for concrete commands and evidence requirements. For an example of
why archived data and same-code reproducibility are distinct, see the
ex9 comparison described in the release qualification page. Its
historical correlation discrepancy is retained explicitly rather
than treated as a general permission to modify reference data.

### Reproducible calculations and performance comparisons

A scientific record should include at least:

- Source commit, local changes, executable or source archive checksum,
  compiler/link configuration and library versions.
- Complete input deck and all supplied model/permutation files,
  occupation window, symmetry labels and representative convention.
- Solver, effective subspace sizes, convergence parameters, cache
  configuration and all applicable ED2 environment settings.
- Machine and scheduler allocation, effective thread counts, CPU
  affinity and memory/scratch measurement definitions.
- Output files, diagnostics, validation thresholds, measured errors,
  exit status and any missing or incomplete phases.

Use a fresh output directory for each run because several output tables
are appended. A checkpoint read is not a fresh iterative solve;
record its provenance and independently check the reported state
when needed. See [outputs](../user-guide/outputs.md) and
[citation and versioning](../reference/citation-versioning.md).

For performance comparisons, hold the physical problem and accuracy
requirements fixed. Separate basis preparation, cache construction,
Hamiltonian action, other eigensolver work, observable evaluation and
total elapsed time. Record the actual Hamiltonian-action count rather
than assuming it equals the printed iteration counter. Use repeated
measurements with documented execution order and report their spread,
including invalid or incomplete runs as such. Distinguish array
payload estimates from measured resident memory, and the scratch file
payload from filesystem memory or scheduler accounting.

The [performance and memory guide](../user-guide/performance-and-memory.md)
and [cached Hamiltonian qualification notes](../development/cached-hamiltonian-hotpaths.md)
give implementation-specific details. Evidence for a development
commit does not automatically qualify a later revision, a published
release or a different hardware configuration.
