# Theory and algorithms

ED2 constructs a quantum-spin Hamiltonian in a selected basis and solves its
Hermitian eigenvalue problem. The result is exact up to numerical error **for
the retained space**. A truncation that is not an invariant subspace of the
physical Hamiltonian is an approximation to the full problem.

## Local spins and occupation basis

Site `i` has spin `S_i` and magnetic quantum numbers
`m_i=-S_i,-S_i+1,...,S_i`. Different sites may have different spins. Define
`n_i=S_i-m_i`, measured from the fully polarized state. Before restrictions,

$$
\dim\mathcal H_{\mathrm{full}}=\prod_i(2S_i+1).
$$

ED2 enumerates states satisfying the local caps in `FILE_NODmax` and
`NODmin <= sum_i n_i <= NODmax`. For equal spins this reduces to the familiar
full-space dimension `(2S+1)^NOS` only when no states are excluded.

When `[H, S^z_total]=0`, a fixed occupation selects an exact magnetization
sector. If transverse fields, unequal `Jx,Jy`, or other nonconserving terms
couple that sector to excluded states, the calculation instead solves `P H P`,
where `P` projects onto the retained states. Convergence with respect to the
occupation window must then be checked independently of eigensolver convergence.

## Spatial symmetry projection

Up to six finite-order site permutations are supplied explicitly, each with
an order `L_m`, sector `M_m`, and site-image list. The code finds representative
product states, computes their orbit normalization, and assembles the matrix
in the resulting symmetry-adapted basis. Let `T_m` actively move the spin
occupation at each site to the site specified by its image list. For that
active convention the sector eigenvalue is

$$
T_m|\Psi\rangle=e^{+2\pi iM_m/L_m}|\Psi\rangle.
$$

Translations and compatible point-group operations can be used when they
preserve the full Hamiltonian and the retained basis. Site-dependent spins,
fields, oriented DM vectors, and the local occupation caps all enter this
condition. Geometry alone is insufficient, and ED2 does not automatically
verify commutation with `H`.

The ordered products enumerated by ED2 must cover the generated finite group
uniformly, and the assigned scalar phases must define a consistent
one-dimensional character, including all relations between generators.
Commuting generators with compatible characters are a sufficient case;
commutativity itself is not required. ED2 does not automatically validate
these group and character compatibility conditions.

For a translation `T` and reflection `R`, the relation `R T R^-1 = T^-1`
requires a scalar translation character equal to its inverse: momentum zero,
or pi when available. The zero-momentum/even-reflection ex9 sector is
therefore compatible even though its translation and reflection permutations
do not commute. Generic nonzero momentum combined with reflection requires
a multidimensional representation, which these scalar labels do not
implement. Defining the translation as the inverse/passive permutation would
instead give the negative sign in the phase convention above.

There is also no separate spin-inversion parity input in this version.
Symmetry reduction factors depend on orbit sizes and the chosen character;
division by the number of sites is only a rough estimate in suitable
translation sectors.

## Hamiltonian conventions

The implemented model has XYZ exchange, directed DM coupling, symmetric
off-diagonal exchange, and a **positive** field coefficient `+h_i.S_i`. A
physical Zeeman coupling `-B_i.S_i` therefore requires `h_i=-B_i`. The complete
bond-column order and orientation rules are in the
[input reference](../user-guide/input-format.md#hamiltonian-lists-and-sign-conventions).

Off-diagonal channel coefficients are tested against the implementation's
absolute threshold `1e-15`. Terms below that threshold are omitted during
physical row generation. Optional CSR conversion adds no further drop
tolerance and preserves occupied records and their order.

## Matrix storage and multiplication

### From local operators to projected rows

ED2 constructs rows of the projected Hamiltonian without first constructing
the full product-basis matrix. For local occupation $n_i=S_i-m_i$, the
single-site spin operators have matrix elements

$$
\begin{aligned}
S_i^z|n_i\rangle&=(S_i-n_i)|n_i\rangle,\\
S_i^+|n_i\rangle&=\sqrt{n_i(2S_i-n_i+1)}|n_i-1\rangle,\\
S_i^-|n_i\rangle&=\sqrt{(n_i+1)(2S_i-n_i)}|n_i+1\rangle .
\end{aligned}
$$

The transverse components are linear combinations of these ladder
operators. A one-site field has up to two occupation-changing channels,
and a general two-site exchange tensor has up to eight, in addition to
their occupation-preserving terms. The generator checks local caps and
the total retained occupation interval, and applies the channel-coefficient
threshold described under [Hamiltonian conventions](#hamiltonian-conventions).
It maps each allowed destination into the selected representative basis.
This construction uses the supplied interaction lists rather than a
particular lattice geometry or fixed number of spin flips.

For a valid finite group $G$ and one-dimensional character $\chi$, write
$q_i=P_\chi|r_i\rangle/\sqrt{p_i}$ for the normalized projected vector of
representative $r_i$, where

$$
P_\chi=|G|^{-1}\sum_{g\in G}\overline{\chi(g)}U(g),\qquad
p_i=\langle r_i|P_\chi|r_i\rangle>0 .
$$

If a product configuration $x$ belongs to the orbit of $r_j$ and
$gx=r_j$, its coefficient in $q_j$ is $\chi(g)\sqrt{p_j}$.
Since the Hamiltonian preserves the projected space, the row element can
be written as

$$
(H_\chi)_{ij}=
\sum_{x\in G r_j}
\langle r_i|H|x\rangle\,\chi(g_x)
\sqrt{\frac{p_j}{p_i}},\qquad g_x x=r_j .
$$

Here $H$ denotes the operator restricted to the retained product space.
If that restriction is not an invariant space of the original Hamiltonian,
it is the operator $PHP$ rather than the full physical Hamiltonian.
The transporter choice is immaterial on an allowed orbit because
$\chi$ is trivial on its state stabilizer.

In the implementation, the ratio of stored normalization factors
`list_r(j)/list_r(i)` supplies $\sqrt{p_j/p_i}$, and the active
transporter supplies its phase through `explist`. The code generates row
coefficients, not the conjugate column coefficients of $H|r_i\rangle$.
This distinction is important for complex interactions and nonreal
characters. The target rank is located in the sorted representative
list, and configurations without an allowed representative contribute
no matrix entry in this sector.

Each local term may append an ordered record consisting of a compact
target index and a complex coefficient. Several records can have the
same target after projection, even the source row's own index. The
implementation accumulates the occupation-preserving contributions in
one diagonal record. The Hamiltonian element is the sum of all
records with the same target, rather than the coefficient of a
necessarily unique sparse-matrix entry.

### Padded row capacity and partial caching

Let $D$ be the reduced dimension and $D_c$ the number of cached rows.
For `ALG=1` and `ALG=2`, a negative `wk_dim` requests $D_c=D$,
zero requests $D_c=0$, and a positive value requests
$D_c=\min(\mathtt{wk\_dim},D)$. The first $D_c$ rows are cached;
remaining rows are evaluated from local operators at each Hamiltonian action.

Let $W$ be the allocated record capacity per padded row, including its
diagonal record. An explicit nonnegative `MNTE` sets $W=\mathtt{MNTE}+1$.
The conventional automatic capacity for negative `MNTE` is

$$
W_{\rm nominal}=1+2N_{\rm one}+8N_{\rm two}.
$$

The optional coefficient-certified bound, also selected only for
automatic capacity, counts channels that pass the same
$|c|>\epsilon$ test as the row generator:

$$
W_{\rm coeff}=1+\sum_{\text{occupation-changing channels }t}
\mathbf{1}_{|c_t|>\epsilon}.
$$

The sum runs over supplied interaction records, not distinct bonds or
distinct projected targets. Occupation constraints, local spin factors
and symmetry can suppress additional records; the bound need not be
tight. It does not introduce a new approximation or change the explicit
user capacity. See the [coefficient-bound implementation](../development/coefficient-certified-cache-cap-main.md).

### Ordered complex CSR representation

For a fully cached matrix, let $e_i$ be the number of stored records in
row $i$ and $E=\sum_{i=1}^D e_i$. The CSR offsets are one-based:

$$
p_1=1,\qquad p_{i+1}=p_i+e_i,\qquad p_{D+1}=E+1.
$$

The cached Hamiltonian action is

$$
(H_\chi v)_i=\sum_{t=p_i}^{p_{i+1}-1} a_t\,v_{j_t},
$$

where $j_t$ and $a_t$ are the retained target and complex coefficient.
ED2's ordered CSR preserves duplicate targets, explicit zero records
and the original within-row record order. Thus $E$ denotes the number
of retained records, not the number of distinct mathematically nonzero
entries. Packing does not add another coefficient threshold, reorder
records or fuse duplicate targets. Full caching avoids repeated
representative searches; it works for real and complex Hamiltonians.

### Construction strategies and memory accounting

The optional complex CSR paths require a full cache. The historical
padded path remains the overall default. Availability of the newer
single-generation method depends on the executable's revision.

- **Padded cache:** generate rows once and retain their fixed-capacity arrays.
- **Padded then CSR:** generate all padded rows once and pack their occupied
  records. Either retain the padded arrays or release them after packing.
- **Direct two-pass CSR:** reuse a bounded batch of padded rows. First
  generate and count records, form offsets and allocate exact-size CSR
  arrays. Regenerate the rows in a second pass and pack directly into
  disjoint CSR spans.
- **Direct single-generation CSR (spool):** generate each row once, pack
  the batch into contiguous buffers, and write it to a temporary
  sequential stream. After the last batch, release both staging buffers,
  allocate the exact-size CSR arrays and restore the ordered records.
  This trades the second physical generation pass for temporary I/O.

The direct methods share the physical row generator. Neither requires a
full padded matrix to coexist with the final CSR arrays.

For a byte accounting independent of the selected integer representation,
let $b$ denote bytes per retained record, $r$ bytes per CSR row pointer,
and $B$ the actual direct batch size ($1\le B\le D$).
Define the principal cache-array payloads

$$
A=bWD,\quad R=r(D+1),\quad C=R+bE,\quad S=bWB .
$$

For the documented int32 target, complex128 coefficient and int64
row-pointer layout, $b=20$ and $r=8$. Earlier revisions may use a different
row-pointer width; consult the actual build.

| Full-cache method | Long-lived cache payload | Construction cache payload (upper bound) | Temporary file payload | Physical row generations |
| --- | ---: | ---: | ---: | ---: |
| Padded | $A$ | $A$ | 0 | $D$ |
| Padded + retained CSR | $A+C$ | $A+C$ | 0 | $D$ |
| Padded then release | $C$ | $A+C$ | 0 | $D$ |
| Direct two-pass | $C$ | $C+S$ | 0 | $2D$ |
| Direct spool | $C$ | $\max(R+2S,C)$ | $bE$ | $D$ |

A partially cached padded matrix has principal payload $bWD_c$.
The spool bound accounts for both padded and packed staging during
generation and only the final CSR arrays after staging is released.
A large batch can therefore increase its peak cache payload. All
these expressions concern the principal cache arrays and scratch-file
payload, **not peak process RSS** or a scheduler's total memory charge.
Basis arrays, solver vectors, per-thread workspace, compiler temporaries,
I/O buffers and the filesystem page cache are additional. A RAM-backed
scratch filesystem is not a free extension of physical memory.

See [ordered complex CSR](../development/generic-complex-csr-main.md),
[padded-cache release](../development/csr-release-padded-main.md),
[direct two-pass construction](../development/direct-complex-csr-two-pass.md),
and [single-generation construction](../development/direct-complex-csr-spool.md)
for revision-specific implementation details.

### Work and numerical equivalence

If an iterative calculation makes $K$ Hamiltonian applications, its
elapsed time includes basis preparation, one-time cache construction,
the $K$ actions, other eigensolver operations and any observable
calculations. In a full CSR cache the inner action visits $E$ ordered
records per application, in addition to per-row initialization and
parallel overhead. Uncached rows also require physical transition
generation and symmetry lookup at each application.

The two-pass and spool methods have the same final CSR representation.
Their construction costs differ: two-pass repeats row generation;
spool adds packing and scratch writes and reads. Which is faster
depends on physical row-generation cost, memory bandwidth, batch
size and scratch performance. The formulas above do not predict a
measured wall time or an OpenMP speedup.

The full-cache action in the development source returns after the
cached-row loop rather than dispatching an empty uncached OpenMP loop.
This changes neither the ordered records nor the row arithmetic.
See [cached Hamiltonian work](../development/cached-hamiltonian-hotpaths.md).
In partial or uncached mode individual diagonal contributions can be
multiplied before summation, so mathematically equivalent layouts
need not be bitwise equal. Compiler reassociation and different
parallel reductions also matter.

A comparison should establish the same input, representative basis
(or a verified coordinate transformation), ordered records where
applicable, Hamiltonian action and eigensolver accuracy before comparing
performance. For user controls and measured-memory interpretation see
[performance and memory](../user-guide/performance-and-memory.md).
For checked integer and allocation boundaries see
[integer kinds and large basis labels](../development/integer-kinds.md)
and [capacity preflight](../development/presto-capacity.md).
A valid count or offset does not establish that the arrays fit the
available memory or that a complete eigensolve has been demonstrated.

For `ALG=3`, ED2 explicitly constructs the dense complex Hermitian
matrix and calls LAPACK `ZHEEVR`. Its matrix payload alone grows as
$16D^2$ bytes in the complex128 layout, before eigenvectors and solver
workspace. It is not a sparse CSR eigensolver.

## Iterative solvers and their limits

`ALG=1` is a conventional Lanczos implementation for one lowest state. It
stores a small number of full vectors, diagonalizes the tridiagonal Krylov
matrix, and reconstructs the eigenvector in another pass. Its stopping test
uses relative changes between successive lowest Ritz estimates, not an
explicit residual criterion. The first Ritz estimate is recorded but cannot
itself satisfy convergence because there is no previous estimate. Exact zero
Krylov residuals are handled without normalizing a zero vector; an exactly
one-dimensional invariant subspace retains its complete normalized vector.
The implementation does not perform full basis reorthogonalization in this
path.

A small nonzero Krylov residual relative to `||H q||` alone can be misleading
when a large constant energy offset hides the spectral width. Before claiming
early closure, `ALG=1` also requires that residual to be small relative to the
variation already observed in the diagonal Lanczos coefficients and previous
off-diagonal coefficients. A positive near-breakdown residual in the first
iteration has no such observed scale and causes a nonzero error exit. Exact
zero breakdown and reaching the complete projected dimension retain their
normal completion paths. This conservative check prevents an identified
false-success case; it is not a general residual-based convergence guarantee.

Even a scalar Hamiltonian may therefore stop if roundoff leaves a nonzero
first-step residual. Remove an avoidable constant energy offset, validate
against an independent solver, or use `ALG=3` when the dense matrix fits in
memory. Do not interpret this diagnostic as a valid computed ground state.

`ALG=2` implements thick-restart Lanczos. `NOM` is the Krylov-space size and
`NOK` is the number of retained Ritz vectors. The implementation performs
reorthogonalization and checks relative changes in the retained Ritz energies.
It computes `NOE` reported eigenpairs, subject to the workspace and projected
dimension constraints listed in the
[input reference](../user-guide/input-format.md#input_trlan-alg2).

Both methods use random initial vectors, with no user-facing seed parameter
in the public NAMELIST. Their relative energy-change denominators are bounded
below by `tiny(1d0)` to avoid division by zero. Both print explicit residual
norms `||Hψ-Eψ||`, which must be assessed separately from the stopping test.
Finite precision, loss of orthogonality, nearly zero energies, and iteration
limits still require attention.

The ordinary relative Ritz-energy stopping test remains sensitive to a large
constant energy shift. The additional near-breakdown guard above addresses
one false-closure failure; it does not make all Lanczos convergence tests
shift-invariant. Assess residuals against the energy scale and accuracy
relevant to the observable, rather than against a large constant offset.

Exhausting the configured iteration or restart limit before convergence
causes a nonzero error exit. A complete Lanczos basis or a sufficiently
resolved closed Krylov subspace can terminate successfully without an
energy-change check.

The TRLan implementation stops with a nonzero status if it encounters a
numerically vanishing Krylov direction. It does not construct additional
independent vectors to complete a degenerate invariant subspace. Use dense
`ALG=3` for small problems in this regime. An unchanged energy can coexist
with a poor eigenvector: check normalization and residuals, compare with
independently constructed small-system spectra, and distinguish a single
vector from the whole degenerate eigenspace.
The [output guide](../user-guide/outputs.md#standard-output-and-convergence)
explains what the printed diagnostics actually measure.

## OpenMP and numerical reproducibility

ED2 uses shared-memory OpenMP and has no MPI decomposition. BLAS may have its
own threads; control those separately to avoid nested oversubscription. Record
the compiler, optimization flags, BLAS backend, and thread counts. Mathematical
agreement does not imply bitwise reproducibility across compilers, `-Ofast`
reassociation, or parallel reductions.

The bundled example smoke tests are useful for detecting execution failures.
A scientific validation also needs numerical comparisons: spectra, residuals,
operator conventions, and observables for suitable independent reference
problems. The implementation and the archived source revision remain the
reference for the available behavior; a manuscript under preparation does not
establish that every proposed method is present in the public code.
