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
commutativity itself is not required. The default colexicographic path requires the user to establish these group
and character conditions. The opt-in certified lexicographic path in the
development implementation checks the finite permutation group and character;
see [symmetry-adapted basis construction](#symmetry-adapted-basis-construction).
Neither path establishes that the complete physical Hamiltonian commutes with
the supplied permutations.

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

## Symmetry-adapted basis construction

This section separates mathematical properties of the symmetry-reduced space
from implementation choices. The certified lexicographic path described here
is present in the development source; check the revision of your executable
before using it. Its presence here does not establish its availability in
every official release.

### Counting and labeling the retained product states

Let $c_i$ be the occupation cap at site $i$, with $0\le c_i\le 2S_i$,
and $C_j(k)$ the number of configurations of the first $j$ sites with
total occupation $k$. With $C_0(k)=\delta_{k,0}$ and zero counts for
negative $k$,

$
C_j(k)=\sum_{t=0}^{\min(c_j,k)} C_{j-1}(k-t),\qquad
D_{\rm raw}=\sum_{k=n_{\min}}^{n_{\max}} C_N(k).
$

Equivalently, $C_N(k)$ is the coefficient of $z^k$ in
$\prod_i(1+z+\cdots+z^{c_i})$. Counting tables support a one-to-one rank
and inverse rank of the retained configurations. In the development
implementation, raw ranks are stored separately from the compact indices
of the symmetry-reduced vectors; a raw rank need not fit in a four-byte
integer.

Each configuration is represented by a sorted multiset of site labels,
with site $i$ repeated $n_i$ times. Leading zeros pad the list to the
maximum retained occupation. Physical site permutations fix these padding
zeros. This representation accommodates repeated occupations, different
local spins, zero caps and occupation intervals without a special
three-particle data model.

### Orbits, characters and normalization

Let $G$ be the finite group generated by the supplied site permutations,
with active action $U(g)|x\rangle=|gx\rangle$. For a compatible
one-dimensional unitary character $\chi:G\to U(1)$, the orthogonal
projector is

$
P_\chi=\frac{1}{|G|}\sum_{g\in G}\overline{\chi(g)}\,U(g),
\qquad U(h)P_\chi=\chi(h)P_\chi .
$

For a representative $r$, let $G_r=\{g\in G:gr=r\}$ be the
**state stabilizer**. The projected product state's squared norm is

$
\|P_\chi|r\rangle\|^2=
\frac{1}{|G|}\sum_{h\in G_r}\overline{\chi(h)}
=
\begin{cases}
|G_r|/|G|,&\chi|_{G_r}=1,\\
0,&\text{otherwise}.
\end{cases}
$

Each product-state orbit contributes one basis vector if its stabilizer
has trivial character, and none otherwise. Distinct orbits have disjoint
product-state support, so their normalized projected vectors are mutually
orthogonal. The reduced dimension is the trace of the projector:

$
D_\chi=\frac{1}{|G|}\sum_{g\in G}
\overline{\chi(g)}\,|\{x:gx=x\}|.
$

The fixed-state count is over the retained product space. For the trivial
character this is Burnside's orbit-counting formula. Dividing the raw
dimension by the group order is not generally exact.

If the supplied ordered words cover every group element exactly $\mu$
times, the unnormalized word sum is $\mu |G|P_\chi|r\rangle$.
Its squared norm on an allowed orbit is $\mu^2|G||G_r|$.
This is the normalization quantity underlying the certified lexicographic
weight calculation.

### Representative conventions

Two distinct orders select representatives of product-state orbits:

- **Colexicographic (colex):** compare sorted site-label lists from the
  last entry to the first. This is the default convention.
- **Lexicographic (lex):** compare the same lists from the first entry
  to the last. Select this development path with `ED2_REPRESENTATIVE=lex`
  when supported by the executable.

The two conventions need not select the same product state. In lex mode,
the retained representatives are still sorted by their raw combinatorial
ranks for Hamiltonian lookup. The representative convention and storage
order are therefore distinct concepts.

For two representatives of the same allowed orbit, $r'=hr$, the normalized
projected states obey $q_{r'}=\chi(h)q_r$. Consequently, if the projected
basis columns form $Q_{\rm colex}$ and $Q_{\rm lex}$, there is a unitary
permutation-and-phase matrix $V$ such that

$
Q_{\rm lex}=Q_{\rm colex}V,\qquad
H_{\rm lex}=V^\dagger H_{\rm colex}V.
$

For the same valid group, character and retained product space, the
conventions describe the same projected Hamiltonian. Their spectra
agree mathematically, but identical floating-point summation order or
component-wise wavefunction equality is not implied. Transform basis
coordinates consistently when comparing states or observables.

### Site orbits and anchored lexicographic candidates

For each site $i$, let $a(i)=\min_{g\in G}g(i)$ be the smallest label in
its **site orbit**. For a nonvacuum configuration $x$, define
$a=\min_{i:n_i>0}a(i)$. Every group image has all occupied labels at
least $a$, and some image contains $a$. Hence the lexicographically
minimal image contains $a$.

This permits exact candidate reduction before testing representatives.
Partition candidates into classes by their least occupied site-orbit
minimum $a$:

1. Require one occupation at $a$ and reduce its residual cap by one.
2. Exclude all sites in site orbits whose minima are less than $a$.
3. Enumerate the remaining bounded occupations with the total-occupation
   interval reduced by one, and restore the compulsory occupation at $a$.
4. Keep only lex-minimal configurations with nonzero projected norm.

Only anchors with positive cap are used. An allowed vacuum is considered
separately. These classes are disjoint and every nonvacuum lex
representative belongs to one of them.

For illustration, a transitive group on $N$ spin-half sites at fixed
occupation $1\le k\le N$ gives $\binom{N-1}{k-1}$ anchored candidates
instead of $\binom Nk$ raw configurations. Their ratio is $k/N$.
This is a combinatorial count, not a runtime speedup. The general
construction does not assume spin-half sites, transitivity, a specific
geometry or a fixed occupation number.

### Exact canonical-image search with point stabilizers

Let $K_a=\{h\in G:ha=a\}$ be the **point stabilizer** of the anchor
site, distinct from the state stabilizer $G_r$. For each distinct
occupied site $s$ in the orbit of $a$, choose a transporter $T_s$
satisfying $T_s a=s$. All elements sending $s$ to $a$ are precisely
$h T_s^{-1}$ with $h\in K_a$.

The union of these transporter fibers covers every group element that
can give the lex-minimal image. Fibers for distinct $s$ are disjoint
as sets of group elements, although their images of the multiset can
coincide. Repeated occupations at one site need only one fiber.
If $u_a$ distinct occupied sites lie in the anchor orbit, the
canonical-image search examines at most $u_a|K_a|$ full images rather
than requiring a sweep of $|G|$ elements. This bounds image counts,
not group-preparation cost or elapsed time.

ED2 prepares site-orbit transversals and point stabilizers from the
supplied permutations. With $z=g(r)$ for a site $r$, the Schreier
generator $T_z^{-1}gT_r$ fixes $a$. Such generators construct the
point stabilizer and carry their corresponding character charges.
Integer charges modulo the least common multiple of the declared
periods encode the phases. Dictionary probes accelerate repeated
generator recognition; equality is resolved exactly, not inferred
from hash equality.

The certified path checks permutation validity, the fixed padding
site, preservation of caps, declared period closure, consistent
character charges, and coverage with uniform multiplicity by the
original ordered words. A failed certificate or group-resource limit
prevents explicit lex selection from proceeding. The certificate
does **not** establish that the site spins, couplings and fields
are invariant under these operations. The user must still establish
the physical symmetry of the Hamiltonian.

For implementation details, resource limits, validation commands and
background references, see the
[certified lexicographic basis](../development/certified-lex-basis.md)
and [exact permutation-group preparation](../development/exact-lex-setup-v5.md)
development notes.

### Capacity and verification boundaries

The raw count, number of anchored candidates and final projected dimension
are three different quantities. A large raw count does not by itself
require a vector of that length, nor does fitting a raw rank establish
that the reduced problem can be solved. Integer ranges for indices and
offsets, group preparation, working arrays, cache storage, solver
workspace and available memory impose additional constraints.

Consult the revision-specific
[integer-kind notes](../development/integer-kinds.md) and
[capacity preflight](../development/presto-capacity.md) for those limits.
An analytic count, a compact boundary test and a completed large-memory
eigensolve are different kinds of evidence. None substitutes for the others.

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

The following eigenproblem is defined in the retained symmetry-adapted
space of dimension $D$. Write $H$ for its complex Hermitian matrix.
All eigenvalues and convergence diagnostics refer to this space.
A converged eigensolve in a truncated space does not establish convergence
with respect to that truncation.

### Lanczos recurrence and Ritz pairs

Starting with a normalized vector $q_1$, Lanczos constructs the Krylov
space $\mathcal K_m(H,q_1)=\operatorname{span}\{q_1,Hq_1,\ldots,H^{m-1}q_1\}$.
In exact arithmetic, set $q_0=0$, $\beta_0=0$ and iterate

$$
\begin{aligned}
\alpha_j &= q_j^\dagger Hq_j,\\
w_j &= Hq_j-\alpha_jq_j-\beta_{j-1}q_{j-1},\\
\beta_j &= \|w_j\|_2,\qquad q_{j+1}=w_j/\beta_j .
\end{aligned}
$$

The last normalization requires a nonzero $\beta_j$. For an orthonormal
Krylov basis $Q_m=[q_1,\ldots,q_m]$, the real symmetric tridiagonal
matrix $T_m=Q_m^\dagger H Q_m$ has diagonal $\alpha_j$ and adjacent
off-diagonals $\beta_j$. The Lanczos relation is

$$
HQ_m=Q_mT_m+\beta_mq_{m+1}e_m^{\mathsf T},
$$

where $e_m$ is the last coordinate vector. An eigenpair
$T_my=\theta y$ gives the Ritz vector $u=Q_my$ and, for normalized $y$,

$$
\|Hu-\theta u\|_2=\beta_m|e_m^{\mathsf T}y|.
$$

This identity is exact for the ideal recurrence. In finite precision,
loss of orthogonality and errors in the recurrence can affect the
estimate; ED2 explicitly applies $H$ to returned eigenvectors to
evaluate their residuals.

### Conventional Lanczos: ALG=1

The conventional implementation seeks one lowest eigenpair. It stores
three work vectors for the recurrence, the starting/result vector,
and the scalar Lanczos coefficients. It periodically diagonalizes the
projected tridiagonal problem using LAPACK `DSTEVX`, selecting its
lowest eigenvalue and eigenvector. After the stopping decision, it
replays the recurrence from the saved starting vector and accumulates
the Ritz vector. This avoids storing all $m$ Krylov basis vectors,
at the cost of repeating Hamiltonian actions. The implementation does
not perform full reorthogonalization.

For a fresh successful solve with $m$ completed recurrence steps, the
initial pass uses $m$ Hamiltonian actions and the reconstruction uses
$m-1$. Two additional actions compute the final energy and $H^2$
diagnostics. Thus this solver call uses $2m+1$ actions, including its
final diagnostics but excluding subsequent observable calculations
or checkpoint-only runs. The printed Lanczos step count is $m$, not
this total action count.

Energy-change checks use `minitr`, `itrint` and `maxitr` as described
in the [input reference](../user-guide/input-format.md#input_lancz-alg1).
The first Ritz estimate has no preceding Ritz estimate, and cannot
alone satisfy the usual energy-change convergence test.

### Thick-restart Lanczos: ALG=2

The thick-restart method retains a chosen set of Ritz vectors between
cycles instead of starting a completely new single-vector Krylov space.
Use $m=\mathtt{NOM}$ for the subspace size, $k=\mathtt{NOK}$ for the
number of retained Ritz vectors, and $s=\mathtt{NOE}$ for the number
of reported eigenpairs. The input routine enforces $1\le s\le k$,
raises $m$ to at least $2k$, and requires the resulting $m\le D$.

In exact arithmetic, let $Y_k$ collect $k$ selected orthonormal
eigenvectors of $T_m$, with eigenvalues in the diagonal matrix
$\Theta_k$. The retained Ritz vectors $U_k=Q_mY_k$ satisfy

$$
HU_k=U_k\Theta_k+q_{m+1}b^\dagger,\qquad
b^\dagger=\beta_m e_m^{\mathsf T}Y_k .
$$

The row $b^\dagger$ contains the couplings to the continuation direction.
For the restarted basis $[U_k,q_{m+1}]$, the first projected block is

$$
\begin{pmatrix}
\Theta_k & b\\
b^\dagger & \alpha_{k+1}
\end{pmatrix}.
$$

Subsequent Lanczos directions expand the trailing part of the
projected matrix until the subspace again has size $m$. This explains
the arrowhead-plus-tridiagonal structure constructed by ED2.

ED2 first obtains the initial Ritz vectors from `DSTEVX`. At each
restart it retains the $k$ lowest Ritz vectors using a matrix
multiplication (`ZGEMM`) and copies them back into the basis.
The restart projected Hermitian problem is solved using `ZHEEVR`.
The implementation orthogonalizes newly generated directions against
earlier basis vectors with a sequential inner-product/subtraction
sweep. This is not the adaptive partial reorthogonalization strategy
described in all variants of thick-restart Lanczos, nor a guarantee
of perfect orthogonality in finite precision.

The maximum relative change is evaluated over all $k$ retained
energies, not just the $s$ reported states. Two consecutive checks
below the tolerance are required. In the first check the comparison
values are the initial Lanczos diagonal coefficients, not previous
Ritz values; later checks compare against the previous retained
Ritz energies. This is the implemented convergence policy, not a
residual-based test.

For a fresh successful run with $t$ iterations of the restart loop
(the value logged as `tritr` when convergence is reached), the
initial construction uses $m$ Hamiltonian actions. Each of the
$t-1$ continuation cycles adds $m-k$ actions, and final diagnostics
add $s$. Hence the count inside this solver call is

$$
N_H=m+(t-1)(m-k)+s .
$$

This excludes other phases of the application. The existing printed
`total lanczos step` value is $tm$, not this action count. Restart
multiplications, orthogonalization and projected solves are additional
work, so action counts alone do not determine elapsed time.

### Stopping criteria, residuals and energy shifts

Both iterative methods use random initial vectors without a
user-facing seed in the public NAMELIST. For successive Ritz values
$E_{\rm old}$ and $E_{\rm new}$ the usual relative-change metric is

$$
\delta_E=
\frac{|E_{\rm new}-E_{\rm old}|}
{\max(|E_{\rm new}|,|E_{\rm old}|,\operatorname{tiny})},
$$

where the denominator floor is the implementation's double-precision
`tiny(1d0)`. The tolerance `lnc_ene_conv` applies to this metric,
not to the absolute residual norm. A successful exit is not a
certificate that the returned state is the global lowest state in
a different symmetry sector, or even that the start vector had
adequate overlap with every desired eigenspace in this sector.

For a normalized reported vector $u$ with energy estimate $E$, assess

$$
\rho=\|Hu-Eu\|_2 .
$$

For a Hermitian matrix, $\min_{\lambda\in\sigma(H)}|\lambda-E|\le\rho$.
If the desired eigenvalue or cluster is isolated, and every eigenvalue
outside it is separated from $E$ by at least $\gamma>0$, then the
norm of the component of $u$ outside that spectral subspace is
bounded by $\rho/\gamma$. These statements follow by expanding $u$
in an exact orthonormal eigenbasis. They do not identify the desired
eigenvalue without additional information. In a degenerate eigenspace,
compare the subspace or appropriate observables rather than arbitrary
individual eigenvector components.

For the Rayleigh quotient $\bar E=u^\dagger Hu$, the variance obeys

$$
\|(H-\bar E I)u\|_2^2=u^\dagger H^2u-\bar E^2.
$$

The conventional Lanczos code also prints the dimensionless diagnostic
$|1-\bar E^2/\langle H^2\rangle|$ when its denominator is nonzero.
It is neither $\rho$ nor a shift-invariant accuracy measure.

In exact arithmetic $H'=H+cI$ leaves eigenvectors and Krylov spaces
unchanged, shifts Ritz values by $c$, and preserves the residual
when the energy estimate is shifted consistently. The relative
energy-change denominator, however, changes. A large constant offset
can make the energy-change test deceptively small; near zero energy
it can be overly restrictive. Interpret the explicit residual
against the physically relevant energy scale and accuracy.

### Krylov closure and finite-precision safeguards

An exact zero recurrence coefficient can indicate closure of the
Krylov space reached by the start vector. It does not imply that
the space contains every eigenspace of $H$.

In conventional Lanczos, the development source first tests for a
small recurrence norm relative to $\|Hq_j\|_2$ using
$32\epsilon_{\rm mach}$, with a positive floor. For a positive
near-breakdown norm before the full dimension is reached, it also
requires a small norm relative to the observed centered scale

$$
\max\left(\max_{\ell\le j}|\alpha_\ell-\alpha_1|,
          \max_{\ell<j}\beta_\ell\right).
$$

At the first step there is no such observed variation. An unresolved
positive first-step norm therefore causes a nonzero error exit
rather than being silently treated as a closed subspace. Exact
zero breakdown and reaching the full projected dimension retain
their normal completion paths. Even a scalar Hamiltonian can trigger
the positive near-breakdown guard through roundoff. These safeguards
address a specific false-closure mode; they do not provide a general
shift-invariant convergence criterion.

The current thick-restart implementation rejects a numerically
vanishing next Krylov direction before normalization. It does not
construct independent additional directions to span a degenerate
invariant space, and can reject even exact closure when a continuation
direction is required. Use dense `ALG=3` as an independent reference
when the matrix fits in memory. Exhausting either iterative solver's
configured iteration/restart limit without a permitted convergence
or completion condition produces a nonzero error exit. Consult the
[output guide](../user-guide/outputs.md#standard-output-and-convergence)
for diagnostic definitions.

### Vector storage and single-node capacity

Let $b_v=16$ bytes per complex double-precision vector element in the
documented build. The principal solver allocations (excluding basis,
Hamiltonian cache, model tables and other workspaces) are:

| Solver | Main simultaneously live large arrays | Principal payload |
| --- | --- | ---: |
| Conventional Lanczos | Three recurrence vectors and one caller-owned starting/result vector | $4b_v D$ |
| Thick-restart Lanczos | `psi(D,NOM+1)` and `Qk(D,NOK)` | $b_vD(m+1+k)$ |
| Dense Hermitian diagonalization | Input matrix and output eigenvector matrix | $2b_v D^2$ |

The two final diagnostic vectors for conventional Lanczos are allocated
after the three recurrence vectors are released; with the result
vector, this phase uses three rather than four large vectors. The
scalar/projected work arrays are additional and depend on iteration
limits and subspace size. In thick-restart Lanczos, the initial
projected arrays include a real $m\times m$ coefficient matrix and
two complex $m\times m$ matrices, contributing $40m^2$ bytes in
addition to the large vectors. Later LAPACK work arrays depend on
workspace queries. Reducing `NOE` alone does not reduce the allocated
Krylov basis unless the chosen `NOK` or `NOM` also changes.

Dense `ALG=3` explicitly builds the Hermitian matrix and calls
`ZHEEVR`. Its two full complex arrays require $32D^2$ bytes before
eigenvalues and LAPACK workspace; this is not a sparse method.

In the int64 raw-rank/int32 reduced-index development layout, the
resident representative rank and normalization arrays alone take
$16D$ bytes. For a full CSR iterative solve, a useful principal
payload estimate is therefore

$$
M_{\rm principal}=16D+8(D+1)+20E+M_{\rm vectors},
$$

where $E$ is the number of retained ordered records, not the number
of distinct nonzero elements. This does not include all live arrays
or guarantee a successful allocation. Check the actual version's
integer bounds, solver workspaces, memory and backend contracts in
the [integer-kind notes](../development/integer-kinds.md) and
[capacity preflight](../development/presto-capacity.md).

In particular, the signed 32-bit endpoint $D=2^{31}-1$ corresponds
to almost 32 GiB per complex vector, and almost 160 GiB for the
resident rank/normalization pair and four Lanczos vectors alone.
These are payload calculations, not measured memory or a completed
eigensolve at that dimension. A 64-bit raw rank or CSR offset does
not imply that a vector of raw dimension is allocated. The actual
feasible reduced dimension is constrained by the selected algorithm
and available memory even when indices and library arguments fit.

### Background references

- C. Lanczos, [An iteration method for the solution of the eigenvalue
  problem of linear differential and integral operators](https://doi.org/10.6028/jres.045.026),
  *Journal of Research of the National Bureau of Standards* **45**,
  255–282 (1950).
- K. Wu and H. Simon, [Thick-restart Lanczos method for large symmetric
  eigenvalue problems](https://doi.org/10.1137/S0895479898334605),
  *SIAM Journal on Matrix Analysis and Applications* **22**,
  602–616 (2000).

The formulas describe the underlying algorithms; the current ED2
implementation, its particular stopping policy and its numerical
qualification must be assessed separately from these references.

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
| Basis and projected operator | `tests/lex_basis/validate_v4.py` | Independent bounded-state/word enumeration, projected matrices, representative phase map and optional NumPy eigenpair checks |
| Cache arithmetic | `tests/cpc_cache_hotpath_regression.py` | Ordered-cache and complex action checks; same-layout cross-build fingerprints when a reference executable is supplied |
| Integer and storage boundaries | `tests/integer_kinds/validate_rank64.py` and `validate_cache_bounds.py` | Rank/count checks, explicit rejection and small shifted-offset addressing tests |
| Large calculation | Full example or physical capacity run | Only the actual model, allocation, kernel and phases completed in that run |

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
