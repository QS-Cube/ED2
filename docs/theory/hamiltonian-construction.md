# Hamiltonian construction and caching

[Theory and algorithms overview](algorithms.md) · [Symmetry-adapted basis](symmetry-adapted-basis.md) · [Lanczos and thick-restart solvers](iterative-solvers.md) · [Numerical validation and reproducibility](numerical-reproducibility.md)

## Hamiltonian conventions

The implemented model has XYZ exchange, directed DM coupling, symmetric
off-diagonal exchange, and a **positive** field coefficient `+h_i.S_i`. A
physical Zeeman coupling `-B_i.S_i` therefore requires `h_i=-B_i`. The complete
bond-column order and orientation rules are in the
[input reference](../user-guide/input-format.md#hamiltonian-lists-and-sign-conventions).

Off-diagonal channel coefficients are tested against the implementation's
absolute threshold `1e-15`. Terms at or below that threshold are omitted during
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

These conventions can be checked against `make_wk_loc_and_ele`,
`make_full_hamiltonian` and `ham_to_vec_wave_vector` in the
[capacity-enabled implementation](https://github.com/ueda1984/ED2/blob/e50f13767778321644d02a63782eb6d5d1ab4ed5/source/ham2vec.f90).
In particular, the one-site coefficient for the row connecting occupation
$n_i$ to $n_i-1$ is $(h_i^x+i h_i^y)/2$, consistent with the row formula
above and the stated active symmetry convention.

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
