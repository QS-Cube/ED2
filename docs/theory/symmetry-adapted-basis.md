# Symmetry-adapted basis

[Theory and algorithms overview](algorithms.md) · [Hamiltonian construction and caching](hamiltonian-construction.md) · [Lanczos and thick-restart solvers](iterative-solvers.md) · [Numerical validation and reproducibility](numerical-reproducibility.md)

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

$$
C_j(k)=\sum_{t=0}^{\min(c_j,k)} C_{j-1}(k-t),\qquad
D_{\rm raw}=\sum_{k=n_{\min}}^{n_{\max}} C_N(k).
$$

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

$$
P_\chi=\frac{1}{|G|}\sum_{g\in G}\overline{\chi(g)}\,U(g),
\qquad U(h)P_\chi=\chi(h)P_\chi .
$$

For a representative $r$, let $G_r=\{g\in G:gr=r\}$ be the
**state stabilizer**. The projected product state's squared norm is

$$
\|P_\chi|r\rangle\|^2=
\frac{1}{|G|}\sum_{h\in G_r}\overline{\chi(h)}
=
\begin{cases}
|G_r|/|G|,&\chi|_{G_r}=1,\\
0,&\text{otherwise}.
\end{cases}
$$

Each product-state orbit contributes one basis vector if its stabilizer
has trivial character, and none otherwise. Distinct orbits have disjoint
product-state support, so their normalized projected vectors are mutually
orthogonal. The reduced dimension is the trace of the projector:

$$
D_\chi=\frac{1}{|G|}\sum_{g\in G}
\overline{\chi(g)}\,|\{x:gx=x\}|.
$$

The fixed-state count is over the retained product space. For the trivial
character this is Burnside's orbit-counting formula. Dividing the raw
dimension by the group order is not generally exact.

If the supplied ordered words cover every group element exactly $\mu$
times, the unnormalized word sum is $\mu |G|P_\chi|r\rangle$.
Its squared norm on an allowed orbit is $\mu^2|G||G_r|$.
This is the normalization quantity underlying the certified lexicographic
weight calculation. In the
[capacity-enabled `lex_weight` implementation](https://github.com/ueda1984/ED2/blob/e50f13767778321644d02a63782eb6d5d1ab4ed5/source/lex_symmetry.f90),
`ro` is this squared norm; basis construction stores its square root
in `list_r`. These factors refer to the unnormalized word sum; the
orthogonal projection $P_\chi|r\rangle$ has squared norm $|G_r|/|G|$.
The common word multiplicity and group-order
factors cancel in `list_r(j)/list_r(i)`.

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

$$
Q_{\rm lex}=Q_{\rm colex}V,\qquad
H_{\rm lex}=V^\dagger H_{\rm colex}V.
$$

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
In the capacity-enabled development implementation, the default certificate
ceilings are configurable; the [lex resource limits](../development/lex-resource-limits.md)
explain the independent word, stabilizer and table budgets and how resident
lex tables enter later memory checks. The [lex capacity campaign](../development/lex-capacity-presto.md)
qualifies preparation and matrix action separately from eigensolver completion.
An analytic count, a compact boundary test and a completed large-memory
eigensolve are different kinds of evidence. None substitutes for the others.
