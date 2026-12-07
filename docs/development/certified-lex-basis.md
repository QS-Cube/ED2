# Certified lexicographic basis preparation

The development source provides an explicit representative convention,
`ED2_REPRESENTATIVE=lex`, for preparing a symmetry-adapted basis through point
stabilizers. The default `colex` path preserves the v3 basis and its operation
tuple convention. Both modes use the same six permutation input slots.

## Canonical image and anchored candidates

Sort an occupation multiset in ascending site order, retaining padding zeros.
The lex mode compares this list from the first entry. Let `a` be the smallest
site-orbit minimum among its occupied sites. Every lex representative contains
`a`. For each occupied site `s` in the orbit of `a`, a transporter sends `s` to
`a`; applying the point stabilizer then covers every candidate for the minimum.
Duplicate occupied sites contribute a single transporter fiber.

The basis allocator removes one mandatory occupation at `a`, decreases that
site's capacity by one, and sets capacities of every smaller site orbit to zero.
It enumerates the remaining bounded occupations in disjoint chunks. Repeated
occupations, mixed local spin caps, zero caps, number intervals and nontransitive
actions follow the same rule. A vacuum is included once when its character is
allowed. Retained representatives are sorted by the existing raw rank so the
Hamiltonian's binary lookup remains valid.

For a transitive spin-1/2 system with three flipped spins this changes the
candidate count from `C(N,3)` to `C(N-1,2)`. At 1728 sites these counts are
858,470,976 and 1,490,401. For translations, translations with three reflections,
and translations with full cubic `Oh`, a three-site canonical query examines at
most 3, 24, and 144 complete images, respectively. Setup, early rejection,
sorting and cache construction also enter elapsed time, so the candidate count
and image count are reported separately from measured speedups.

For a certified identity group, lex and colex coordinates coincide. The
allocator fills the complete raw-rank sequence and its uniform normalization
directly, and the canonical query returns its input.

## Exact certificate from the existing input

The implementation builds site-orbit transversals and the corresponding bounded
point stabilizers using Schreier generators. It checks each input permutation,
padding zero, capacity preservation, period closure, and the one-dimensional
character. Character charges are integers modulo the least common multiple of
the supplied periods. Original six-factor words must cover the generated group
with uniform multiplicity. Collision-resolved hash tables compare complete
permutations or established group signatures for equality.

The first original word for each group element supplies an operation tuple
compatible with the current Hamiltonian routines. An already canonical input
uses the identity tuple. A successful serial setup leaves all query tables
read-only for OpenMP workers, including indices for every site orbit.

The [v5 preparation implementation](exact-lex-setup-v5.md) recognizes repeated
Schreier generators with sparse dictionary probes and complete permutation
equality. It reduces repeated array construction while retaining the same
certified group, character and representative coordinates.

The default certificate limits are 200,000 original words, a point stabilizer
of at most 4096 elements and 256 MiB of explicitly modeled tables and setup
workspace. The capacity-enabled implementation also counts the allocated
point-index descriptors using the compiler's reported size. Diagnostics
distinguish resident tables and setup peaks. Process RSS additionally includes
unmodeled compiler temporaries, other runtime/allocator metadata, worker stacks,
and the storage used by occupation, Hamiltonian and solver phases. Explicit
lex selection reports a certificate or resource failure before basis work;
the colex mode remains available for the original finite-word contract.
In the subsequent capacity-enabled implementation, these three defaults
can be raised explicitly through the [configurable lex resource limits](lex-resource-limits.md).
The same note explains the shared major-array budget and persistent table
accounting. The [PRESTO lex capacity campaign](lex-capacity-presto.md) keeps
basis and matrix-action qualification distinct from a solver run.

## Projected-space equivalence

For the projector `P_chi = |G|^-1 sum_g chi(g)* U(g)`, where `*` denotes complex
conjugation, changing a representative by `r' = h r` changes its normalized
projected column by `q_r' = chi(h) q_r`. Hence the two basis matrices obey
`Q_lex = Q_colex V`, with `V` a permutation with unit-modulus phases, and
`H_lex = V^dagger H_colex V`. The validation checks this relation for complete
complex matrices and mapped eigenvectors.

For uniform original-word multiplicity `d`, an allowed state's squared
normalization is `d^2 |G| |G_r|`; it is zero when the character is nontrivial on
its state stabilizer. Integer character tests make this decision directly.

The lex rule is distinct from the existing colex rule. For example the cycle
`[6,5,2,7,4,3,1]` acting on `{1,2,6}` has colex minimum `{2,3,4}` and lex minimum
`{1,2,6}`. Site anchoring is therefore selected together with the lex convention.

## Wavefunction provenance

New wavefunction files carry a versioned header and exact basis metadata before
their coefficient record. Each vector records its convention, spin capacities,
symmetry sector and permutations, representative ranks and normalization.
Reading verifies the metadata of the particular vector requested, including
when only part of a saved vector range was rewritten. The reader accepts legacy
untagged colex vectors with record-size and finite-coefficient checks; lex reads
use the versioned format. The shared `basis.bin` is a diagnostic copy.

## Reproduce the native gate

```bash
python3 tests/lex_basis/validate_v4.py \
  --source source --out lex-validation --fc gfortran
python3 tests/audit_basis_symmetry.py --fc gfortran
```

Add `--baseline-source /path/to/frozen-v3/source` for the bitwise default-colex
comparison. The independent oracle enumerates complete six-factor words and
bounded raw occupations. It checks arbitrary relabeling, nontransitive actions,
mixed caps, number intervals, padding, vacuum, complex characters, rejected
certificates, limited actual OpenMP teams, repeated preparation and checkpoints.
Every column of the native dense Hamiltonian and all five cache paths is checked
against independently constructed spin matrices. These gates require Python's
standard library; NumPy additionally checks all eigenvalues and eigenvectors.

## Background

- C. Jefferson, E. Jonauskyte, M. Pfeiffer and R. Waldecker,
  [Minimal and Canonical Images](https://arxiv.org/abs/1703.00197),
  Journal of Algebra 521 (2019), 481–506.
- [GAP reference: permutation groups and stabilizer chains](https://docs.gap-system.org/doc/ref/chap43.html).

The ED2 implementation specializes these group ideas to bounded occupation
multisets, the supplied six-word interface and phase-aware projected bases.
