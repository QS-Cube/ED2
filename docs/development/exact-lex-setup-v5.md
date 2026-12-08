# Faster exact permutation-group preparation

The lex representative mode prepares a site-orbit decomposition, point
stabilizers, character charges, and an exact certificate for the six supplied
permutation powers. These structures support every subsequent basis and
Hamiltonian query. The v5 implementation accelerates their construction by
recognizing repeated Schreier generators before constructing their complete
permutation arrays.

The implementation uses the supplied permutations and site labels. The same
procedure handles a relabeled lattice, multiple site orbits, mixed local
capacities, and any compatible one-dimensional character within the existing
resource bounds. Use `ED2_REPRESENTATIVE=lex` to select this basis convention.
The [basis and certificate description](certified-lex-basis.md) specifies the
complete input contract.

## Exact comparison with less temporary work

Let `a` be the anchor of a site orbit. A stored transversal `T_r` sends `a` to
`r`. For a generator `g`, put `z = g(r)`. The corresponding Schreier generator
is

```text
u = inverse(T_z) g T_r.
```

An orbit traversal can encounter the same `u` many times. The previous lookup
formed all `N + 1` entries of `u` and hashed the entire array on every encounter.
The new lookup first evaluates at most eight deterministically spaced physical
sites to choose a dictionary bucket. For each entry `S` in that bucket it then
checks

```text
g(T_r(x)) = T_z(S(x))  for every physical site x.
```

Since `T_z` is a certified permutation, this equality is equivalent to
`u = S`. Padding site zero is already fixed by every input operation and every
constructed permutation. The complete array of `u` is constructed when a new
distinct Schreier generator is inserted. A repeated generator uses the exact
comparison directly, saving the full temporary-array write and full-array hash.

The probe values only select search candidates. Distinct permutations may
agree on every probe; the full comparison resolves that case. Character charges
are compared after exact permutation equality, so inconsistent phases still
produce the corresponding certificate error. Insertion order, stabilizer
closure order, representative order, normalization, and the original-word
transporter convention follow the same deterministic construction as v4.

The full equality check remains linear in the number of sites. The speedup
comes from reducing repeated array work and dictionary collisions while
preserving the exact decision. In that v4-to-v5 comparison, the retained
group-table layout and numeric memory accounting were unchanged. The later
[capacity update](lex-resource-limits.md) adds allocated point-index descriptors
to the modeled payload and exposes configurable limits; historical v4/v5
byte counts are consequently not a current allocation-size reference.

## Hash distribution for group signatures

The dictionary hash folds the upper 32, 16, and 8 bits into the lower bits
before masking to a power-of-two table size. A shared `finish_hash_slot`
function is used by ordinary and allocation-free transporter lookups. This
spreads signatures whose final images share low bits across more buckets.
Bitwise shifts and exclusive-or operations make the calculation independent of
signed-overflow behavior. Complete permutation or certified separating-signature
comparisons resolve every collision.

## Validation against frozen v4

`tests/lex_setup_v5/validate_setup_v5.py` compares the candidate directly with
the merged v4 source at
`d5c8518d8d5347332e16c0d135902507dab6423f`. Both executables use the lex
representative convention. The runner checks complete representative images,
operation tuples, normalization weights, basis ranks and norms, and also checks
the results against independent enumeration of the input words.

The fixtures include arbitrary relabeling, nontransitive actions, zero and mixed
capacities, vacuum and occupation-number intervals, complex characters,
redundant words, certificate failures and resource limits. Adversarial fixtures
place a nontrivial symmetric-group action entirely outside the eight probes,
forcing colliding probe signatures to be resolved by full equality. Repeated
valid, invalid and valid preparations check that a failed setup leaves a clean
state.

```bash
python3 tests/lex_setup_v5/validate_setup_v5.py \
  --source source --baseline-source /path/to/frozen-v4/source \
  --out lex-setup-v5-validation --fc gfortran
python3 tests/lex_basis/validate_v4.py \
  --source source --out lex-physical-validation --fc gfortran
```

The second command covers the independently constructed physical Hamiltonians,
all five matrix-action paths, character phases and saved-wavefunction metadata.
The CI workflow runs both gates with GNU Fortran 13 and 14.

## Timing protocol

Measure preparation in a fresh process or after an explicit reset that releases
all prepared group state. Report preparation separately from candidate
enumeration, Hamiltonian-cache construction, iterative solution and whole-process
elapsed time. A discarded warmup precedes timed repetitions; the CSV records
every repetition and the summary reports its median and range.

For the 1728-site application, the paired PRESTO package builds the frozen v4
and candidate v5 with the same compiler flags, linked libraries, input decks,
thread configuration, full Hamiltonian-cache mode and physical initial vector.
Each execution constructs and certifies its own group tables. This measures the
benefit for a complete single calculation, including its preparation cost.
PRESTO qualification is recorded together with the exact source and executable
hashes when its result archive is returned.

The general orbit, transversal and stabilizer terminology follows the
[GAP reference on permutation groups](https://docs.gap-system.org/doc/ref/chap43.html).
The probe-based exact comparison and ED2's word/character checks are implemented
directly in `source/lex_symmetry.f90`.
