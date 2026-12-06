# Integer kinds and large basis labels

ED2 separates the label of a raw spin configuration from its position in a
symmetry-reduced vector. Raw counts and labels can exceed `2^31-1` while the
reduced matrix remains suitable for an ordinary LP64 BLAS/LAPACK library.
The kind choices are centralized in `source/ed2_kinds.f90`.

| Role | Kind | Examples |
| --- | --- | --- |
| Raw basis counts and coordinates | `basis_int = int64` | counting tables, raw dimension, `list_s`, rank/unrank residuals, sorting keys |
| Compact array and site indices | `index_int = int32` | reduced `THS`, site permutations, cache targets, sort order, chunk descriptors |
| BLAS/LAPACK integer arguments | `blas_int = int32` | vector lengths, leading dimensions, work arrays, `INFO` |

The implementation still uses default `INTEGER` for small local counters and
literals, so the supported build requires a 32-bit default integer model.
`configure` checks that requirement, and `ed2_kinds` also checks it at compile
time for direct compiler invocations. Do not use `-i8`,
`-fdefault-integer-8`, or global integer-promotion equivalents. Large basis
labels do not require those options.

GNU documents that `-fdefault-integer-8` changes default integers and integer
constants, but leaves explicitly kind-qualified integers unchanged. Intel
documents separate LP64 and ILP64 interfaces and the need to match the linked
library to the argument kinds. Suppressing a compiler's argument-mismatch
diagnostic does not establish that agreement.

- [GNU Fortran dialect options](https://gcc.gnu.org/onlinedocs/gfortran/Fortran-Dialect-Options.html)
- [Intel oneMKL LP64 and ILP64 interfaces](https://www.intel.com/content/www/us/en/docs/onemkl/developer-guide-linux/2023-0/using-the-ilp64-interface-vs-lp64-interface.html)

## Counts, labels and reduced dimensions

`raw_basis_dimension()` returns the int64 count from the initialized counting
table. Every basis allocator derives its raw dimension from that table;
`THS` is the reduced dimension assigned after construction. The legacy,
streaming colex, and lex builders all retain int64 representative labels.
Raw/candidate ordinals and chunk endpoints are also evaluated in int64.

Reduced counts, offsets and buffer capacities are checked before conversion
to an index. The int32 convenience overload of `representative_SQ` remains
available for small callers, but rejects an unrepresentable result with a
request to use an int64 rank output. Production Hamiltonian and observable
code uses the int64 output directly.

The count recurrence computes only the required columns through `NODmax`.
For a sliding window it subtracts the outgoing term before adding the new
one, checking the addition for int64 overflow. This avoids overflowing an
intermediate sum when the resulting count fits. It also avoids calculating
the unused `NODmax+1` sector, which can overflow even when the requested
sector fits. A required counting-table value beyond int64 remains an
explicit error; this is not an arbitrary-precision counting implementation.

## Library and allocation boundaries

The LP64 interfaces remain explicit. Solver integer work arrays and library
arguments use their declared kind. The two matrix-copy sites copy columns
with `ZCOPY`, avoiding a flattened `dim*NOK` or `n*n` length that can overflow
before the call. Projected/dense workspace bounds are checked before their
integer products are formed.

Cache row widths and CSR extents are calculated in int64 and checked before
conversion. CSR entry totals still have a 32-bit row-pointer limit. Memory
accounting requests `SIZE(...,kind=int64)` directly, rather than converting
an already-overflowed default-integer result.

Representative labels now take eight bytes per reduced state, compared with
four previously. The normalization still takes eight bytes. Site maps retain
four-byte entries, so their existing group-table memory budgets remain valid.
The separate constraints on memory, symmetry group size, number of chunks,
reduced dimensions and LAPACK workspace sizes still apply. An int64 label
does not make an otherwise infeasible enumeration or eigensolve affordable.

## Checkpoint compatibility

New checkpoints use `ED2_WAVEFUNCTION_BASIS_V2`. The native sequential
unformatted layout retains six metadata records followed by the vector:

| Record | Payload | Integer width |
| --- | --- | --- |
| 1 | 32-character tag, 16-character convention, version | version int32; 52 bytes total |
| 2 | site count, lower/upper occupation limits, reduced dimension | int32 |
| 3 | six periods and six sector indices | int32 |
| 4 | local caps and double-precision spins | caps int32 |
| 5 | six site permutations including padding site zero | int32 |
| 6 | ordered representative labels and double-precision norms | labels int64 in V2; int32 in V1 |
| 7 | complex double-precision vector | no integers |

The reader accepts V1 by reading its labels into an int32 temporary and
widening them before comparison with the current int64 labels. It never
narrows the current labels to make an old file appear compatible. Both the
tag and version must agree. Existing convention, sector, spin, generator,
rank and normalization checks remain active.

Untagged historical colex vectors remain accepted under the existing policy.
Lex vectors require metadata embedded in their own file. New code can read
matching old files; old executables cannot read new V2 files. Preserve the
original checkpoint when migrating. Native byte order and compiler/runtime
record conventions remain relevant; this is not a portable archival format.

## Reproducing the integer validation

With GNU Fortran available:

```bash
python3 -B tests/integer_kinds/validate_rank64.py \
  --fc gfortran --out /tmp/ed2-ranks --threads 2 --large --large-length 16
python3 -B tests/integer_kinds/checkpoint_roundtrip.py \
  --fc gfortran --out /tmp/ed2-checkpoints
python3 -B tests/integer_kinds/validate_cache_bounds.py \
  --fc gfortran --out /tmp/ed2-cache-bounds
```

The compact rank gate checks selected coordinates against independent
Python integer combinadics, including boundaries at `2^31`, `2^32`, `2^53`
and `2^62`. It includes `C(67,29) = 7886597962249166160` and
`C(66,33) = 7219428434016265740`, and tests explicit rejection when counts
or reduced indices do not fit. GNU runs enable bounds and integer-overflow
checks. The script selects corresponding Intel flags when invoked with
`--fc ifx`; the other two scripts accept `--flags` for compiler-specific
checking options.

The gate also tests fixed sectors C(887,8) and C(16175,5), the latter at
99.9728% of INT64_MAX, and rejects C(16176,5). Exact-limit tests use 63
spin-half sites or 21 spin-7/2 sites, with occupation windows excluding
only the vacuum or only the fully occupied state. Their raw dimension is
exactly 2^63-1. The test compares all relevant count-table entries with
independent Python polynomial convolution, rank/unrank with mixed-radix
integers, and both colex and lex representatives/transporters/weights
with explicit two-swap group enumeration. It includes dense sampling of
the last 65 labels, repeated keys, sorted lookup and the ordered colex
prefilter's 256 near-limit sampling positions. Full windows containing
2^63 states must reject with the production overflow diagnostic.
Identity lex and two-swap lex/stream basis construction must reject
oversized reduced dimensions or chunk counts before allocation of a
prohibitively large basis. This deliberately does not attempt a full
eigensolve or exhaustive near-limit enumeration.

The optional cubic test constructs the actual lex basis for three spin flips,
zero momentum, and the trivial full cubic point-group sector:

| Cubic length | Raw dimension | Reduced dimension | Largest retained raw label |
| --- | ---: | ---: | ---: |
| 14 | 3,439,743,944 | 29,089 | 1,141,730,812 |
| 16 | 11,444,858,880 | 63,157 | 3,451,974,661 |

Both reduced dimensions match an independent Burnside calculation using
affine signed-axis actions. The Burnside oracle is itself checked against
all 1,296 transformations of the length-three lattice. The length-16 test
crosses the int32 boundary in retained labels as well as the raw dimension;
it does not allocate a vector of raw dimension. These are correctness
fixtures, not PRESTO timing measurements or a large-system eigensolver claim.

GNU 14 local validation also passed the existing 80-fixture lex/colex suite,
including 55 projected-Hamiltonian/eigensystem checks, and the 63-execution
ordered-word audit. New tests exercise V1/V2 checkpoint migration and cache
capacity failures. Source snapshots, compiler commands, logs and JSON audits
are recorded by the rank suite. GNU 13/14 and Intel ifx workflows run the new
integer tests alongside their existing physical and LP64 ABI gates.
