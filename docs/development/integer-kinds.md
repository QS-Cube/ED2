# Integer kinds and large basis labels

ED2 separates the label of a raw spin configuration from its position in a
symmetry-reduced vector. Raw counts and labels can exceed `2^31-1` while the
reduced matrix remains suitable for an ordinary LP64 BLAS/LAPACK library.
The kind choices are centralized in `source/ed2_kinds.f90`.

| Role | Kind | Examples |
| --- | --- | --- |
| Raw basis counts and coordinates | `basis_int = int64` | counting tables, raw dimension, `list_s`, rank/unrank residuals, sorting keys |
| CSR storage offsets and byte counts | `offset_int = int64` | row pointers, retained-entry positions, allocation extents, cache payload accounting |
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

Cache row widths are calculated in int64 before checked narrowing. The
`THS+1` row-pointer array length remains int64 and is not narrowed to a
reduced-state index. CSR row-pointer **values**,
retained-entry positions, and value-array allocation extents remain int64
throughout construction and multiplication. Both the padded-to-CSR path and
the direct two-pass path support entry totals above `2^31-1`; target column
numbers and vector dimensions remain int32. This does not require ILP64 BLAS.

`checked_offset_add` and `checked_offset_product` reject negative operands
and int64 overflow before evaluating the requested arithmetic. Construction
checks each one-based terminal pointer and the CSR payload before allocating
the value arrays. The terminal pointer reserves one beyond the last entry;
the byte-count limit can be tighter than this offset limit. The row-pointer
array accepts `THS=2^31-1` with an int64 extent of `2^31`. The arithmetic
validation establishes representability without requiring that allocation.
Separately, the [recorded PRESTO node384 campaign](../vp/single-node-capacity.md#recorded-node384-capacity-campaign)
physically exercised that row-pointer extent and a conventional-Lanczos solve
for the simple diagonal model `H=-S_1^z` at its recorded source revision. It
does not qualify an arbitrary interacting model, checkpoint or observable at
the same dimension. Memory accounting requests
`SIZE(...,kind=offset_int)` directly, avoiding an overflowing default-integer
intermediate. Array allocation may still fail when physical resources are
insufficient.

With 128-bit complex coefficients, the CSR payload is
`8*(THS+1) + 20*entries` bytes: eight bytes per row pointer, four per column
number, and sixteen per coefficient. Relative to the earlier int32-offset
layout, only the row-pointer array grows, by `4*(THS+1)` bytes. Record order,
stored zeros, duplicate target records, and complex accumulation order are
preserved. Checkpoints contain no CSR arrays; the bounded V3 checkpoint
format described below is independent of CSR storage. External clients that directly inspect `ham2vec::csr_rowptr` must
recompile against its int64 declaration.

Representative labels now take eight bytes per reduced state, compared with
four previously. The normalization still takes eight bytes. Site maps retain
four-byte entries, so their existing group-table memory budgets remain valid.
The separate constraints on memory, symmetry group size, number of chunks,
reduced dimensions and LAPACK workspace sizes still apply. An int64 label
does not make an otherwise infeasible enumeration or eigensolve affordable.

## Checkpoint compatibility

`ED2_CHECKPOINT_FORMAT=auto` (the default) writes V2 for dimensions up to
65,536 and bounded-record V3 for larger dimensions. `v2` and `v3` explicitly
select a writer. The reader detects the format from each file, independently
of the writer option. The V2 native sequential unformatted layout is:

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
matching old files; old executables cannot read newer formats they do not
implement. Preserve the
original checkpoint when migrating. Native byte order and compiler/runtime
record conventions remain relevant; this is not a portable archival format.

### Bounded V3 records

V3 uses the tag `ED2_WAVEFUNCTION_BASIS_V3`, version 3, and the same first
five metadata layouts as V2. Record 6 stores an int32 chunk capacity in
`1..65536`. Each following representative chunk contains two int64 inclusive
endpoints, then the chunk's int64 ranks and real64 norms. Each vector chunk
contains the same two int64 endpoints and complex128 coefficients. A final
32-character `ED2_WAVEFUNCTION_END_V3` record marks completion. Chunk endpoints
and loop arithmetic are int64, including when the final index is `INT32_MAX`.

The rank/norm verification buffer is at most 1 MiB, independent of `D`.
The input spin/permutation metadata has its own model-dependent storage.
No full saved-rank/norm duplicate is allocated on the V3 path. The production
reader validates chunk order, current basis identity, finite values, exact
record lengths and the completion marker. A separate stream pass checks
native four- or eight-byte record markers, continuation chains, exact payload
lengths and the file endpoint before ordinary sequential input resumes.
The scan uses scalar markers and a 32-byte tag; it skips payload using checked
int64 file positions and takes work proportional to the number of native
subrecords. It never depends on a file position after an intentional I/O
error. Native byte order and the compiler's sequential format still apply;
this is not a portable archival encoding. GNU and Intel runtime tests cover
the standard native layout; GNU also exercises eight-byte markers and
continuation subrecords.
The V1/V2 compatibility paths retain their whole-record temporary behavior.
Use V3 for a large restart where those extra arrays would exceed RAM.

This is an I/O and verification-memory change, not a file-size reduction.
One coefficient file still contains approximately `32*D` payload bytes
(ranks/norms and coefficients), and the separate basis file contains another
`16*D`. Multiple saved vectors each carry their own basis identity.

For the generic capacity planner, bounded basis option, actual allocation
guards and PRESTO qualification, see [near-int32 capacity](near-int32-capacity.md).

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

The cache gate includes 45 native executions: 26 valid cases and 19
deliberate rejections. Its checked arithmetic is compared with Python
arbitrary-precision results. Five fixtures run the production CSR `H*x`
kernel on just six allocated records with shifted Fortran lower bounds,
crossing `2^31` and `2^32` and reaching a terminal pointer of `2^63-1`.
They include an empty row, duplicate targets, an explicit zero and exact
complex results. This verifies large-offset addressing without allocating
billions of records; it is not a large-memory performance or allocation test.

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
