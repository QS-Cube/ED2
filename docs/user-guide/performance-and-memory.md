# Hamiltonian caching, performance, and memory

This guide describes general caching features integrated into the
official [QS-Cube/ED2](https://github.com/QS-Cube/ED2) `main` branch
via [PR #1](https://github.com/QS-Cube/ED2/pull/1) on 19 November 2026.
The four original cache-selection options are **disabled by default**.
Construction accelerators added later have their own defaults in the table
below. Tagged releases, previously
built executables, and deployed documentation may lag upstream `main`;
check the executable's source commit before enabling an option.

These cache options preserve the Hamiltonian action of the corresponding
physical row generator. They do not validate the input model or correct an
invalid symmetry projection.
Top-level cache modes require explicit opt-in and a suitable verification
run. A valid spatial
symmetry must commute with the entire Hamiltonian, including all
oriented DM couplings and fields.

## Symmetry-basis preparation (development branch)

The generic basis optimization retains the six input permutation slots and the
existing ordered-word enumeration, colexicographic representative convention,
normalization and first-minimizing-word convention. It does not introduce a
cubic-specific symmetry interface. It includes:

- inverse-generator rejection of nonrepresentative candidates;
- streaming enumeration of bounded occupations with ordered chunk assembly;
- maximum-image screening and prefix lower bounds for exact pruning of
  ordered symmetry words;
- a bounded prefix-word bitset index for inputs with weak site-order bounds.

The current development implementation uses these controls independently of
Hamiltonian cache settings:

| Environment variable | Default | Choices / purpose |
| --- | --- | --- |
| `ED2_BASIS_PREFILTER` | `1` | `0` disables inverse-image screening |
| `ED2_BASIS_ENGINE` | `stream` | `legacy` selects the earlier allocator |
| `ED2_BASIS_KERNEL` | `screened` | `reference`, `screened`, `ordered`, `powers` |
| `ED2_SYMMETRY_ENGINE` | `auto` | `reference`, `pruned`, `indexed`, `auto` |
| `ED2_BASIS_CHUNK` | automatic | Positive integer override for streaming chunk size |

The `reference` symmetry engine retains the previous v2 word-search kernel;
it does not independently switch off the streaming allocator or prefilter.
For exact word pruning, the declared generator periods must close and each
permutation must fix padding site zero. Automatic dispatch bounds prefix-index
storage at 64 MiB and the prefix length at 4096 words, and falls back when the
index is unsuitable. The selected strategy is printed as
`ED2_SYMMETRY_STRATEGY`. The performance heuristic is not an assertion that
one strategy is fastest for all inputs.

The bounded-composition counts, raw basis dimension, and representative
labels use explicit 64-bit integers. The reduced dimension (`THS`), site maps,
cache targets, and BLAS/LAPACK interface retain 32-bit LP64 indices. A raw
dimension above `2^31-1` is supported when the counting tables fit int64 and
the reduced basis and library operations fit their checked limits. Basis
labels use eight bytes per retained state; site-permutation tables retain
their four-byte entries. Memory, group-table budgets, chunk-count limits,
and computational cost still constrain feasible inputs. See
[integer kinds and large basis labels](../development/integer-kinds.md).

For a GNU Fortran regression of representative ranks, occupation lists,
normalization and symmetry-word indices against independent enumeration, run:

```bash
python3 tests/audit_basis_symmetry.py --fc gfortran
```

The test covers mixed local capacities, zero-capacity sites, complex phases,
empty sectors, noncommuting cubic generators, relabelled sites, parallel
execution and repeated setup. Numerical agreement does not by itself certify
that user-supplied symmetry operations preserve a particular Hamiltonian.

## Certified lexicographic representatives (development)

The development source adds `ED2_REPRESENTATIVE=lex`. This selects ascending
lexicographic representatives, certifies the permutation group and character,
and uses point stabilizers plus anchored candidate enumeration. The default
`ED2_REPRESENTATIVE=colex` preserves the existing v3 coordinates.

The same six permutation files describe either mode. The lex certificate
supports transitive and nontransitive actions, mixed occupation caps, number
intervals and arbitrary site labels. Input words cover the group uniformly,
and characters and local caps are checked during preparation. Group setup
and table memory are printed along with the candidate count.

Choose the mode by measuring complete basis and application time for the
intended input. New wavefunction files bind each vector to its exact basis;
colex and lex vectors are related by a permutation and character phases.
See [the algorithm, validation and checkpoint format](../development/certified-lex-basis.md)
for the precise convention and resource bounds.

The v5 lex implementation reduces repeated work while constructing the group
tables. `ED2_LEX_SETUP_SECONDS` reports this preparation time; include it when
comparing complete calculations. See the [exact setup optimization and its
v4 comparison](../development/exact-lex-setup-v5.md) for the implementation and
validation procedure.

For larger groups, the optional `ED2_LEX_MAX_WORDS`,
`ED2_LEX_MAX_STABILIZER` and `ED2_LEX_MAX_TABLE_BYTES` settings expose the
existing resource ceilings while preserving their defaults. Symmetry setup
and the later cache, solver and restart guards include the resident lex
tables in `ED2_MEMORY_LIMIT_BYTES`. See the [limits and memory accounting](../development/lex-resource-limits.md)
and the [batched PRESTO validation](../development/lex-capacity-presto.md).

## Check the basic run first

Start from a known working input deck:

```bash
git rev-parse HEAD
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
./source/QS3ED2 < input.dat > baseline.log
```

Keep the input files, executable commit, compiler, compilation
flags, BLAS/LAPACK backend, OpenMP/BLAS thread counts, and computed
energies/observables. Test an optimized mode on a **new output
directory**, not over the baseline result. A run that exits normally
is not itself proof that a requested symmetry sector is physical.

### `wk_dim` and `MNTE`

These are **Fortran NAMELIST input parameters**, not environment
variables:

| Setting | Meaning | Caution |
| --- | --- | --- |
| `wk_dim=-1` | Cache the entire projected Hamiltonian | May require considerable memory |
| `wk_dim=0` or a smaller positive integer | Cache no rows or only the specified initial rows, and calculate the remainder on demand | CSR options requiring a full cache are incompatible |
| `MNTE=-1` | Automatically choose the historical conservative row capacity | Often overallocates when most transition coefficients vanish |
| `MNTE>=0` | Explicit number of non-diagonal transition slots per row | Too small can terminate with `MNTE is too small` |

The exact projected dimension depends on the occupation window and
the chosen symmetry sector. The number of sites by itself is **not**
the dimension of the cached matrix.

## Generic optional cache controls

The [single-node capacity guide](../development/near-int32-capacity.md)
describes `ED2_BASIS_BUILD=two_pass`, chunked V3 checkpoints and the generic
memory planner. They apply independently of particle count and geometry.

The following environment variables describe this development source.
The batch-size and scratch-storage options were added after the original
cache controls. Check the source revision used to build an executable;
do not assume an older tagged release includes every option below.

| Environment variable | Effect | Conditions and tradeoff |
| --- | --- | --- |
| `ED2_CACHE_COEFF_BOUND=1` | Certifies a conservative row-capacity bound from nonzero field/exchange coefficients **before** allocation | Applies when `MNTE<0`; does **not** override explicit `MNTE`. No compression if all channels are present |
| `ED2_CSR_COMPLEX_CACHE=1` | Keeps every occupied cached matrix record in ordered complex CSR form | Requires the full projected matrix cached. Original padded arrays remain allocated unless separately released |
| `ED2_CSR_RELEASE_PADDED_CACHE=1` | Releases the original padded arrays **after** successful CSR construction | Requires complex CSR. Reduces long-lived cache payload; the old arrays cannot be read by external clients afterwards. Does **not** reduce the initial construction peak |
| `ED2_CSR_DIRECT_BUILD=1` | Builds exact ordered complex CSR directly in **two physical row-generation passes**, using bounded staging batches rather than a complete padded matrix | Requires both CSR and release flags, and a full cache. Uses less simultaneous cache-array payload but computes each row twice; may be slower during initialization |
| `ED2_CSR_DIRECT_BATCH_ROWS` | Sets the maximum staging batch size, integer 1 through 65536 (default 64) | Applies only with direct build. Larger batches can improve setup scaling but increase temporary memory; actual rows are capped at the reduced dimension |
| `ED2_CSR_DIRECT_METHOD` | Selects `two_pass` (default) or `spool` | Read only with direct build. `spool` generates each physical row once and temporarily writes its records to an unnamed scratch file; final CSR arrays and H*x are unchanged. Requires scratch capacity and adds sequential I/O |
| `ED2_CACHE_OCCUPATIONS` | Defaults to `1`; `0` retains repeated occupation counts | Used only when rows are cached. Bounded integer lookup falls back to counting for sparse/tiny/oversized cases or allocation failure; no floating-point or record-order change |
| `ED2_CSR_SPOOL_FIRST_TOUCH` | Defaults to `1`; `0` restores serial first writes | Read only for direct spool construction. A static parallel initialization of final CSR storage improves initial placement on the measured PRESTO node; actual NUMA placement depends on runtime and OS |
| `ED2_CSR_PARALLEL_PACK` | Defaults to `1`; `0` restores serial packing | Read only for padded-to-CSR conversion. Parallel copies preserve the order within every row; they do not allocate another full CSR array |

These three construction accelerators do not enable any top-level cache
mode by themselves. All existing cache-selection defaults remain unchanged.
The bounded occupation scratch is at most 64 KiB per worker and 8 MiB per
team. The spool-scatter prototype is not a production path.

The four Boolean flags are omitted/zero by default. In the iterative cache path
(`ALG=1` or `ALG=2`), invalid values or incompatible prerequisites are rejected.
The dense solver (`ALG=3`) does not use or validate these cache options.
An unrelated or misspelled environment-variable name is not checked. The batch
setting is read only when direct construction is active. The default is kept
at 64 for memory compatibility with general inputs. With row capacity
`W=MNTE+1` (or the automatically selected width) and reduced dimension `D`,
the additional staging payload is `20*W*min(D,batch_rows)` bytes.
For a memory-qualified run, try `ED2_CSR_DIRECT_BATCH_ROWS=4096`; do not
assume that this value fits every model.

The optional `spool` method trades the second physical row-generation pass
for a sequential scratch-file write and read. It uses two bounded staging
buffers during generation, releases both, then allocates exact-sized final
CSR arrays. Its cache-array bound is `max(8*(D+1)+2*S, C)`, where
`S=20*W*min(D,batch_rows)` and `C=8*(D+1)+20*entries`.
Scratch-file payload is `20*entries` bytes. These bounds exclude runtime
I/O buffers, filesystem page cache, and allocator overhead; a RAM-backed
temporary filesystem also consumes memory. See
[single-generation CSR and scratch storage](../development/direct-complex-csr-spool.md)
before selecting this method. No automatic fallback or performance claim
is implied by enabling it.

For memory-constrained, fully cached generic models, an example is:

```bash
export ED2_CACHE_COEFF_BOUND=1
export ED2_CSR_COMPLEX_CACHE=1
export ED2_CSR_RELEASE_PADDED_CACHE=1
export ED2_CSR_DIRECT_BUILD=1
./source/QS3ED2 < input.dat > direct-csr.log
```

For minimum one-time setup latency, **do not assume two-pass
construction is faster**. First compare the original cache and
ordinary CSR with the same model, solver tolerances and threads.
For a partially cached run, leave all CSR options off and use the
original on-the-fly operator path.

## What the memory numbers mean

With automatic `MNTE`, the historical padded row capacity is

```text
width = 1 + 2*NO_one + 8*NO_two
```

This is a capacity bound on *possible transition records*, not the
number of physically nonzero matrix elements. The coefficient-based
bound reduces the row allocation using the physical row generator's existing
coefficient condition `abs(c)>1e-15`. It retains the same coefficients and
transition order. This is not a claim that every nonzero real-number coupling
is retained: the physical generator already has that absolute cutoff.

The compressed CSR form stores a one-based row pointer array plus
ordered target indices and complex coefficients. Stored zero
coefficients are retained: CSR conversion **does not add a drop tolerance**
or reorder the Hamiltonian action.

In the current explicit-kind source, row pointers and entry positions are
64-bit, while target columns and reduced vector lengths remain 32-bit.
CSR payload is `8*(THS+1)+20*entries` bytes with 128-bit complex coefficients.
This removes the earlier int32 entry-total ceiling without requiring an
ILP64 library; checked allocation and vector-size limits still apply. See
[integer kinds and allocation limits](../development/integer-kinds.md#library-and-allocation-boundaries)
and the [cubic capacity preflight](../development/presto-capacity.md).

Direct two-pass CSR prints a marker like

```text
Hamiltonian action: csr-direct-build passes=2, max_staging_bytes=..., peak_cache_payload_upper_bytes=...
```

This upper bound applies only to **simultaneously allocated
Hamiltonian-cache arrays**. It is **not** the maximum process resident
set size (RSS), and excludes basis arrays, OpenMP data, solver
workspaces, BLAS buffers and allocator overhead.

In the historical int32-offset validation, an alternating spin-1/2 / spin-1 chain with ten sites
(projected dimension 7,776), a representative local check of
XYZ/complex-DM Hamiltonians found:

| Cache construction | Cache-array payload estimate |
| --- | ---: |
| Coefficient-bounded padded plus CSR (simultaneous) | 12,731,908 bytes |
| Direct two-pass CSR with a 64-row staging batch | 3,940,228 bytes |

The current int64 row-pointer array adds 31,108 bytes to each of these
CSR-containing payloads; this arithmetic adjustment is not a new RSS measurement.

These are **native allocation-accounting results for a specific
model**, not a claim of a percentage reduction in process peak RSS or
general runtime improvement. Different exchange terms and projected
dimensions yield different results.

## Numerical validation policy

ED2's tested **`-O2 -fopenmp`** profiles preserve all complex
`H|\psi\rangle` output bits between ordinary cached and CSR
representations for the validated real and complex DM examples.
Under **`-Ofast`**, compiler floating-point reassociation can
produce last-bit differences between padded and CSR multiplication
even with identical mathematical terms. The correctness criterion is
then an explicitly stated numerical tolerance, **not** unconditional
bitwise reproducibility. The direct CSR and CSR-release variants
are tested separately to ensure no terms were omitted.

Reproducibility tests maintained in the upstream repository include:

```bash
make check
# Time permitting, on a machine suitable for the large cubic ex9:
make check-long
```

`make check-long` includes **ex9, a large three-magnon cubic
workload**. On ordinary CI machines, the project runs the lighter
historical ex1–ex8 cases independently; do not describe the complete
`make check-long` suite as a short smoke test.

For scientific work, inspect the printed eigensolver residual norms and
independently verify representative cases, then compare
independent small-system spectra, including nonzero DM models.
The repository's native tests check **two independent complex
input vectors and the complete output bit patterns**, plus
dense Hamiltonians assembled by a separate ED2 routine for small systems.
That cross-path agreement is useful, but both paths share model conventions;
an independent spin-matrix construction is also needed to validate those
conventions.

## Which option should I select?

| Scenario | Initial choice |
| --- | --- |
| Small ED example / first-time user | Historical defaults, `wk_dim=-1`, `MNTE=-1` |
| Fixed U(1)-conserving XXZ sector | Select only compatible symmetries; try `ED2_CACHE_COEFF_BOUND=1` |
| Large real or complex DM full-cache run with many repeated H actions | Test complex CSR against the same baseline |
| Long-lived CSR storage is too large | Consider padded release if external code does not access `wk_ele`/`wk_loc` |
| **Initial Hamiltonian-cache allocation** causes memory pressure | Consider direct two-pass CSR; account for the extra row-generation pass |
| Full cache cannot be allocated at all | Use partial `wk_dim` and the ordinary on-demand Hamiltonian action; direct CSR is ineligible |

The separate [lattice and model tips](../examples/optimization-tips.md)
cover physical symmetries and examples, without promoting
unmerged cubic-specific kernels to stable public features.
