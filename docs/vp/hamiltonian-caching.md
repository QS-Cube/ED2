# Hamiltonian construction and caching

ED2 can generate Hamiltonian rows on demand, cache a prefix of the
rows, or store the entire projected Hamiltonian. The performance of
these choices depends on both the one-time construction work and the
subsequent applications of the operator. The
[performance and memory guide](../user-guide/performance-and-memory.md)
gives the exact input controls and prerequisites. This page defines
comparisons and illustrates the storage accounting; it does not
report a new timing benchmark.

## Separate the optimization mechanisms

| Mechanism | Changes | Measurement |
| --- | --- | --- |
| Coefficient-certified capacity | Allocated padded width for automatic MNTE | Width and bytes avoided; row-generation time |
| Ordered complex CSR | Cache representation and traversal | Record count, construction time, action time |
| Release padded arrays | Long-lived storage after packing | Construction peak and solver-phase memory |
| Direct two-pass CSR | Exact allocation without a full padded matrix; generates each row twice | Cache-build time, row generations, batch payload |
| Direct spool CSR | Generates each row once; bounded scratch stream | Cache-build time, file payload, I/O and memory |
| Bounded occupation lookup | Repeated integer occupation queries during cached row generation | Matched build time and exact record comparison |
| Parallel first touch | Initial placement of final spool CSR pages | Initialization, build time, later action time and affinity |
| Parallel padded packing | Copies disjoint ordered row spans | Packing time and subsequent action time |
| Full-cache empty-loop elimination | Avoids dispatch of an empty uncached OpenMP loop | Matched fixed-count action time |

These mechanisms do not change the physical model. The capacity-enabled
development source includes default-on occupation lookup, spool first
touch and parallel padded packing, each independently switchable.
They do not enable a top-level cache representation. For the exact
revision and controls see [single-node capacity](../development/near-int32-capacity.md).
Earlier timing results may predate these accelerators.

## Principal storage comparison

Let $D$ be the reduced dimension, $D_c$ the number of cached rows,
$W$ the padded row width (including the diagonal record), $E$ the
number of retained ordered CSR records, and $B$ the actual direct
batch size. For the current int32-target, complex128-coefficient,
int64-row-pointer representation define

$$
A=20WD,\quad R=8(D+1),\quad C=R+20E,\quad S=20WB .
$$

All quantities are in bytes. Explicit zeros and repeated targets are
included in $E$. With full caching the principal arrays have these
payloads:

| Path | Construction upper bound | Retained arrays | Row generations | Scratch file |
| --- | ---: | ---: | ---: | ---: |
| Padded | $A$ | $A$ | $D$ | 0 |
| Padded + retained CSR | $A+C$ | $A+C$ | $D$ | 0 |
| Padded then release | $A+C$ | $C$ | $D$ | 0 |
| Direct two-pass | $C+S$ | $C$ | $2D$ | 0 |
| Direct spool | $\max(R+2S,C)$ | $C$ | $D$ | $20E$ |

The partial padded cache has principal payload $20WD_c$.
These formulas exclude row-count arrays, bounded occupation scratch,
basis/model arrays, solver arrays, compiler temporaries, thread
stacks and I/O/runtime buffers. They are not whole-process RSS or
the complete capacity planner. Use the
[large-run planner](../user-guide/performance-and-memory.md#planning-a-large-single-node-calculation)
for modeled phase budgets and reserve additional memory.

### Worked storage example

The [spool development notes](../development/direct-complex-csr-spool.md)
record an earlier $L=8$, four-flip, full-$O_h$ example with
$D=125,820$, $E=3,126,102$, explicit $W=25$, and $B=4096$.
Using those counts, the principal padded payload is 62,910,000 bytes
and the final CSR payload is 63,528,608 bytes. The staging payload
is 2,048,000 bytes. The following table recomputes the array payloads
for that input; it is not a new allocation measurement.

| Path | Construction upper bound (MiB) | Retained (MiB) | Scratch file (MiB) |
| --- | ---: | ---: | ---: |
| Padded | 59.996 | 59.996 | 0 |
| Padded + retained CSR | 120.581 | 120.581 | 0 |
| Padded then release | 120.581 | 60.586 | 0 |
| Direct two-pass | 62.539 | 60.586 | 0 |
| Direct spool | 60.586 | 60.586 | 59.626 |

One MiB is $2^{20}$ bytes. With the selected small row capacity and
high record occupancy, the final CSR is slightly larger than the
padded coefficient/target arrays. In general, CSR is smaller than
those arrays only if $8(D+1)+20E<20WD$. The benefits of
direct construction and the benefits of compression are different.
The example does not establish which method is faster.

For details on the independent width optimization see
[coefficient-certified capacity](../development/coefficient-certified-cache-cap-main.md).
For construction algorithms see
[direct two-pass CSR](../development/direct-complex-csr-two-pass.md)
and [direct spool](../development/direct-complex-csr-spool.md).

## Compare one-time preparation and repeated action

For thread-count comparisons, see [OpenMP scaling](openmp-scaling.md)
for controlled placement, workload sizes and timing policy.

For two cache choices A and B in a fixed problem, use an illustrative
cost model with construction costs $c_A,c_B$ and measured mean action
times $a_A,a_B$:

$$
T_A(K)=c_A+Ka_A,\qquad T_B(K)=c_B+Ka_B.
$$

If B has a higher construction cost but a lower action cost,
the crossover is $K_*=(c_B-c_A)/(a_A-a_B)$. In this case B is
faster in the model only for $K>K_*$. If the denominator is zero
or negative, a larger positive construction cost cannot be recovered
by repeated actions in this model. Do not interpret the formula
as a measured or universal break-even point. Action cost may vary
over time, the actual solver can do different numbers of actions,
and other solver phases and output costs are not represented.
Report fixed-count measurements and complete solves separately.

Direct two-pass and direct spool produce the same ordered CSR
representation and share the H*x kernel. Spool replaces one
generation pass with stream writes/reads and packing; it need
not be faster. Different initial page placement can affect
later action timings even when every stored bit matches.
Record actual OpenMP teams, affinity, memory policy and
scratch filesystem. A RAM-backed scratch file consumes memory,
and a disk-backed file can populate the OS page cache.

For the default-on accelerators, isolate each control by toggling
only that setting in a matched build and workload. Occupation
lookup is relevant to cached row construction; spool first touch
only to spool; parallel packing only to padded-to-CSR conversion.
The empty-loop elimination is an implementation revision
comparison, not a runtime flag. It applies to the fully cached
padded and CSR actions; a partial cache still needs the uncached
operator loop. See [cached action qualification](../development/cached-hamiltonian-hotpaths.md).

## Regenerate the historical wk_dim study

The [current and archived wk_dim studies](wk_dim_scaling.md) use Example 9:
a periodic $10^3$ spin-half isotropic nearest-neighbour model,
three flipped spins, zero momentum and even coordinate reflection
parities, with $D=23,719$. Preserve this physical input when
regenerating its cache-coverage comparison. The supplied input
uses MNTE=19 (width 20); do not replace the archived input
silently with an optimized row capacity.

The following is a proposed coverage grid for the historical
padded/on-demand path, using floor-rounded row counts:

| Target fraction | wk_dim input | Cached rows | Principal padded bytes |
| --- | ---: | ---: | ---: |
| 0 | 0 | 0 | 0 |
| 1/8 | 2964 | 2964 | 1,185,600 |
| 1/4 | 5929 | 5929 | 2,371,600 |
| 1/2 | 11859 | 11859 | 4,743,600 |
| 3/4 | 17789 | 17789 | 7,115,600 |
| 1 | -1 | 23719 | 9,487,600 |

This grid is a measurement design, not measured runtime data.
Verify the actual cached rows from the executable. Use the same
physical input, representative convention, solver and tolerance
for every row. Keep coefficient-bound and all CSR-selection flags
off for the historical padded-coverage comparison, and record
the effective construction-accelerator settings. Disable
observables only for a solver-scope comparison and state that
scope. Use fresh output directories and fresh solves.

At full coverage, add a separate representation/construction
comparison with the same width. The following table assumes
the corresponding development controls are supported:

| Path | ED2_CSR_COMPLEX_CACHE | ED2_CSR_RELEASE_PADDED_CACHE | ED2_CSR_DIRECT_BUILD | ED2_CSR_DIRECT_METHOD |
| --- | ---: | ---: | ---: | --- |
| Padded | 0 | 0 | 0 | Unused |
| Padded + CSR | 1 | 0 | 0 | Unused |
| Padded then release | 1 | 1 | 0 | Unused |
| Direct two-pass | 1 | 1 | 1 | two_pass |
| Direct spool | 1 | 1 | 1 | spool |

For these five rows set wk_dim=-1. For direct methods record
ED2_CSR_DIRECT_BATCH_ROWS and the actual row width. Do not
request CSR for partial caching. Compare automatic nominal
versus coefficient-certified width separately using MNTE=-1;
a nonnegative explicit MNTE is not overridden by the coefficient
bound. A controlled model-specific width study must establish
a safe bound or report an explicit rejection. Do not apply
the cubic few-flip bound to arbitrary spin models.

### Measurement and validation gates

For each valid pair, capture:

- Actual basis dimension/convention, cache controls, cached rows,
  width, retained records, row-generation count, scratch payload.
- Construction time and, where separately instrumented, allocation,
  physical generation, packing, stream I/O and initialization.
- Fixed-count H*x timing and output verification; if a steady-state
  window is claimed, its predeclared rule and complete raw blocks.
- Actual solver action count, solver and total time, direct residuals,
  and the measured process memory definition.
- Full source and executable identities, actual thread placement,
  individual runs, eligibility and aggregation as specified in
  [evaluation and reproducibility](benchmark-methodology.md).

Require exact ordered record agreement for construction methods
with the same representation and build when the regression promises
it. For partial/on-demand versus fully cached paths, or arithmetic
policies that permit reassociation, use the appropriate independently
validated numerical tolerance. Compare genuinely complex test
vectors, energies and relevant observables, not only total runtime.
The development regression drivers include
`tests/cpc_csr_direct_build_regression.py` and
`tests/cpc_cache_hotpath_regression.py`. Consult the exact source
revision and CI results; test existence is not a test pass.

The archived figure is unchanged. Job 31789 supplies a qualified current-source wk_dim plot and five-path comparison; see [the measured results](wk_dim_scaling.md#current-source-benchmark-presto-job-31789). Any further
construction comparison, and any PRESTO-specific speedup require
the audited run-level evidence and plotting provenance described
in the performance methodology. Do not combine measurements
of older source snapshots with new storage calculations as if
they came from a single executable.
