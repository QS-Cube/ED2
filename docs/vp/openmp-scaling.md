# Shared-memory OpenMP scaling

ED2 uses OpenMP for shared-memory calculations on one node. The
parallel efficiency depends on the physical space and the actual
projected workload, not the number of lattice sites alone. A larger
symmetry group can decrease total time while reducing the work
available to each thread. This is a benefit of symmetry reduction,
not necessarily an improvement in strong-scaling efficiency.

This page describes scaling experiment design, analytical workload sizes,
and separately qualified historical whole-process and fixed-CSR timings. Use the
[performance methodology](benchmark-methodology.md) for numerical
eligibility, timing definitions and repeat statistics.

## Parallel regions and serial work

The capacity-enabled development implementation has the following
parallel structure. Check the source revision of the executable.

| Phase | Parallel structure and possible limiting work |
| --- | --- |
| Certified lex group preparation | Serial group/character checks and table construction; not a threaded enumeration benchmark |
| Basis enumeration and assembly | OpenMP candidate partitions/chunks; dynamic scheduling in the streamed retained and two-pass partition paths; some small searches run serially |
| Hamiltonian row generation | OpenMP over rows of a cache batch; batch size and varying row complexity affect available work |
| CSR construction | Parallel row generation and disjoint packing; prefix sums, allocation and spool stream I/O include serial work |
| Fully cached H*x | Static OpenMP row partition; no row-generation work, no second empty uncached loop |
| Partially cached/on-demand H*x | Separate cached and physical-row loops; representative search and transition generation remain |
| Iterative eigensolve | OpenMP vector loops, BLAS/LAPACK operations, recurrence and projected eigensolve; the library has its own threading policy |
| Observable calculation and outputs | Operator-specific OpenMP loops and reductions; serial output is not included in an action-only test |

See [basis construction](basis-construction.md),
[Hamiltonian caching](hamiltonian-caching.md), and
[theory and algorithms](../theory/algorithms.md) for the algorithms.
Measure group setup, enumeration, cache preparation, fixed-count
Hamiltonian action and the complete solve separately. Nested
timers must not be summed twice.

In a fully cached action, each row is accumulated in its original
record order. Rows may differ substantially in record count.
With a static schedule, a useful diagnostic is the number of rows
and the sum of their retained record counts assigned to each worker.
For thread $j$ with assigned row set $I_j$ and row record counts $e_i$,
define $E_j=\sum_{i\in I_j}e_i$. The ratio
$\max_j E_j/(E/p)$, where $E=\sum_i e_i$, measures one aspect of
record imbalance when $E>0$ and the effective team size is $p$.
It is not a measured time imbalance: irregular vector accesses,
memory placement and synchronization also contribute. Use actual
worker assignments rather than assuming a particular distribution
of remainder rows by every OpenMP implementation.

## Define a strong-scaling workload

Hold the physical inputs, representative convention, projected
dimension, cache representation, row width, basis builder, direct
batch size, solver settings, source revision and instrumentation
fixed while varying only the effective OpenMP team size. Use the
same machine and reserved CPU allocation. Verify results against
the same accuracy criteria at every thread count.

A suggested thread grid for a reserved 96-core node is
1, 2, 4, 8, 16, 24, 32, 48, 64 and 96. Check the actual topology;
96 is an example allocation, not a universal optimum. The
96-thread point should not be run on a smaller CPU allocation.
Do not compare simultaneous independent jobs sharing a node with
exclusive-node runs as if the execution conditions were identical.

For strong scaling, report wall times, $S(p)=T(1)/T(p)$ and
$\eta(p)=S(p)/p$. If a one-thread run is too expensive or fails,
preserve that outcome and explicitly select a different reference
$p_0$ as described in the methodology. Do not invent a one-thread
time from an extrapolation. Comparing different lattice sizes,
symmetry groups, cache paths or work counts is a separate study.

### Useful problem sizes for scaling

For the periodic simple-cubic spin-half model at fixed four
spin flips, zero momentum and the trivial full-octahedral
character, exact Burnside dimensions are as follows.

| L | Sites | Raw dimension | Translation dimension | Full O_h dimension | Mean rows/worker at 96 threads (full O_h) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 216 | 88,201,170 | 408,526 | 10,605 | 110.5 |
| 8 | 512 | 2,829,877,120 | 5,527,564 | 125,820 | 1,310.6 |
| 10 | 1,000 | 41,417,124,750 | 41,417,998 | 901,044 | 9,385.9 |
| 12 | 1,728 | 370,215,608,400 | 214,246,668 | 4,572,618 | 47,631.4 |

These are analytical dimensions. The final column is $D/96$,
not a measured worker load. The six- and eight-site linear
sizes provide small/medium diagnostic workloads; increasing
the size can make parallel work more representative of a
bandwidth-limited solve. The larger rows are candidate experiments,
not claims of completed native calculations. In particular
$L=12$ has 856,980,575 anchored four-flip candidates per
lex enumeration pass before the final representative test,
so basis preparation may be expensive even with a modest
projected dimension. A two-pass basis builder repeats enumeration.

Reproduce the translation/full-O_h counts from the repository root:

```bash
python3 tests/large_capacity/preflight.py \
  --case 6:4 --case 8:4 --case 10:4 --case 12:4 \
  --vectors 4 --out scaling-dimensions.json
```

The tool computes exact counts and theoretical storage bounds,
not solver time. Check group certificate limits, actual row width,
record counts, memory budget and a timed pilot before submitting a
larger run. A few-flip workload at many sites does not represent the
cost of the unrestricted spin Hilbert space. For general models,
obtain the actual reduced dimension and work estimates independently.
See [single-node capacity](../development/near-int32-capacity.md)
and the [memory planner](../user-guide/performance-and-memory.md).

### Separate symmetry reduction from thread scaling

For the $L=12$ three-flip example, the trivial translation,
translation-plus-coordinate-reflection and full-octahedral
sectors have dimensions 496,809, 68,061 and 12,010 respectively.
At 96 threads the corresponding mean row counts are about
5,175, 709 and 125. A valid stronger symmetry may reduce
time even when its smaller row count gives lower efficiency.
Compare all sectors' physical target states, preparation
costs and dimensions. Plot separate strong-scaling series
within each sector rather than calling cross-sector ratios
thread speedups.

## Runtime configuration and placement

For an initial controlled threaded run, request one hardware
thread per physical core where possible, bind workers within
the assigned CPU set, disable dynamic team-size changes and
use a single BLAS worker. Example shell settings for a
compatible OpenMP runtime:

```bash
export OMP_NUM_THREADS=32
export OMP_DYNAMIC=FALSE
export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
```

These settings do not reserve CPUs or guarantee placement.
Inspect the scheduler/cgroup CPU set, actual OpenMP teams,
physical core and socket topology, and linked BLAS backend.
Use the backend's supported control to ensure the desired
BLAS policy. A sequential BLAS library is an alternative
when isolating ED2's OpenMP scaling. The same environment
variables need not have identical effects on every backend;
see [validated backends](../reference/backend-validation.md).

On multisocket nodes, compare a controlled compact placement
with a spread placement if investigating NUMA. Hold other
parameters fixed and label each placement separately.
Choose a deterministic baseline policy for the main scaling
plot; do not select the fastest policy separately at each
thread count after seeing results without disclosing it.
Record actual affinity, memory policy and first-touch behavior.

OpenMP diagnostics such as OMP_DISPLAY_ENV and, when supported,
OMP_DISPLAY_AFFINITY are useful during a separate verification
run. Requested team sizes and environment display are not
evidence of the actual team at every relevant kernel. Use
a verified team/placement diagnostic or consistent
instrumentation in the executable; exclude intrusive
diagnostic output from timed kernels.

Cache allocation and initialization can determine NUMA
placement. The capacity-enabled development build uses
parallel spool first touch and parallel padded-to-CSR packing
by default, but neither guarantees local accesses during
H*x. Rebuilding the cache at each thread count and using a
cache initialized under a fixed thread policy are different
experimental designs. State which is used; do not interpret
measurements with uncontrolled first-touch history as a
pure thread-count effect.

## Small-kernel and large-kernel measurement

Use a monotonic timer for a block of explicitly counted
Hamiltonian applications. The workload must use separate
input/output arrays in accordance with the native operator
interface. Specify whether the input vector is reused or
changed; the two can have different memory locality. If a
sequence propagates or normalizes the vector, define that
sequence, its numerical checks and whether those operations
are timed. Do not repeatedly apply an unscaled H without
checking finite values.

Measure enough work to resolve short kernels above timer
and OpenMP dispatch noise. Retain the duration and count
of every block, including early blocks, and apply the
same predeclared steady-state selection rule to all compared
configurations. A longer fixed-count block may reduce
measurement noise but is not automatically a steady-state
benchmark. A run without an admissible stable window can
still provide a clearly labeled fixed-count result.

For the full cached CSR path with $E$ records and $K$ timed
actions in duration $T_K$, report the traversal rate

$$
r=\frac{KE}{T_K}.
$$

With the current 20-byte coefficient/target records, $20r$
is a nominal record-payload rate, not measured DRAM bandwidth.
Row pointers, indirect input-vector loads, output stores,
cache reuse, memory-controller behavior and write allocation
affect actual traffic. Use hardware counters with a documented
collection method if attributing saturation to bandwidth.
Do not equate a flat speedup curve with proof of NUMA or
bandwidth saturation.

For interpretation only, an idealized fixed-work model can
be written as

$$
T(p)=T_s+T_w/p+T_o(p),
$$

where $T_s$ is serial work, $T_w$ parallelizable work at one
thread and $T_o(p)$ collects overhead or departures from
ideal scaling. With no overhead, Amdahl's formula gives
$S(p)=1/(f+(1-f)/p)$ for serial fraction $f$.
The model is not a fit to ED2 timings. Memory/cache effects
can make actual speedup sublinear, nonmonotonic or
occasionally superlinear. Do not infer a literal serial
fraction from one noisy or superlinear timing point.

## Recommended figure set and acceptance

| Panel | Fixed workload and reported quantities |
| --- | --- |
| A. H*x strong scaling | At least one small diagnostic and one larger memory-qualified problem, each with absolute time/action and speedup versus threads |
| B. Parallel efficiency | Same measured series and baseline as A, with effective teams and repeat spread |
| C. Basis/cache/solver | Separate phase times at selected thread counts; include serial group preparation and actual H*x counts |
| D. Complete application | Total wall time, requested outputs, valid trial counts and residuals |
| E. Symmetry reduction | Different valid group sizes on the same physical model; separate dimensions and phase timings, not a thread-scaling curve |
| Optional NUMA diagnosis | Matched placement/first-touch comparison with measured affinity and, if available, bandwidth counters |

Use repeated runs on the same allocated node, record actual
execution order, retain the individual trials and report
absolute times along with ratios. An optimization comparison
should be paired at each thread count. A larger model is a
new workload, not another point of fixed-size scaling.
Check all reported eigenpairs and the actual solver work
count in full calculations; fixed-count H*x accuracy alone
does not qualify an end-to-end solve. Use the independent
operator and solver regression policies described in the
[cache performance page](hamiltonian-caching.md).

Preserve failures, timeouts, resource rejections and missing
points. Only audited results with exact source and executable
identities, raw blocks, environment, numerical checks and
aggregation provenance should be added as measured curves.
Do not present a planned PRESTO job, a small arithmetic
boundary check or synthetic allocated CSR test as a completed
large spin-model scaling experiment.

## Audited PRESTO v5 scaling

Job 31554 reports three timed samples in each of 30 conditions on the
1728-site (L=12), three-flip cubic fixture at R momentum, using the earlier
v5 version. The [run records](data/basis-v5-31554-runs.csv),
[summary](data/basis-v5-31552-31554-summary.csv) and
[archive review receipt](data/basis-v5-31552-31554-provenance.json)
are retained after re-audit. All 120 production records (including 30
warmups) passed. Actual teams equal requested counts; separate placement
probes passed. Each speedup is the ratio of the one-thread median and
the corresponding same-sector median, not a paired speedup.

| Threads (actual) | Translation wall (s) | Speedup | Reflection wall (s) | Speedup | Full O_h wall (s) | Speedup |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 24.2643 | 1.00 | 3.7700 | 1.00 | 1.3184 | 1.00 |
| 2 | 12.5649 | 1.93 | 2.0321 | 1.86 | 0.7223 | 1.83 |
| 4 | 6.6840 | 3.63 | 1.0743 | 3.51 | 0.4117 | 3.20 |
| 8 | 3.4798 | 6.97 | 0.5845 | 6.45 | 0.2490 | 5.29 |
| 16 | 1.9345 | 12.54 | 0.3461 | 10.89 | 0.1698 | 7.77 |
| 24 | 1.5402 | 15.75 | 0.2858 | 13.19 | 0.1515 | 8.70 |
| 32 | 1.3144 | 18.46 | 0.2525 | 14.93 | 0.1389 | 9.49 |
| 48 | 1.0483 | 23.15 | 0.2248 | 16.77 | 0.1321 | 9.98 |
| 64 | 0.9022 | 26.89 | 0.2044 | 18.45 | 0.1286 | 10.25 |
| 96 | 0.7848 | 30.92 | 0.2122 | 17.77 | 0.1380 | 9.55 |

The best observed median times among sampled points are at 96 threads
(translation; 30.92-fold), 64 (reflections; 18.45-fold) and 64 (full
O_h; 10.25-fold). At 96 threads, corresponding efficiencies
are 32.2%, 18.5%, and 9.95%. Actual team sizes were checked in every
trial; the placement probes verified distinct core places and CPUs.
The campaign uses close binding, one BLAS worker and a thread-dependent
actual enumeration chunk. See the [matched-version protocol](basis-construction.md#audited-presto-v4v5-comparison).

The smaller reduced spaces finish sooner despite lower within-sector
efficiency. Cross-sector time ratios are symmetry-reduction comparisons,
not thread speedups. Setup varies little with thread count, consistent
with serial preparation; cache preparation decreases more strongly.
These are whole-process timings, not steady-state Hx throughput.
Do not combine them with the later four-flip Hx campaign or job 31789.
The sampled optimum is not a universal optimal thread count.

## Fixed-CSR action measurements and reference stability

The four-spin-flip, zero-momentum, trivial full-octahedral cubic fixture
is distinct from the historical three-flip whole-process timings above.
Job 31802 used the frozen numerical source
`138162edcf22b88eb997201a97bd1e86f2555327`, direct-spool CSR and a
96-worker build on PRESTO node02 (two 48-core Xeon Platinum 9242
sockets, four NUMA nodes). It retained one CSR per process and varied
the actual action team; all six independent builds passed the numerical
checks. Of 60 visits, 56 qualified (five blocks per visit, duration
at least 0.25 s, maximum/minimum action time at most 1.15).
No eigensolve was timed.

| L | Reduced dimension | Retained records | Fastest eligible median in sampled grid |
| ---: | ---: | ---: | --- |
| 8 | 125820 | 3126102 | 0.300 ms (64 workers) |
| 10 | 901044 | 22456558 | 2.086 ms (96 workers) |

The one-thread visit medians for L=10 were 100.167 ms (excluded),
175.493 ms, and 185.707 ms. A conditional median one-to-96 ratio is
not a globally reproducible strong-scaling result. A post hoc
eight-thread diagnostic gave median within-build 8-to-96 ratios
2.510 (L=8) and 6.723 (L=10), three eligible pairs each; this
does not remove the between-build variation. The original 31802
archive is identified in the [confirmation provenance](data/hxbracket-31838-provenance.json);
its full raw records are retained separately, not replicated here.

### Bracketing confirmation (job 31838)

For L=10, the separate predeclared confirmation used three independent
96-worker CSR builds, with recorded proof hashes matching the three
earlier L=10 builds. It bracketed target teams 32, 64 and 96 by
one- and eight-thread visits, counterbalancing visit order.
Each visit used at least 2 s stabilization and adaptive calibration,
then five timed blocks with a one-second duration floor and the same
1.15 spread threshold. A reference pair qualifies only when both
visits pass and their time ratio is at most 1.15. Its reference is
the geometric mean of those visit medians.

| Target team | Build 1 (ms) | Build 2 (ms) | Build 3 (ms) | Median (ms) |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 6.685 | 3.920 | 4.325 | 4.325 |
| 64 | 4.153 | 2.438 | 4.166 | 4.153 |
| 96 | 1.983 | 2.112 | 6.249 | 2.112 |

All nine target visits passed. Overall, 224/225 blocks satisfy the
duration floor, 44/45 visits qualify, and 12/18 reference-target
pairs qualify. The sole excluded visit is build 2, visit 7 (eight
workers, spread 1.574 and shortest block 0.9553 s).

| Reference team | Eligible brackets | Spread of eligible reference values | Global reproducibility |
| ---: | ---: | ---: | --- |
| 1 | 7/9 | 1.1752 | FAIL |
| 8 | 5/9 | 1.0358 | FAIL |

The global gate requires all nine anchor brackets and spread at most
1.15 across their geometric means. Both fail; the smaller spread of
the incomplete eight-thread subset does not establish reproducibility.
Do not combine these campaigns into one normalized scaling curve.

### NUMA residency observation

For each build the retained largest anonymous VMA contains
109,652 pages of 4 KiB each (approximately 428 MiB).
In build 1 the recorded page counts on nodes 0–3 change from
(26623, 28160, 27136, 27733) after construction to
(109652, 0, 0, 0) after the first one-thread visit. Subsequent
visits show redistribution. The median for that one-thread visit
is 99.341 ms, versus 181.439 ms at the next one-thread visit.
Page residency can therefore change even when the CSR is retained.
These snapshots do not identify individual arrays, measure migration
costs or DRAM traffic, or establish that NUMA causes every timing
difference. They bracket the complete visit, including stabilization
and calibration. A further controlled placement experiment would
be a new protocol, not a repaired reference for either existing run.

The reviewed confirmation records are the [45 visits](data/hxbracket-31838-timings.csv),
[225 blocks](data/hxbracket-31838-timing-blocks.csv),
[18 brackets](data/hxbracket-31838-brackets.csv) and
[93 VMA observations](data/hxbracket-31838-numa-residency.csv).
The original source, archive and kit identities and limitations are
in the [provenance record](data/hxbracket-31838-provenance.json).
Recheck the retained tables with:

```bash
python3 scripts/evidence/check_hxbracket_31838.py
```

A successful checker run preserves both failed global anchor gates.
It is a table audit, not a rerun of the native benchmark.
