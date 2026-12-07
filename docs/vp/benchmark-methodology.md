# Performance evaluation and reproducibility

ED2's performance depends on the retained physical space, symmetry group,
Hamiltonian representation, eigensolver, and machine. This page defines the
comparison procedure for the performance studies. It does not report a new
measured speedup or imply that every development option is available in a
tagged release.

For parameter selection and resource estimates, start with the
[performance and memory guide](../user-guide/performance-and-memory.md).
For numerical correctness and physical equivalence, consult
[theory and algorithms](../theory/algorithms.md).

## Scope of the performance studies

| Study | Quantity to vary | Principal reported quantities |
| --- | --- | --- |
| [Basis construction](basis-construction.md) | Representative convention, exact search and builder | Raw and reduced dimensions, candidate count, group preparation, basis enumeration, peak memory |
| [Hamiltonian construction](hamiltonian-caching.md) | Padded/CSR, row-capacity bound, direct construction | Row capacity, retained records, physical row generations, cache-build time, peak memory, scratch payload |
| Hamiltonian action | Cache coverage/layout and thread count | Fixed-count action time, time per action, records visited, numerical agreement |
| [OpenMP scaling](openmp-scaling.md) | Actual thread count on one node | Absolute times, speedup, parallel efficiency, resource placement |
| End-to-end eigensolve | Solver or implementation revision | Solver time, actual Hamiltonian actions, final residuals, total time, peak memory |
| [Single-node capacity](single-node-capacity.md) | Reduced dimension, record count, memory budget | Completed stages, integer/array bounds, measured RSS and scheduler allocation |
| Independent software comparison | Implementation under equivalent model and resource constraints | Matched physical space and target accuracy, phase-specific and end-to-end times |

The [caching study](wk_dim_scaling.md) reports the qualified job-31789 benchmark and retains the original
figure and its evidence limitations. The [basis setup notes](../development/exact-lex-setup-v5.md),
[cache action notes](../development/cached-hamiltonian-hotpaths.md), and
[capacity qualification](../development/near-int32-capacity.md) describe
implementation-specific tests. A correctness regression, a microbenchmark,
and a fully qualified physical eigensolve answer different questions.

## Define comparable workloads

Record the complete Hamiltonian, local spins and caps, occupation window,
boundary conditions, spatial permutations and characters, solver request
and accuracy criterion. Keep the physical problem fixed within an
optimization comparison. If the representative convention changes,
verify the permutation-and-phase map or independent physical equivalence;
do not compare raw wavefunction coordinates without transforming them.

Report both the raw retained product-space dimension and the actual
projected dimension $D$. For different symmetry reductions of the
same model, report each group and character, its $D$, and the applicable
comparison of physical states. Such reductions generally produce
different matrix dimensions and may select different eigenspaces.
Their timings are not fixed-workload thread-scaling results. Equal
ground energies alone are insufficient to prove sector equivalence.

Few-magnon spin-half examples are useful because large site counts are
possible. They do not imply equally large feasible unrestricted spin
spaces or a general speedup for arbitrary spin models.

## Phase timing and work counts

Use monotonic elapsed wall-clock time. Define every timer's boundaries,
including whether setup, allocation, synchronization, I/O and diagnostics
are included. Prefer non-overlapping top-level phases:

| Phase | Scope |
| --- | --- |
| Input/model setup | Read and prepare the model and initial count tables, as defined in the instrumented build |
| Basis preparation | Group preparation, representative enumeration and final rank/norm assembly |
| Hamiltonian preparation | Row generation, cache allocation, packing or scratch streaming |
| Solver | Recurrence, orthogonalization, projected eigensolve, reconstruction and final diagnostics |
| Outputs and observables | Requested physical quantities and checkpoint/output I/O |
| End-to-end | Entire timed invocation, including any other overhead |

Group preparation and enumeration are subphases of basis preparation;
Hamiltonian action is normally a subphase of solver time. Do not sum
a nested timer with its parent. If some stages are not instrumented,
mark them as unmeasured rather than assigning them zero time.
Report any difference between the end-to-end timer and the sum of
measured non-overlapping stages.

For each iterative solver record the actual number of Hamiltonian
applications. ED2's printed Lanczos step counter is not that count.
Conventional Lanczos can replay the recurrence to reconstruct its
eigenvector, and thick restart retains vectors across restart cycles.
Use an explicitly instrumented action count, with the inclusion of
reconstruction and diagnostics stated. If no counter is available,
label the reported iteration count as such. A setup row-generation
count is also not an action count.

### Fixed-count action benchmarks

Use a specified input vector or a specified deterministic vector sequence,
the same coordinate convention and a verified output. State how buffers
are allocated/initialized, whether first-touch and warm-up work is
inside the timed region, and how many actions are timed.

For $K$ actions over a measured block of duration $T_K$, the mean
time per action in that block is $T_K/K$. It includes whatever
transients and overhead the defined block includes. For a fully
cached ordered CSR with $E$ stored records, the nominal record
traversal rate is $KE/T_K$. Do not call this a measured memory
bandwidth: the repeated-vector traffic, cache reuse, indexing,
and other operations are not represented by record payload alone.

Report an initial/fixed-count block separately from a steady-state
window. Define warm-up length, window length and the stationarity
criterion before inspecting speedups. Keep the same admissibility
rule on both sides of an A/B comparison, preserve all raw blocks,
and state how many paired windows meet the rule. A fixed-count block
that includes startup is valid evidence for that workload, not
automatically a steady-state rate.

For short kernels, time a sufficiently long batch relative to
timer resolution and launch/synchronization noise. Report the
batch size and elapsed time, not just a ratio of very small
individual samples. If no stable window is obtained, report the
fixed-count measurement or the limitation without asserting
steady-state scaling.

## Speedup, scaling and repeat statistics

For a fixed model, coordinate basis, workload and execution policy,
define strong-scaling speedup and efficiency using a one-thread
baseline:

$$
S(p)=\frac{T(1)}{T(p)},\qquad \eta(p)=\frac{S(p)}{p}.
$$

If the one-thread case cannot be completed, explicitly name a
reference thread count $p_0$ and use $T(p_0)/T(p)$ and
$S_{p_0}(p)/(p/p_0)$ instead. Do not relabel this as one-thread
scaling. Keep thread placement, BLAS threading, clock policy and
memory initialization consistent or describe the differences.
Requested OpenMP threads are not necessarily the effective team size.
A change of model size or symmetry sector is a size/algorithm study,
not strong scaling.

Use paired, preferably alternated or counterbalanced A/B runs on
the same allocated node when measuring an implementation change.
Record execution order, warm-ups, repetitions and all individual
measurements. For positive timings in valid pairs define
$s_i=T_{A,i}/T_{B,i}$. Report the median paired speedup, the number
of valid pairs and a stated spread (for example the observed range
or interquartile range, with its quantile convention). A ratio of
separately computed medians is a different statistic and must
be labeled accordingly. Report absolute timings and repeat counts
with speedup plots.

Numerical and execution eligibility is established before aggregation:
retain missing, failed, timed-out and rejected trials with their
reasons. Do not replace them with zero time or silently exclude slow
but otherwise valid trials. For very small repeated samples, avoid
interpreting the observed spread as a confidence interval.
Comparing different builds, different floating-point policies, or
different physical workloads requires separate labels.

## Memory and capacity

Report major array payload estimates separately from measured memory.
Name the RSS collection method (for example a per-process high-water
mark) and the measured process/phase scope. A sampled peak is not
necessarily the true high-water mark; neither is a complete scheduler
or filesystem-cache memory measurement. Account for auxiliary memory,
thread stacks and scratch storage, especially for spool construction.

A raw int64 count, a compact int32 endpoint arithmetic test, an
allocated CSR kernel with int64 offsets and a completed physical
eigensolve establish different capabilities. Report actual completed
sizes, record counts, tests and resource limits. Do not turn an
analytic estimate, planned maximum, expected rejection, or synthetic
operator test into a claim of a physical eigenproblem at that size.

The [large-run capacity planning guide](../user-guide/performance-and-memory.md)
and [single-node capacity notes](../development/near-int32-capacity.md)
describe the array accounting and qualification procedure.

## Cross-software comparison

Before comparing ED2 with another solver, establish matching
Hamiltonian conventions (including oriented DM terms, if used),
local spins, boundary conditions, occupation space, character/sector
and requested eigenpairs. Verify the projected dimensions or
document why different exact formulations are physically equivalent.
Compare energies, residuals evaluated on a consistent energy scale,
and appropriate observables or subspaces. Explicitly distinguish
operator-only throughput from a complete eigenpair calculation.

Use the same host, CPU allocation and actual thread counts where
possible. State compiler flags, library versions, cache/storage
choices, precision, setup reuse and measurement boundaries for each
implementation. Different algorithms can legitimately do different
numbers of actions; report both work counts and wall time. If one
code cannot realize a matched sector, disclose that limitation
rather than assigning a speedup for an unmatched calculation.
A comparison of one fixed workload does not rank software for every
model or hardware configuration.

## Evidence required with a published figure

Keep a machine-readable run table, original logs and the aggregation
and plotting procedure together. The following is a suggested
metadata contract, not an existing ED2 file format:

| Category | Required information |
| --- | --- |
| Source identity | Full repository/commit, local patch or source archive hash, executable hash, compiler and flags, linked libraries |
| Physical input | Input and model-file checksums, spin/caps, occupation sector, generators/character, representative convention, raw and reduced dimensions |
| Runtime | Host/CPU, scheduler allocation, actual affinity and thread teams, BLAS threads, cache controls, memory and scratch configuration |
| Measurement | Case/trial/pair identifiers, execution order, timer scopes, phase durations, action counts, warm-up/window policy, RSS definition |
| Validation | Exit status, finite results, expected dimensions, reference agreement, residuals and specified tolerances, audit outcome and rejection reasons |
| Summary | Eligible counts, absolute timings and spread, speedup definition, plotting script and raw-data identifier |

Where a timing claim depends on a baseline source, archive both
source identities. A later documentation or source commit does not
retroactively update measured results. Keep CPC manuscript figures
and the online tables traceable to the same audited dataset rather
than transcribing independent versions of the numbers.

The [release qualification](../reference/release-qualification.md)
and [citation and versioning](../reference/citation-versioning.md)
pages describe the distinct software-release and citation requirements.
