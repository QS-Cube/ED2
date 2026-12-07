# Performance: dependence of runtime on `wk_dim`

`wk_dim` controls the **number of representative-state Hamiltonian rows
cached**, rather than the number of individual matrix elements. A negative
value requests all rows in the selected space; zero requests on-demand
construction; a positive value caches up to that many rows. See
[Hamiltonian caching, performance, and memory](../user-guide/performance-and-memory.md)
for the current implementation and optional CSR controls.

For a new timing study, follow the [performance evaluation and reproducibility](benchmark-methodology.md)
protocol and the [current cache comparison design](hamiltonian-caching.md#regenerate-the-historical-wk_dim-study).
The current-source benchmark below supersedes the historical timing figure for quantitative comparisons. The original figure is retained separately.

## Physical model

The historical experiment uses the isotropic antiferromagnetic Heisenberg
model from [Example 9](../examples/cubic_sp_HB.md):

$$
H=\sum_{\langle r,r'\rangle}\mathbf S_r\cdot\mathbf S_{r'}
$$

on a periodic $10\times10\times10$ lattice of spin-$1/2$ sites. The
calculation fixes three down spins, zero momentum, and even reflection
parities. Thus $S^z=1000/2-3=497$. The unreduced fixed-magnetization
space has

$$
\binom{1000}{3}=166{,}167{,}000
$$

states, and the selected symmetry representation has $D=23{,}719$ states.
These are dimensions of the specified few-magnon sector, not of the full
$2^{1000}$ product space. The archived timing study disabled local
magnetization and correlation output.

## Transition capacity and memory

Three well-separated magnons each have six possible hops, giving at most
18 off-diagonal hopping records, plus a diagonal record. `MNTE` is an
allocation capacity: padded arrays allocate `MNTE+1` slots per cached row.
The shipped input uses the conservative value `MNTE=19`; the printed
`Optimal MNTE = 19` diagnostic counts occupied records **including** the
diagonal. It does not mean that `MNTE` controls the Lanczos-vector count.

For the current LP64 implementation, the main padded coefficient/location
arrays use approximately

$$
(16+4)\,\mathrm{wk\_dim}\,(\mathrm{MNTE}+1)\ \text{bytes},
$$

plus row counts and other program allocations. This array payload is not
peak process RSS. Changing to CSR, retaining or releasing padded arrays,
and using direct two-pass construction changes which allocations coexist.
Record the complete cache configuration for any comparison.

## What caching avoids

Without caching, a Hamiltonian action regenerates transition coefficients
and maps destination configurations into the selected representative-state
basis. Cached rows reuse those results. The cost of a cached action scales
with the occupied records traversed, while uncached rows also incur row
construction and symmetry lookup. Construction cost, row occupancy,
symmetry-group size, the number of Hamiltonian actions, and memory bandwidth
all affect the total runtime.

Increasing `wk_dim` can therefore reduce repeated construction work, but
it also increases memory use and setup time. There is no general speedup
factor determined by `wk_dim` alone. For low-iteration calculations or a
different model, the balance can change.

## Current-source benchmark (PRESTO job 31789)

The periodic 1000-site fixture above was measured at development commit
[`138162edc`](https://github.com/ueda1984/ED2/commit/138162edcf22b88eb997201a97bd1e86f2555327).
The certified lex representative convention and the trivial character of the
8000-element translation/reflection group were used. Independent Burnside
counting reproduces the dimension 23,719. The benchmark wrapper calls the
frozen production routines. All ten configurations used conventional Lanczos
(`ALG=1`, `minitr=160`, `itrint=5`, `maxitr=10000`,
`lnc_ene_conv=1.0d-14`), without checkpoints or observables.
All 30 trials completed 165 steps and passed the residual gate of
$10^{-6}J$; the maximum recorded residual was $1.6390\times10^{-9}J$.

Measurements used PRESTO node02 (Intel Xeon Platinum 9242, two 48-core
sockets, four NUMA nodes), GNU Fortran 8.5.0 with `-O2 -fopenmp`,
eight actual OpenMP workers, core places and spread binding, and one
OpenBLAS worker. Three matched repetitions used seeds 202613, 202614
and 202615, with alternate/rotated execution order. Each trial's fixed-vector
$Hx$ statistic is the median of three timed block means; all 90 blocks
exceeded the 0.2-s minimum. Across trials, medians and observed ranges
are reported, not confidence intervals.

| Cached rows | Coverage (%) | Hx (ms) | Core time (s) | Peak RSS (MiB) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 129.384 | 42.925 | 18.37 |
| 2964 | 12.5 | 114.275 | 38.199 | 19.53 |
| 5929 | 25 | 98.073 | 32.625 | 20.59 |
| 11859 | 50 | 65.431 | 21.930 | 22.90 |
| 17789 | 75 | 32.919 | 11.150 | 25.10 |
| 23719 | 100 | 0.107425 | 0.254407 | 27.13 |

![Current-source cache coverage: core and Hx timings, RSS and cache payload](wkdim_31789_coverage.svg){ width="500" }

The median paired speedup of full padded caching over on-demand construction
is **1204.41** for one Hamiltonian action (observed range 1193.48–1207.92)
and **169.01** for core time (168.20–169.09). Core time starts at benchmark
wrapper entry and ends after eigenvalue output, excluding subsequent checks
and separate action timings. It is not entire child elapsed time. The ratio
of median peak child RSS is 1.477; the principal full padded arrays occupy
9.05 MiB, already part of process memory. These are comparisons within one
source revision, not speedups over an earlier version or strong scaling.
The conventional-Lanczos action count of 331 is derived from the source
(forward recurrence, replay and two diagnostics), not a measured counter.

The intermediate timing medians differ by at most 1.52% from the empirical
interpolation between the two measured endpoints,
$T_{Hx}(f)\simeq(1-f)T_{Hx}(0)+fT_{Hx}(1)$,
where $f$ is the actual cached-row fraction. This is consistent with the
dominant cost of on-demand row construction for this fixture, not a universal
cost law.

### Full-cache representations

| Method | Cache build (ms) | Core (ms) | Hx (µs) | Peak RSS (MiB) |
| --- | ---: | ---: | ---: | ---: |
| Padded | 90.30 | 254.41 | 107.43 | 27.13 |
| Padded + CSR | 91.32 | 252.94 | 102.36 | 35.93 |
| Pack and release padded | 91.28 | 251.81 | 102.75 | 33.09 |
| Direct two-pass | 186.99 | 348.28 | 102.07 | 27.19 |
| Direct spool | 111.41 | 273.90 | 102.24 | 27.19 |

![Full-cache comparison: phase timings, Hx and memory or scratch payload](wkdim_31789_full_cache.svg){ width="650" }

All five full-cache paths passed three trials each. At this dimension,
CSR action times are slightly lower, but construction costs and temporary
allocations matter. The direct methods avoid simultaneous large padded and
CSR allocations; this small fixture does not establish a general memory
or performance advantage. Scratch-file payload is not additional RSS.

### Evidence and reproducibility

The independent archive audit rehashed 397 source members, 510 trial
files and two executables. All saved basis files agreed byte for byte;
the largest difference between retained complex Hx outputs was
$4.8121\times10^{-13}J$. The energy span was $4.5475\times10^{-13}J$.
Final eigenvectors were not retained, so the residual is a recorded native
check, not independently recomputed from archived eigenvectors.

Download the [30 trial rows](data/wkdim-31789-trials.csv),
[90 timed blocks](data/wkdim-31789-hx-blocks.csv),
[paired summary](data/wkdim-31789-summary.csv), and
[provenance and checksums](data/wkdim-31789-validation.json).
The two SVG files are the same reviewed manuscript graphics.
From the repository root, recheck the retained tables and figure hashes:

```bash
python3 scripts/evidence/check_wkdim_31789.py
```

This check recomputes the statistics, not the native eigensolves or the
raw archive audit. Earlier jobs 31776 and 31782 used `minitr=5` and
each failed five residual checks; they are not pooled with job 31789.
The separate pilot 31788 passed nine trials with the corrected setting.
The measured source identity remains fixed even as documentation evolves.

## Archived figure and evidence limits

![wk_dim scaling](wk_dim_scaling.svg){ width="650" }

The original accompanying description reported approximately a 17-fold
runtime reduction and an eightfold memory increase over the range shown.
These are historical descriptions of this figure, not measurements made
on the current `main` build or universal performance guarantees.

The repository contains the figure, but does not provide a complete raw
run table with the exact source commit, compiler and flags, processor,
thread affinity, memory measurement definition, and repeat statistics.
Consequently this figure cannot yet serve as a fully reproducible benchmark
or as quantitative evidence for a new performance claim. Use the qualified current-source results above for quantitative publication claims instead.

## Reproducing a new comparison

Use the same generated physical input and solver tolerance for each cache
setting. Set `CAL_LM=0` and `CAL_CF=0` if reproducing the historical scope.
Record at least:

1. Source commit, input checksums, compiler and flags, BLAS/LAPACK backend.
2. Hardware, OpenMP and BLAS thread counts, CPU affinity, and concurrent load.
3. `wk_dim`, `MNTE`, all `ED2_*` cache flags, and actual projected dimension.
4. Setup time, Hamiltonian-action or iteration count, total time, and peak RSS
   with the measurement tool specified.
5. Eigenvalues, a direct residual, repeat count, and the individual raw runs.

Run the 1000-site example only after assessing the available resources.
A smaller model is appropriate for checking the workflow first. For a model
without conserved total $S^z$, a limited `NOD` window is a projected
approximation and must be checked for convergence independently of caching.
