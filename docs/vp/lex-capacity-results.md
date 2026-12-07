# Recorded large lex symmetry construction

This page records campaign `31700`. The later final campaign `31702`,
including interacting eigensolves through $L=52$, is documented separately
in [recorded large interacting eigensolves](lex-scaleup-results.md).

A final PRESTO campaign on 7 December 2026 completed certified lex basis
construction and cached Hamiltonian action for periodic cubic spin-half
systems through $L=32$, or $N=32,768$ sites. The retained sector has exactly
three spin reversals, total momentum zero, and the trivial representation
of the full cubic point group $O_h$, including inversion. The largest
reduced dimension is $D=3,800,113$.

This campaign exercises the generic production symmetry, basis and cache
routines at the
[PR #64 development revision](https://github.com/ueda1984/ED2/tree/e50f13767778321644d02a63782eb6d5d1ab4ed5).
The cubic geometry and three-subset counting formulas belong to the test
fixture and its independent checks. They are not assumptions added to
production basis construction. Availability in a tagged release must be
checked separately.

The archived run is `lex-capacity-node384-31700.jpmjpr1911.tar.gz`.
Its [machine-readable evidence record](data/lex-capacity-node384-20261207.json)
contains the archive digest, source and output hashes, exact measurements,
and review scope. These are readbacks of an existing execution, not new
large runs performed during documentation review.

## Completed numerical scope

The runner and PBS wrapper both report `PASS`. The completed work consists
of 25 small generic gates, the LP64 BLAS/LAPACK contract check, and separate
basis and Hamiltonian-action processes at each of six sizes. The small
gates cover mixed local spins, nontransitive actions, complex characters,
a noncommuting finite group and a counterexample to colex anchoring.
Their archived outputs were checked again with the exhaustive ordered-word
oracle. The mixed-spin complex matrix has dimension 19; all 361 entries
agree with the independent product-space projection to a maximum absolute
error of $4.58\times10^{-16}$.

For every large size, integer Burnside counting gives the dimension
independently of native basis generation. A second affine fixed-point
implementation reproduced all six counts during this review. Every run
retains 33 sampled representatives and normalization factors; all 396
samples from the twelve processes were checked again. The native driver
also checks the complete rank array for range and strict ordering, and all
normalization factors for finiteness and positivity. The recorded basis
hashes agree between the separate basis-only and Hamiltonian-action runs.

For $H=\sum_{\langle i,j\rangle}\mathbf S_i\cdot\mathbf S_j$, the fully
polarized state and its uniform three-spin-lowering descendant have energy
$3N/4$. In the normalized symmetry basis this descendant has coefficients
proportional to `1/list_r`. The driver evaluates the full residual of this
known eigenvector; the largest recorded relative residual is
$1.27\times10^{-15}$. This verifies a particular Hamiltonian action, not
that the state's energy is the sector's minimum.

The archive explicitly records **`solver_status = NOT_RUN`**. No eigensolver,
wavefunction checkpoint or observable calculation is included in these
six large cases. The separate
[signed-int32 endpoint campaign](single-node-capacity.md#native-spin-model-solve-at-the-index-endpoint)
uses a different, diagonal model and must not be combined with these
symmetry results into a claim of an interacting eigensolve at the index
endpoint.

## Observed sizes and resource use

| $L$ | Sites $N$ | Reduced dimension $D$ | CSR records $E$ | Basis time (s) | Cache time (s) | Hx-process peak RSS (GiB) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 4,096 | 63,157 | 1,199,261 | 0.271 | 0.108 | 0.193 |
| 18 | 5,832 | 125,803 | 2,389,265 | 0.536 | 0.392 | 0.370 |
| 20 | 8,000 | 233,784 | 4,440,574 | 1.034 | 0.626 | 0.679 |
| 24 | 13,824 | 686,971 | 13,050,263 | 3.544 | 2.866 | 1.967 |
| 28 | 21,952 | 1,715,886 | 32,598,472 | 10.363 | 22.597 | 4.901 |
| 32 | 32,768 | 3,800,113 | 72,197,249 | 28.075 | 50.429 | 10.854 |

Basis time includes symmetry setup and enumeration in the basis-only
process. Cache time and peak RSS come from the distinct Hx process, which
rebuilds its basis before constructing the cache. The columns therefore
must not be added to reconstruct a single process's total runtime.

At $L=32$, the raw three-spin-reversal space has
$\binom{32,768}{3}=5,863,525,154,816$ states. The retained lex symmetry
tables occupy 8,605,927,320 bytes (8.015 GiB), and the certified group has
1,572,864 elements. The generic two-pass builder visits 536,821,761
anchored candidates per pass. This reaches beyond the old default resource
ceilings; it does not eliminate the growing cost of the current permutation
tables. See [configurable lex limits](../development/lex-resource-limits.md)
for the unchanged default limits and explicit opt-in controls.

The native logs report an actual team of 96 OpenMP threads in all twelve
large cases. The recorded host has two 48-core Intel Xeon Platinum 9242
sockets and four NUMA nodes. GNU Fortran 8.5.0 used `-O2 -fopenmp`; the
runner set spread/core affinity, disabled dynamic teams and requested
single-thread BLAS. The runner declares 320 GiB and permits 239 GiB of
modeled array payload. The saved PBS profile requests one exclusive host,
96 CPUs and `mem=320gb`; a scheduler grant receipt was not retained, and
no finite cgroup memory limit was reported. Peak RSS is the individual
child process's Linux `wait4` high-water value.

## What the measurements establish

All 23 recorded source and harness files match their archived SHA-256
values and the cited Git revision byte for byte; eight are production
Fortran modules. Executable hashes and linked-library paths are recorded,
but the executable bytes and exact library hashes are not retained.

Large binary basis and Hx outputs were hashed and then removed before
archiving. Their saved digests establish the runner's recorded comparison,
but a reader cannot recompute those digests from this archive. The saved
samples can be checked independently; they do not establish an independent
comparison of every large basis row or every Hx output entry.

The Hx diagnostic medians range from 0.0481 ms to 4.9238 ms per application.
However, **all 18 timing blocks are shorter than the runner's 0.2 s
criterion**. This is one capacity campaign, without independent repeated
runs or a thread-count series. Its timings document observed execution;
they are not qualified publication performance statistics or evidence of
OpenMP speedup. The later [scaleup results](lex-scaleup-results.md) use their
own final archive, solver checks and longer Hx blocks; those measurements
are not substituted into this earlier campaign's observations.
