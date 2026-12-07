# Recorded large interacting eigensolves

The final PRESTO campaign `31702.jpmjpr1911` completed basis construction,
CSR construction and Hamiltonian action at eight sizes through $L=52$.
Conventional Lanczos and returned-vector checks also completed at
$L=16,48,50,52$. The largest case contains **140,608 sites, 69,131,728
symmetry-basis states and 1,313,483,174 CSR records**, with a measured child
peak RSS of **198.023 GiB**. The entire campaign took 17,193.4 seconds
(4 hours 46 minutes 33 seconds).

The fixture is the periodic simple-cubic spin-half nearest-neighbor
Heisenberg model with $J=1$, exactly three spin reversals, total momentum
zero and the trivial representation of the full cubic point group $O_h$,
including inversion. These are benchmark inputs. The production symmetry,
basis, cache and solver routines remain general; no three-particle formula
or cubic-lattice assumption was added to those routines.

The [machine-readable evidence record](data/lex-scaleup-node384-20261207.json)
binds the measurements to the final archive, retained source snapshots,
build information and independent review. This page extends the completed
range of the earlier [basis/Hx campaign](lex-capacity-results.md), while
preserving the separate identity and scope of each run.

The [frozen scaleup reproducer](../development/lex-scaleup-reproduction.md)
provides the unchanged Python runner and Fortran test driver, scoped historical
reference data and explicit small/large execution commands. Its small native
tests exercise the driver without repeating a multi-hour PRESTO job.

## Completed cases and memory use

The final job, wrapper and audit all report `PASS`. All required cases and
both optional sizes, $L=50$ and $52$, completed. There are no skipped or
timed-out cases in this archive.

| $L$ | Sites $N=L^3$ | Reduced dimension $D$ | CSR records | Peak RSS (GiB) | Completed stages |
| ---: | ---: | ---: | ---: | ---: | --- |
| 16 | 4,096 | 63,157 | 1,199,261 | 0.194 | Basis, CSR, Hx, solve |
| 32 | 32,768 | 3,800,113 | 72,197,249 | 10.852 | Basis, CSR, Hx |
| 36 | 46,656 | 7,672,204 | 145,765,034 | 21.923 | Basis, CSR, Hx |
| 40 | 64,000 | 14,394,479 | 273,485,859 | 41.159 | Basis, CSR, Hx |
| 44 | 85,184 | 25,446,074 | 483,463,260 | 72.812 | Basis, CSR, Hx |
| 48 | 110,592 | 42,820,213 | 813,568,445 | 122.605 | Basis, CSR, Hx, solve |
| 50 | 125,000 | 54,667,939 | 1,038,673,289 | 156.572 | Basis, CSR, Hx, solve |
| 52 | 140,608 | 69,131,728 | 1,313,483,174 | 198.023 | Basis, CSR, Hx, solve |

At $L=52$, the unreduced three-spin-reversal space contains
$\binom{140608}{3}=463,307,762,014,656$ states. The reduced dimension is
about 3.22% of the signed-int32 index limit. Thus this result demonstrates
a large interacting eigensolve with nontrivial symmetry; the separate
[int32 endpoint experiment](single-node-capacity.md) demonstrates the index
boundary with a different diagonal spin model. They must not be combined
into a claim of an interacting eigensolve at $D=2^{31}-1$.

The native logs report 96 OpenMP workers for every large case. The recorded
host, `node02`, has two 48-core Intel Xeon Platinum 9242 sockets and four
NUMA nodes. GNU Fortran 8.5.0 used `-O2 -fopenmp`, with core/spread binding,
dynamic teams disabled and BLAS restricted to one thread. The runner
declared 320 GiB and imposed a 239 GiB modeled array-payload budget. The
profile requested an exclusive PBS host with 96 CPUs and `mem=320gb`;
neither a scheduler grant receipt nor a finite cgroup limit was retained.
The recorded system `MemAvailable` is not a per-job allocation.

RSS is the individual child process's Linux `wait4` high-water mark.
The $L=52$ resident lex tables occupy 147.366 GiB, which is **part of** the
RSS. Adding table payload to RSS would count that memory twice. The
measurements establish completion at these sizes and settings; they do
not establish a universal maximum lattice size or a memory guarantee for
other Hamiltonians or symmetry sectors.

## Returned eigenpairs

The driver uses the shifted operator

$$
H'=H-E_{\mathrm{pol}}I,\qquad E_{\mathrm{pol}}=\frac{3N}{4}.
$$

After the production Lanczos solver returns, the driver applies $H'$ again
to the returned vector. It recomputes the vector norm, Rayleigh quotient
and absolute residual $\|H'\psi-E'\psi\|_2$. The acceptance thresholds are
$10^{-6}J$ for the residual, $10^{-10}$ for the norm error and $10^{-8}J$
for the difference between the returned energy and Rayleigh quotient.
All four cases satisfy these pre-existing thresholds.

| $L$ | Lanczos steps | $E'=E-3N/4$ | Absolute residual ($J$) | $|E'-\langle H'\rangle|$ ($J$) |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 272 | -13.416468152838855 | $4.92\times10^{-15}$ | $5.33\times10^{-15}$ |
| 48 | 784 | -13.499900927245191 | $1.02\times10^{-9}$ | $1.12\times10^{-13}$ |
| 50 | 816 | -13.492262841582427 | $2.94\times10^{-14}$ | $5.15\times10^{-14}$ |
| 52 | 848 | -13.492503766648410 | $1.28\times10^{-14}$ | $1.44\times10^{-13}$ |

The norms are 1.0 to the reported precision, with a maximum deviation of
$2.22\times10^{-16}$. These values are the retained native computations;
the final large eigenvectors were not archived, so this review does not
claim a second residual calculation from independently loaded vectors.
No large-case checkpoint or observable stage was executed in this campaign.

### How the lowest-energy claim is bounded

A small residual establishes an approximate eigenpair. It does not by
itself prove that the returned state is the sector's lowest state. This
fixture additionally checks a model-specific lower estimate.

For exactly three reversed spin-half sites,

$$
H'=-9I+T_{\mathrm{hard\ core}}+V,\qquad V\geq0,
$$

where $T$ is nearest-neighbor hopping and $V$ is the occupied-neighbor
repulsion. Enlarging the hard-core space to unrestricted bosons and
dropping $V$ gives a lower bound in the total-momentum-zero sector.
The further restriction to the trivial $O_h$ representation cannot lower
the minimum. With momenta quantized on the same periodic cube, its
one-coordinate minimization yields

$$
E'_{\mathrm{free}}=-9+3\min_{a,b\in\{0,\ldots,L-1\}}
\left[
\cos\frac{2\pi a}{L}+\cos\frac{2\pi b}{L}
+\cos\frac{2\pi(a+b)}{L}
\right].
$$

The runner evaluates this expression numerically, subtracts $10^{-10}J$
from the lower estimate, and adds $10^{-9}J$ to the Rayleigh value used as
the upper estimate. The resulting recorded widths are:

| $L$ | Numerical upper-minus-lower width ($J$) |
| ---: | ---: |
| 16 | $9.52786\times10^{-4}$ |
| 48 | $9.90739\times10^{-5}$ |
| 50 | $3.58041\times10^{-5}$ |
| 52 | $2.95069\times10^{-5}$ |

These widths are **not** eigenvalue error bars inferred from the residual.
The numerical bound evaluation does not use interval arithmetic, and this
archive does not prove unique ground-state identification or a gap to the
next eigenvalue. The bound also concerns this fixed sector, not a comparison
of all momentum and symmetry sectors.

The shifted energies need not vary monotonically with $L$. In particular,
$L=48$ permits the free-boson minimum $-13.5J$, whereas $L=50$ and $52$ have
different allowed finite-box momenta. Their different minima are included
in the comparison above.

## Timing observations

All basis, cache, Hx and optional solve stages in one table row belong to
the same child process. Basis time already includes symmetry setup and
enumeration. The exact per-stage values are in the evidence JSON and the
[reproducible figure exports](reproducible-figures.md).

| $L$ | Basis (s) | Cache (s) | Solve (s) | Hx median per action (s) |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 0.288 | 0.115 | 0.561 | 0.000052816 |
| 32 | 28.923 | 46.221 | — | 0.004700395 |
| 36 | 63.677 | 130.334 | — | 0.011399915 |
| 40 | 138.478 | 331.204 | — | 0.025711028 |
| 44 | 285.392 | 777.383 | — | 0.048146105 |
| 48 | 571.491 | 2447.413 | 902.945 | 0.083356758 |
| 50 | 825.180 | 2590.044 | 1215.957 | 0.104949013 |
| 52 | 1119.577 | 3802.490 | 1772.360 | 0.403715398 |

Each Hx measurement contains five blocks. All 40 blocks exceed the runner's
0.2-second duration criterion, improving on the short blocks in campaign
31700. These remain measurements from **one campaign**, with no independent
repeats or thread-count series. The internal timing eligibility flag does
not establish comparative performance statistics or OpenMP speedup.

The $L=52$ Hx median is 3.8468 times the $L=50$ value, while the record count
increases by 1.2646. Its five blocks are consistently between 1.614 and
1.618 seconds. The difference is therefore visible throughout this
measurement, but the archive contains no NUMA page-placement, bandwidth
or processor-counter evidence that identifies its cause. It remains an
observed performance feature to investigate separately.

## Provenance and independent checks

The uploaded final archive has SHA-256
`aa04fead78e71721101d5b6164de47b91eb491dbe4d7817a5f5c6c2ae38853f8`.
All 299 retained files were read back and hashed. All 29 recorded snapshot
files match the distributed scaleup package. The eight production Fortran
modules used in this run also match development-fork commit
[`a5faa654d6a8d402059a6b237e8ddf87ddcee678`](https://github.com/ueda1984/ED2/commit/a5faa654d6a8d402059a6b237e8ddf87ddcee678)
byte for byte. The scaleup driver and controller have separate package
provenance; agreement of the eight production modules must not be expanded
into a claim that all 29 snapshot paths matched that Git commit.

The review reproduced the 25 small generic gates, including all 361 entries
of the 19-dimensional mixed-spin complex matrix; its maximum matrix error
is $4.58\times10^{-16}$. An independent affine fixed-point implementation
reproduced all eight integer Burnside dimensions. Across the large cases,
264 sampled representatives, ranks, stabilizers and normalization factors
were reconstructed independently. The recorded $L=16$ and $32$ basis
hashes also match the earlier campaign.

For Hx, 528 retained comparisons were checked against their saved expected
values, tolerances and sample-file hashes. The huge basis stream needed
to repeat the complete target-index lookup was deleted before archiving.
Thus these are revalidated comparison records, not a new independent
reconstruction of every large Hx row. Likewise, executable digests and
linked-library paths are retained, but the deleted binaries and unrecorded
library hashes cannot be checked again from this archive.

The completed evidence supports the stated interacting capacity and
returned-eigenpair checks. Checkpoint/observable coverage, statistical
performance studies and formal release qualification retain their own
separate evidence requirements.
