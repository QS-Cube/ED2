# Single-node capacity and large calculations

ED2's capacity is determined by several independent limits: native counting
tables, reduced indices, symmetry preparation, retained Hamiltonian records,
simultaneously live arrays, and the work needed to finish a calculation.
The number of sites or an integer type alone does not specify a feasible
problem.

An archived PRESTO campaign on 7 December 2026 completed a native diagonal
spin-model eigensolve at the signed-int32 reduced-index endpoint,
$D=2,147,483,647$. This page records the model and evidence behind that
result, then explains how to plan other calculations. The production source
discussed here matches
[development commit d5e4b5f](https://github.com/ueda1984/ED2/tree/d5e4b5f55725987424dba0a311e8138bbb8ee523).
Availability in a tagged release must be checked separately. The subsequent
[configurable lex resource limits](https://github.com/ueda1984/ED2/blob/e50f13767778321644d02a63782eb6d5d1ab4ed5/docs/development/lex-resource-limits.md)
update (merged as PR #64) changes the symmetry preparation policy and
memory accounting, not the source identity of the recorded campaign.

The later [lex symmetry capacity results](lex-capacity-results.md) separately
record completed interacting-model basis and cached matrix-action tests at
L16–32 using PR #64. They do not run a large eigensolver, and their dimensions
must not be conflated with this page's diagonal index-endpoint solve.

## Independent capacity limits

Let $D$ be the retained dimension and $E$ the number of ordered cached
records, including repeated targets and explicit zeros.

| Quantity | Requirement in this source revision | What passing the check means |
| --- | --- | --- |
| Raw ranks and native counting tables | Checked signed int64 | All constructed counts and representative labels are representable |
| Reduced dimension and state targets | $D\le 2^{31}-1$; signed-int32 targets | State indices fit the LP64 build |
| CSR row-pointer extent | $D+1$ evaluated in int64 | The terminal array element can be addressed even at the reduced-index endpoint |
| CSR offsets and byte arithmetic | $E+1$, byte products and simultaneous sums fit checked int64 | Record offsets and requested byte counts are representable |
| Symmetry and candidate preparation | Valid certificate, word/stabilizer/table/partition limits | The requested basis construction is supported by that path |
| Solver and allocation | LP64 workspace checks, actual RAM and scratch, successful allocations | The selected algorithm can allocate its required arrays |
| Completed calculation | Numerical checks, requested outputs and time budget | The particular calculation has finished with the stated accuracy |

For a fixed spin-half population $m$, the native count table constructs
columns through `NODmax=m`, including populations below `NODmin`. Its largest
required binomial coefficient is $\binom{N}{\min(m,\lfloor N/2\rfloor)}$.
For example, $N=125,m=124$ has only 125 states in the requested sector but
requires overflowing intermediate int64 counts in this implementation.
Complement symmetry in an analytical estimator does not change the native
table. Mixed local spins and occupation intervals require their own
exact and cumulative count checks.

The reduced-index ceiling also leaves solver-specific LP64 workspace checks
in place. Global `-i8` or `-fdefault-integer-8` flags are not a supported
route to a larger LP64 problem. See
[integer kinds and library boundaries](../development/integer-kinds.md).

## Recorded node384 capacity campaign

The audited result archive is
`capacity-node384-31692.jpmjpr1911.tar.gz`. Its
[machine-readable evidence record](data/capacity-node384-20261207.json)
contains exact values, input and environment settings, source and raw-file
hashes, and the limits of the recorded provenance. The following are
readbacks of that existing campaign, not new runs performed while writing
this page.

### Native spin-model solve at the index endpoint

The model has $N=31$ spin-half sites, no pair interactions, and a single
longitudinal field:

$$
H=-S_1^z,\qquad 1\le m\le N,\qquad
D=\sum_{m=1}^{N}\binom Nm=2^N-1.
$$

The all-up vacuum is excluded. This subspace is invariant because the
Hamiltonian is diagonal. The identity symmetry group leaves every retained
state in the basis. The spectrum contains only $-1/2$ and $+1/2$, with
degeneracies $2^{30}-1$ and $2^{30}$ respectively.

The ordinary `QS3ED2` executable read the model, constructed its basis and
rows, converted the padded cache to CSR, released the padded arrays, and
ran conventional Lanczos (`ALG=1`) with reconstruction and a final residual
check. `ED2_REPRESENTATIVE=lex` and `ED2_BASIS_BUILD=two_pass` selected the
certified **identity direct-fill path**. This is a test of the large native
arrays and solver path; it does not exercise a large nontrivial symmetry
enumeration.

Coefficient certification produced width one and exactly $E=D$ diagonal
records. The largest target index and last record position both equal `INT32_MAX`, while
both the row-pointer extent $D+1$ and terminal pointer $E+1$ equal $2^{31}$.

| Reported quantity | Endpoint result |
| --- | ---: |
| Reduced dimension $D$ | 2,147,483,647 |
| Retained records $E$ | 2,147,483,647 |
| Ground energy | $-0.4999999999999317$ |
| Absolute error from $-1/2$ | $6.83\times10^{-14}$ |
| Residual $\lVert H\psi-E_0\psi\rVert$ | $9.65\times10^{-14}$ |
| Printed Lanczos steps | 3 |
| Child-process wall time | 244.690 s |
| Child-process peak RSS | 226,513,852 KiB = 216.020 GiB |

Smaller native cases at $N=16,20,26$ also passed in the same campaign.
The exact-arithmetic Krylov space for this two-value spectrum has dimension
at most two; the observed three steps make this a deliberately easy
spectral test. Its elapsed time does not predict an interacting model's
convergence or complete calculation time. Wavefunction checkpoint
read/write and observable evaluation were disabled. Thick restart and
nontrivial symmetry reduction at this endpoint remain separate tests.

### Physically allocated synthetic CSR tests

The campaign also allocated complex Hermitian circulant operators and
called the production cached $H x$ kernel on two known Fourier vectors.
These fixtures allocate rank/norm arrays and two complex vectors, but do
not construct a spin basis or run an eigensolver.

| Synthetic fixture | $D$ | $E$ | Maximum Fourier-vector error | Peak RSS (GiB) |
| --- | ---: | ---: | ---: | ---: |
| Three records per row | 2,147,483,647 | 6,442,450,941 | $1.60\times10^{-15}$ | 232.019 |
| Thirty-seven records per row | 322,392,320 | 11,928,515,840 | $5.37\times10^{-15}$ | 239.019 |

Both cases physically access record offsets beyond int32. The first also
exercises the reduced-index endpoint, with row-pointer extent $2^{31}$.
The largest $D$ and the largest $E$ belong to **different cases**; combining
them would describe an unexecuted workload. Neither row is evidence of an
interacting spin-model eigensolve with that record count.

### Resources, source identity and evidence limits

The archived `node384` profile defines a request for 96 CPUs and `mem=320gb`
on one exclusive host. The runner declared **320 GiB**, then limited modeled
array payload to **239 GiB**: 75% of that declaration minus 1 GiB. The
profile name refers to the intended node class, not a 384-GiB payload budget.
The archive has no scheduler allocation receipt or finite recorded cgroup
memory limit, so the profile request is not proof of the exact allocation
granted.

The recorded CPU is an Intel Xeon Platinum 9242, with two 48-core sockets
and four NUMA nodes. GNU Fortran 8.5.0 built the program with `-O2 -fopenmp`.
The native run requested 96 OpenMP threads, spread/core placement and
single-thread BLAS settings; its log does not independently report the live
team size. The synthetic driver reports an actual team of 96.

All 28 recorded source snapshots were checked against their archived
SHA-256 values. All ten production Fortran files match the cited development
commit byte for byte. The package has a new endpoint helper and three
modified test/launch files; its `node384` profile is **not an available
profile in that commit's standard submission script**. Use the identified
package when reproducing this campaign, rather than assuming that
`capacity_submit.sh node384` works on the cited repository revision.

The overall audit and runner report `PASS`. Small companion gates report
72 generic Hamiltonian-action cases, six solver cases, 59 checkpoint
executions, 20 boundary cases and the typed BLAS/LAPACK contract check.
The checkpoint evidence concerns those small fixtures, not the endpoint
wavefunction.

The executable and exact linked BLAS/LAPACK binary identities were not
retained; the recorded link flags are `-llapack -lblas`. Source equivalence
is established, while full binary reproducibility remains incomplete.
The reported peak is Linux `wait4`'s per-child `ru_maxrss`, not a sum over
the process tree, a system-wide measurement, or filesystem page-cache
usage. Timings are single observations from one capacity campaign.
They do not establish repeat statistics or OpenMP speedup.

## From a dimension to a memory plan

With int64 ranks and double-precision normalization factors, the final basis
uses $16D$ bytes. Each complex double-precision vector uses another $16D$.
The ordered complex CSR uses

$$
M_{\rm CSR}=8(D+1)+20E,\qquad
M_{\rm basis+vectors+CSR}=16D(1+V)+8(D+1)+20E,
$$

where $V$ counts all simultaneously live full vectors. The $20E$ term is
four bytes per target and sixteen bytes per coefficient. These are array
payloads, before auxiliary tables, allocator/runtime overhead and thread
stacks. Construction can have a different peak from the solver.

For conventional Lanczos, use four live full vectors including the
caller-owned result. Thick restart retains `NOM+1+NOK` such vectors, plus
projected matrices and workspace. Dense diagonalization has two complex
$D\times D$ arrays and additional workspaces; it is not a practical
alternative at this endpoint.

At $D=2^{31}-1$, the basis alone is almost 32 GiB, one vector is almost
32 GiB, and basis plus four vectors is almost **160 GiB**. The CSR row
pointers alone add exactly 16 GiB. With one record per row the
basis/four-vector/CSR subtotal is almost **216 GiB**, consistent with the
diagonal fixture's memory scale. With an assumed 37 records per row the
same subtotal would be almost **1,656 GiB**. The record density is therefore
essential when interpreting an endpoint result.

The three-record synthetic endpoint uses two vectors, explaining its
approximately 232-GiB payload; using four vectors would add almost 64 GiB.
Do not substitute the kernel fixture's vector count into a Lanczos plan.

For cache construction, distinguish direct two-pass generation, spool
generation with temporary disk storage, and padded-to-CSR conversion.
Releasing padded arrays after conversion reduces retained memory but
does not remove their overlap during construction. The
[Hamiltonian caching study](hamiltonian-caching.md) defines these phase
payloads and the associated work/I/O tradeoffs.

`ED2_MEMORY_LIMIT_BYTES` checks the arrays explicitly accounted for by
each caller. It does not cap process RSS. In the recorded source revision, later cache and
solver guards do not include every still-live counting or lex table.
The subsequent configurable-lex update includes resident lex tables in
cache, solver and checkpoint/restart budget checks. Neither revision
makes the analytical phase planner infer all auxiliary memory from $D$
and $E$: include these tables and worker scratch in its
`--auxiliary-bytes`. The retained basis builder's growing candidate
buffers are also not fully guarded; the two-pass builder provides a
bounded allocation strategy when enumeration is needed.

## Analytic interacting-model candidates

For an interacting example, consider a periodic simple-cubic spin-half
nearest-neighbor Heisenberg model with $J=1$, no transverse field and four
spin flips. The following are **analytic counts and payload bounds**,
not completed large eigensolves from the endpoint campaign.
Both sectors have trivial character at Gamma; the full-$O_h$ sector
also includes translations.

For even $L\ge 4$, this model retains between 17 and 25 records per row,
including the diagonal. The table applies the preceding formula with
$V=4$ and $17D\le E\le25D$. GiB means $2^{30}$ bytes.

| $L$ | Sites | Translation $D$ | Translation subtotal (GiB) | Full-$O_h$ $D$ | Full-$O_h$ subtotal (GiB) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 216 | 408,526 | 0.163–0.224 | 10,605 | 0.0042–0.0058 |
| 8 | 512 | 5,527,564 | 2.203–3.027 | 125,820 | 0.050–0.069 |
| 10 | 1,000 | 41,417,998 | 16.509–22.681 | 901,044 | 0.359–0.493 |
| 12 | 1,728 | 214,246,668 | 85.400–117.325 | 4,572,618 | 1.823–2.504 |

These subtotals include final basis, four vectors and final CSR only.
Staging, model/counting/symmetry tables, projected solver work and runtime
overhead are excluded. The earlier preflight's
`direct_cache_plus_basis_and_vectors_bytes_upper` also includes staging;
it therefore has a slightly different definition. Neither quantity is
an all-phase peak or a measured RSS.

At $L=12$, translation-only $D$ fits int32 but even the lower record bound,
$E=3,642,193,356$, exceeds it; the upper bound is $5,356,166,700$.
This illustrates the need for int64 record offsets independently of the
reduced dimension. Its final array subtotal already exceeds 64 GiB.
The full-$O_h$ sector has a much smaller memory estimate, although its
certified lex anchored candidate count is 856,980,575 per enumeration
pass. A memory fit does not establish a practical setup time.

The exact Burnside counts and model-specific record bound are explained
in the [cubic preflight](../development/presto-capacity.md). Reproduce them
with Python 3.8 or newer:

```bash
python3 tests/large_capacity/preflight.py \
  --case 6:4 --case 8:4 --case 10:4 --case 12:4 \
  --vectors 4 --mnte 24 --out cubic-capacity.json
```

Here `MNTE=24` supplies a proved width of 25 for this particular model.
The preflight's int32 `D+1` flag is an auxiliary diagnostic; the native
source described here supports an int64 row-pointer extent. Do not treat
that flag as a current reduced-dimension ceiling of `INT32_MAX-1`.

## Symmetry preparation can impose an earlier limit

In the cited revision, native certified lex preparation uses limits of
200,000 ordered input words, a 4,096-element point stabilizer and 256 MiB
of accounted group-table/workspace storage. The word count is the product
of the six input periods; redundant words can consume the limit even
when the distinct group is smaller. A separate lex candidate counting
table also has a 256-MiB cap. There is no production environment variable
in the recorded revision that raises these group preparation limits.
In the subsequent merged development update, `ED2_LEX_MAX_WORDS`,
`ED2_LEX_MAX_STABILIZER` and `ED2_LEX_MAX_TABLE_BYTES` make the respective
ceilings configurable, retaining their previous defaults. The separate
candidate counting-table cap remains a distinct constraint; the new
controls do not by themselves qualify a larger basis or a completed solve.

For a transitive action on $N$ sites, the stored forward and inverse
full-site transversals alone require $8N(N+1)$ bytes. At cubic $L=18$,
$N=5,832$, this is 272,144,448 bytes, already above 256 MiB before other
tables. The full group combining translations with $O_h$ has $48N=279,936$ elements,
above the ordered-word limit. These are specific default resource limits
on the lex path, not fundamental lattice-size limits or evidence that
a native $L=18$ job was run. Raising the configurable limits in the newer
revision is necessary for this full-$O_h$ example, but not sufficient:
additional symmetry tables, setup work and actual allocation must also fit.

The diagonal endpoint case has only 31 sites and the identity group, so
it does not qualify these much larger site-permutation tables. Increasing
node RAM alone does not change a fixed source-policy cap. The newer [lex capacity campaign](https://github.com/ueda1984/ED2/blob/e50f13767778321644d02a63782eb6d5d1ab4ed5/docs/development/lex-capacity-presto.md)
provides a separate basis-first qualification procedure; it is not part of
the recorded endpoint campaign. Its [L16–32 final results](lex-capacity-results.md)
now establish the completed basis and Hx range at the newer revision. See
[basis construction](basis-construction.md) for the separate work counts
and [certified lex preparation](../development/certified-lex-basis.md)
for certificate requirements.

## Plan and qualify a new large calculation

Use the [large-run planning guide](../user-guide/performance-and-memory.md)
to account for basis preparation, cache construction and solving
separately. Determine $D$, a justified bound on $E$, the required row
width, the selected solver's vectors and all auxiliary arrays before
choosing a job allocation.

For example, the $L=12$ full-$O_h$ case has the conservative values
$D=4,572,618$, $E=114,315,450$ and width 25. The following is an
**illustrative plan** with 1 GiB reserved for resident auxiliary work
and 16 MiB for extra solver arrays:

```bash
python3 tests/large_capacity/capacity_plan.py \
  --dimension 4572618 --records 114315450 --width 25 \
  --method two_pass --basis-method two_pass \
  --vectors 4 --threads 96 --memory-gib 8 \
  --auxiliary-bytes 1073741824 --solver-extra-bytes 16777216
```

Under these supplied assumptions, the default payload allowance is 5 GiB
and the estimated largest phase is the solver at 3.520 GiB. Exit zero
and `estimated_all_phases_fit=true` describe that model of memory.
The auxiliary reservations must still be checked against the real input,
runtime and solver. They do not approve an 8-GiB production job or certify
its setup time, convergence, checkpoints or observables.

Choose a smaller pilot with the same physical conventions and intended
execution path, confirm the actual dimensions/record counts and numerical
behavior, then increase one capacity dimension at a time. Record completed
stages and failures with their resource limits. A retained-basis plan with
an unknown temporary peak can have `fits_payload_budget=true` while
`estimated_all_phases_fit=false`; it does not establish that every phase
fits.

Before reporting a new capacity result, retain the physical input, source
and executable/library identities, actual resource and team measurements,
cache/basis/solver settings, phase times, record counts, RSS definition
and numerical checks. State separately whether checkpoint restart and
requested observables completed. The
[performance methodology](benchmark-methodology.md) defines this evidence
contract; the [standard capacity suite](../development/near-int32-capacity.md)
describes its distinct `PASS`, `PARTIAL`, `INCOMPLETE` and `FAIL` outcomes.
