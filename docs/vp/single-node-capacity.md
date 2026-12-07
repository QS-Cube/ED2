# Single-node capacity and large calculations

ED2's capacity is determined by several independent limits: native counting
tables, reduced indices, symmetry preparation, retained Hamiltonian records,
simultaneously live arrays, and the work needed to finish a calculation.
The number of sites or an integer type alone does not specify a feasible
problem.

This page connects the implementation limits to array-payload estimates
and a procedure for qualifying an actual calculation. It describes
[development commit d5e4b5f](https://github.com/ueda1984/ED2/tree/d5e4b5f55725987424dba0a311e8138bbb8ee523).
Availability in a tagged release must be checked separately. Analytical
estimates and planned test sizes below are not new execution results.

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

## Distinguish the kinds of capacity evidence

A capacity result should name the completed stage and the exact workload.
The same reported dimension can describe quite different amounts of work.

| Evidence | What it establishes | Additional work needed for a physical calculation |
| --- | --- | --- |
| Analytic count or phase plan | A dimension or byte bound under stated assumptions | Native construction, allocation and numerical execution |
| Arithmetic and shifted-offset fixture | Checked boundaries and production access at selected large logical offsets with small allocations | Physically allocating the full arrays |
| Small generic model and solver regression | Correct tested Hamiltonian actions, conventions and eigenpairs | The intended large model, resource use and convergence |
| Allocated synthetic CSR action | Physical target/offset storage and production cached action on a known operator | Model basis/row generation and a complete eigensolve |
| Completed native physical-model solve | The saved model and solver reached the reported dimension and residual | Separate qualification of other models, solvers, checkpoints and observables |

Always record both reduced dimension $D$ and retained-record count $E$.
The largest dimension and largest record count may belong to different
cases; combining their maxima would describe an unexecuted workload.
A simple spectrum or identity symmetry can make an endpoint fixture
useful for allocation and interface checks while leaving nontrivial
symmetry preparation and difficult convergence untested.

The [standard capacity suite](../development/near-int32-capacity.md) uses
a synthetic complex Hermitian circulant with 37 records per row and two
known Fourier vectors. Its principal arrays use $796D+8$ bytes: final
CSR, representative ranks/norms and two complex vectors. It does not
enumerate a spin basis or solve a large spin-model eigenproblem.

Under the standard unconstrained 64-GiB profile, the payload allowance
is 75% of the declared allocation minus 1 GiB, or 47 GiB. Rounding the
fixture dimension down to a multiple of 64 gives the planned
$D=63,399,296$ and $E=2,345,773,952$. This plan crosses the int32 record
offset boundary while keeping $D$ well below the reduced-index limit.
Only an archived completed run establishes the size actually executed;
a smaller memory or time allowance can yield a different outcome.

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
basis/four-vector/CSR subtotal is almost **216 GiB**. With an assumed 37
records per row the same subtotal would be almost **1,656 GiB**. These
are hypothetical density comparisons, not executed models. The record
density is therefore essential when interpreting an endpoint result.

The standard synthetic kernel fixture budgets two complex vectors.
Using four vectors at the reduced-index endpoint would add almost 64 GiB
to a two-vector plan. Use the selected solver's actual simultaneous
vector count when comparing kernel capacity with eigensolver capacity.

For cache construction, distinguish direct two-pass generation, spool
generation with temporary disk storage, and padded-to-CSR conversion.
Releasing padded arrays after conversion reduces retained memory but
does not remove their overlap during construction. The
[Hamiltonian caching study](hamiltonian-caching.md) defines these phase
payloads and the associated work/I/O tradeoffs.

`ED2_MEMORY_LIMIT_BYTES` checks the arrays explicitly accounted for by
each caller. It does not cap process RSS. In particular, later cache and
solver guards do not include every still-live counting or lex table.
Include these tables and worker scratch in the planner's
`--auxiliary-bytes`. The retained basis builder's growing candidate
buffers are also not fully guarded; the two-pass builder provides a
bounded allocation strategy when enumeration is needed.

## Analytic interacting-model candidates

For an interacting example, consider a periodic simple-cubic spin-half
nearest-neighbor Heisenberg model with $J=1$, no transverse field and four
spin flips. The following are **analytic counts and payload bounds**;
they do not establish completed large eigensolves.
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
in this revision that raises these limits.

For a transitive action on $N$ sites, the stored forward and inverse
full-site transversals alone require $8N(N+1)$ bytes. At cubic $L=18$,
$N=5,832$, this is 272,144,448 bytes, already above 256 MiB before other
tables. The full group combining translations with $O_h$ has $48N=279,936$ elements,
above the ordered-word limit. These are specific implementation limits
on the lex path, not fundamental lattice-size limits or evidence that
a native $L=18$ job was run.

An index-boundary fixture does not qualify these much larger
site-permutation tables. Increasing node RAM alone does not change a
fixed source-policy cap. See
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
