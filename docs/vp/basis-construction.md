# Symmetry and basis construction

The cost of preparing a symmetry-adapted basis depends on the raw
occupation space, the supplied permutation group, the representative
convention and the construction strategy. Three effects should be
reported separately:

- reducing repeated work during group preparation;
- reducing the candidate set and the number of group images inspected
  for each canonical-image query;
- reducing the dimension of the Hamiltonian by using a larger valid
  symmetry group.

The first two are algorithmic improvements. The third changes the
projected space and can change the amount of subsequent solver work.
None of the analytical counts below is an elapsed-time speedup.
See [evaluation and reproducibility](benchmark-methodology.md) for
the timing and evidence requirements.

## Exact candidate and query counts

For the certified lexicographic representative convention, let a site
permutation group act transitively on $N$ spin-half sites. At a fixed
nonzero occupation number $m$, each lex-minimal representative
contains the least site label. The raw and anchored candidate counts
are therefore

$$
D_{\rm raw}=\binom{N}{m},\qquad
C_{\rm anchor}=\binom{N-1}{m-1}
=\frac{m}{N}D_{\rm raw}.
$$

The anchored candidates are not yet the final representatives: several
can belong to the same orbit. With a point stabilizer of order $q$,
a canonical-image query needs at most $mq$ complete images in this
spin-half example, using transporters from the occupied sites to the
anchor. Early rejection can reduce actual work further. A two-pass
basis build repeats enumeration; the candidate count is per enumeration
pass, not a count of all operations in a run.

The general implementation also covers nontransitive site actions,
mixed local capacities, repeated occupations and occupation intervals.
The formula above illustrates only the transitive fixed-population
spin-half case. The [certified lexicographic basis](../development/certified-lex-basis.md)
notes describe the general anchored enumeration and phase-aware
representative construction. The [theory guide](../theory/algorithms.md)
derives the orbit and stabilizer conditions.

## Analytic cubic example: three spin flips

Consider the periodic simple-cubic spin-half Heisenberg model, with
$N=L^3$, exactly three spin flips, zero momentum and the trivial
character of each selected group. The three groups below consist of
translations alone, translations and the three independent coordinate
reflections, and translations and all 48 signed coordinate
permutations (the full octahedral group including inversion).
For $L\ge 3$ their orders are respectively $N$, $8N$ and $48N$;
the point stabilizer orders are 1, 8 and 48.

| L | Sites | Raw dimension | Anchored candidates | Translations | Translations + reflections | Translations + full O_h |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 216 | 1,656,360 | 23,005 | 7,677 | 1,380 | 289 |
| 8 | 512 | 22,238,720 | 130,305 | 43,435 | 6,682 | 1,271 |
| 10 | 1,000 | 166,167,000 | 498,501 | 166,167 | 23,719 | 4,299 |
| 12 | 1,728 | 858,470,976 | 1,490,401 | 496,809 | 68,061 | 12,010 |
| 16 | 4,096 | 11,444,858,880 | 8,382,465 | 2,794,155 | 367,486 | 63,157 |
| 18 | 5,832 | 33,042,877,560 | 16,997,365 | 5,665,797 | 737,076 | 125,803 |

The last three columns are exact dimensions, computed by averaging the
number of invariant three-site subsets over each finite group. They are
not estimates obtained by dividing the raw dimension by the group order.
If an operation has $a_j$ cycles of length $j$, the invariant-subset
count for three occupied sites is

$$
\operatorname{Fix}_3(g)=\binom{a_1}{3}+a_1a_2+a_3,\qquad
D_G=\frac{1}{|G|}\sum_{g\in G}\operatorname{Fix}_3(g).
$$

For example, at 1,728 sites the anchored search visits 1,490,401
candidate configurations per pass rather than the 858,470,976 raw
configurations. A three-site query inspects at most 3, 24 or 144
complete images for the three groups above. Group preparation,
candidate generation, normalization, early rejection, final rank
ordering and memory traffic still contribute to basis preparation time.

### Reproduce the dimension table

The existing [cubic preflight](../development/presto-capacity.md)
provides exact translation and full-O_h counts using modular affine
fixed-point equations. From the repository root, with Python 3.8 or
newer, reproduce the table including the reflection subgroup with
the same counting primitives:

```python
import sys
from itertools import product
from math import comb

sys.path.insert(0, "tests/large_capacity")
from preflight import (IDENTITY, orientations, fixed_point_constraints,
                       fixed_points, short_cycles, fixed_subsets)

for L in (6, 8, 10, 12, 16, 18):
    N = L**3
    trans = refl = full = 0
    for orient in orientations():
        constraints = fixed_point_constraints(L, orient, 3)
        for t in product(range(L), repeat=3):
            cycles = short_cycles(tuple(fixed_points(c, t)
                                        for c in constraints))
            count = fixed_subsets(cycles, 3)
            full += count
            if orient[0] == IDENTITY[0]:
                refl += count
            if orient == IDENTITY:
                trans += count
    assert trans % N == refl % (8*N) == full % (48*N) == 0
    print(L, N, comb(N, 3), comb(N-1, 2),
          trans//N, refl//(8*N), full//(48*N))
```

This is an integer-arithmetic count, not a run of the ED2 native
basis builder. An independent explicit orbit traversal on three-site
subsets for $L=3,4$ gives respectively (117, 29, 10) and
(651, 172, 44) in the same group order, agreeing with the Burnside
calculation. The existing preflight also includes small-space
permutation and orbit self-tests.

### Scope and capacity limits

The $L=16,18$ rows illustrate how the raw dimension can exceed
signed int32 while reduced indices still fit. They do not establish
native allocation or execution at either size. In particular the
$L=18$ full group has 279,936 distinct elements, exceeding the
current default lex certificate budget of 200,000 original words
even with no redundancy. The $L=16$ full group has 196,608 elements;
word multiplicity and other certificate/table limits also matter.
The group count is a lower bound on the number of covering original
words, not proof that the supplied six-factor word list is valid.

Check the actual input, counting-table range, group resource limits,
array payload and solver requirements before attempting a run.
See [integer kinds](../development/integer-kinds.md),
[single-node capacity](../development/near-int32-capacity.md), and
[performance and memory](../user-guide/performance-and-memory.md).
The capacity-enabled development revision exposes the three group-preparation
ceilings through the [configurable lex resource limits](../development/lex-resource-limits.md),
while preserving the defaults. Increasing a certificate limit does not itself
prove feasibility; use the [lex capacity campaign](../development/lex-capacity-presto.md)
for separate native-stage qualification.

The dimensions for different symmetry groups correspond to different
projected spaces. Comparing their times is a symmetry-reduction study,
not a fixed-workload OpenMP scaling test. Verify that the desired
physical state belongs to the selected sectors; equal ground-state
energies alone do not establish equivalence of the entire spaces.

## Measuring changes to lex group preparation

The v5 preparation implementation avoids constructing and hashing a
complete candidate permutation on every repeated Schreier-generator
encounter. Sparse probes select dictionary candidates; complete
permutation equality still resolves collisions. Group coverage,
character checks, representatives, phase and normalization conventions
remain exact. The [v5 implementation and validation](../development/exact-lex-setup-v5.md)
notes give the reference comparison and adversarial fixtures.

For a v4/v5 performance comparison, explicitly select the lex convention
for both builds and freeze their full source revisions. Keep the
physical inputs, threads, cache configuration and instrumentation
identical. Verify the retained ranks, norms, operation tuples and
physical results before comparing times. Do not present a comparison
of v4 lex and v5 colex as a group-preparation optimization.

Report the following separately:

| Measurement | Required interpretation |
| --- | --- |
| Fresh lex preparation | Certification and group-table construction in a new process; state whether OS caches may be warm |
| Representative enumeration | Subsequent candidate search, including any repeated pass; record actual builder and candidate count |
| Complete basis preparation | Include the non-overlapping group/setup, enumeration and assembly work |
| Cache and solve | Same projected space and coordinate convention; include cache and solver work counts |
| End-to-end | Whole measured application, with output scope and residuals |

Group preparation can be a small fraction of total time, especially
when Hamiltonian construction or eigensolving dominates. Do not
extrapolate a setup-only speedup to the entire calculation. For
sub-millisecond tests, use a measurement design with sufficiently
long timed blocks, specify the repeat policy, and distinguish cold
process preparation from repeated preparation in an existing process.

Keep arbitrary site relabeling, nontransitive actions, mixed capacities,
and small/identity groups in the comparison, including cases with
no improvement. Adversarial probe collisions test exactness but do
not establish a typical workload speedup. Preserve the original
measurements and rejection reasons according to the
[performance evidence contract](benchmark-methodology.md#evidence-required-with-a-published-figure).

## Status of timing evidence

The numerical tables on this page are analytical counts only.
Measured group preparation, basis assembly, and end-to-end comparisons
must identify the exact source snapshots, machine, configuration and
run-level evidence. Measurements on a development snapshot do not
establish performance of a later capacity-enabled build or a tagged
release. New local or PRESTO timing figures should be added only after
the source and individual runs have been reconciled with the numerical
audit, with the complete eligible comparison set retained.

## Audited PRESTO v4/v5 comparison

The recovered original archive for jobs 31552–31554 was re-audited.
All 264 records passed (72 small numerical gates, 48 warmups and 144
timed production samples). The original analyzer reproduced all 15
analysis files byte for byte; the additional review checked 3,960 input
and output digests, 15 OpenMP placement probes, source archives and build
receipts. See the [archive review receipt](data/basis-v5-31552-31554-provenance.json),
[trial records](data/basis-v5-31553-runs.csv),
[paired ratios](data/basis-v5-31553-paired.csv), and
[combined summary](data/basis-v5-31552-31554-summary.csv).
These are historical development-source comparisons, not measurements of
the later frozen candidate.

Job 31553 uses the periodic 1728-site ($L=12$) cubic Heisenberg fixture,
three spin flips, momentum $R=(\pi,\pi,\pi)$ and 96 actual OpenMP
threads. The raw dimension is 858,470,976. The lex convention and the
projected raw Marshall-sign initial state match between builds.
The frozen v4 and v5 source archives differ in normal Fortran source
only in `source/lex_symmetry.f90` (see [PR #45](https://github.com/ueda1984/ED2/pull/45)).
Both disposable builds carry the same timing instrumentation and fixed
initial-state modification. Measurements were made on PRESTO node03
(two 48-core Xeon Platinum 9242 sockets, four NUMA nodes), GNU Fortran
8.5.0, `-O2 -fopenmp`, core places, close binding and one OpenBLAS
worker. Each new process includes cold group preparation. One warmup is
excluded from the three timed repetitions of each configuration.

| Group | D | v4 setup (ms) | v5 setup (ms) | Paired setup speedup | Paired basis speedup | Paired wall speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Translations | 496809 | 57.167 | 22.002 | 2.618 | 1.773 | 1.009 |
| Translations + reflections | 68061 | 82.745 | 28.955 | 2.858 | 2.568 | 1.301 |
| Translations + full O_h | 12010 | 116.355 | 41.354 | 2.813 | 2.368 | 1.515 |

Absolute times are separate medians; speedups are medians of three
matched repetition ratios, not ratios of those medians. The measured
basis phase is the interval from input completion to basis completion
(the parser differences successive cumulative phase markers).
All 18 timed production records of job 31553 have 35 Lanczos steps,
and each matched v4/v5 energy agrees exactly. Across the full campaign
the maximum recorded residual is $5.091\times10^{-7}J$.

In the translation-only case the overall time changes little despite
faster preparation (paired wall ratios 0.943–1.057). For the full-O_h
case the wall median changes from 207.832 to 134.970 ms; paired wall
ratios span 1.498–1.544. Enumeration medians do not improve in every
sector. These results establish faster group preparation in this fixture,
not universal speedups across stages or workloads.
See [within-sector thread scaling](openmp-scaling.md#audited-presto-v5-scaling).

The raw archive is identified by its SHA-256 in the receipt. The retained
run tables support numerical and statistical rechecks with
`python3 scripts/evidence/check_basis_v5_summary.py`.
This checker is not a new raw archive replay. Final eigenvectors and
solver executables were not retained; residuals and executable identities
are recorded native results and verified digest receipts.
