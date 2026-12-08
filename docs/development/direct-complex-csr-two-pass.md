# Experimental direct two-pass complex CSR Hamiltonian construction

This page documents the default `two_pass` direct method. The separately
selected [`spool` method](direct-complex-csr-spool.md) generates rows once
and trades that second generation pass for sequential scratch-file I/O.

> **Upstream integration (19 November 2026):** The general ED2
> functionality documented here is included in `QS-Cube/ED2:main` through
> [PR #1](https://github.com/QS-Cube/ED2/pull/1). Branch names, PR numbers,
> and local measurements below document the development and verification
> history; they do not establish a separately tagged release or a
> measured reduction in whole-process peak RSS.

**Status: experimental, default OFF, independent general-ED2 optimization.**
The development branch started from main *after* the general complex CSR cache, typed
BLAS/LAPACK, lazy H*x scratch and coefficient-certified capacity changes.
It does not depend on the cubic three-magnon acceleration stack.

## Why the earlier "release after CSR packing" is not enough

The mainline `ED2_CSR_COMPLEX_CACHE=1` mode builds the entire original
padded complex H cache, then allocates CSR values and copies all occupied
records into CSR. If `ED2_CSR_RELEASE_PADDED_CACHE=1` is also set, the
padded cache is deallocated only **after** the copy. Thus startup still
requires both matrices simultaneously, even if the long-lived H action
would only need the CSR representation.

A new explicit opt-in **direct two-pass** construction avoids this full
padded representation in the first place:

```bash
ED2_CSR_COMPLEX_CACHE=1 \
ED2_CSR_RELEASE_PADDED_CACHE=1 \
ED2_CSR_DIRECT_BUILD=1 \
ED2_CACHE_COEFF_BOUND=1 \
./source/QS3ED2 < input.dat
```

The coefficient-bound option is separately optional but helpful for
reducing the temporary batch allocations. Direct build **requires** a full
matrix cache (`wk_dim=lv`) and both CSR and release options. It rejects
partial caching, malformed or oversized flags and missing prerequisites.
Existing default and partial-cache behavior is untouched.

## Construction algorithm: exactly one physical row generator

The original Fortran calculation of each Hamiltonian row is **not copied
into a new, independently maintained implementation**. Instead, the
existing ~200-line one-site/two-site transition builder becomes one
internal `fill_cache_batch(first,last,...)` routine shared by:
- the legacy full padded representation, with first=1, last=wk_dim;
- the two-pass builder, operating on reusable **configurable batches** (64 rows by default).

Within the shared row routine, every original coefficient, ordered row
entry, phase, representative lookup and normalization formula is
unchanged. The only row-storage indexing difference is
`ib=i-first+1` instead of `i`; for the default full padded path
`first=1`, so this is the **same** index.

Direct mode performs:

1. **Count pass.** Allocate one reusable `wk_loc`/`wk_ele` batch,
   generate its exact physical entries and record the number of
   occupied records per row in `csr_rowptr` inside the OpenMP region.
   After each parallel batch, form the checked serial prefix sum.
   No global padded matrix ever exists.
2. **Exact allocation.** Allocate `csr_target` and `csr_coeff`
   to precisely the total count. Only original target IDs and
   complex numbers are stored; no deduplication, reordering,
   truncation or tolerance pruning.
3. **Fill pass.** Generate the same batches a second time
   with the **same physical formulas** and copy all occupied entries
   to disjoint CSR row spans in original row order inside the same
   OpenMP region. Count mismatches,
   invalid target IDs, allocation errors, or int64 row-offset/byte-count
   overflow fail closed. Row-pointer values and retained-entry positions
   use int64; reduced column numbers retain their int32 LP64 range.

`ED2_CSR_DIRECT_BATCH_ROWS` accepts decimal integers from 1 to 65536;
its default remains 64 and the actual staging extent is clipped to `lv`.
It is read only with direct construction active. The staging arrays are
allocated once, not once per batch or pass. The new environment setting
does not enable direct construction by itself.

After both passes, `wk_loc` and `wk_ele` are **unallocated** and
the existing complex CSR H*x action is reused, exactly as in the
explicit padded-release mode.

**Tradeoff:** the physical row construction is performed twice and may
take approximately twice the one-time builder work. This mode
prioritizes startup cache memory, NOT minimum setup latency, and
should stay an explicit opt-in until controlled hardware testing
demonstrates where the tradeoff is worthwhile. For small problems
where a batch can contain the full matrix, it may save no memory
or have a larger intermediate footprint.

## Precise bounded payload, not measured RSS

Native stdout reports:

    Hamiltonian action: csr-complex cache entries=N, extra_bytes=B
    Hamiltonian action: csr-direct-build passes=2, max_staging_bytes=S, peak_cache_payload_upper_bytes=P

Here `P=B+S`: it is a conservative upper bound for **these
particular Hamiltonian cache arrays only**, not maximum operating
system RSS, total program memory, BLAS buffers, state lists,
OpenMP private data, or the size of the old full-H algorithm's
other allocations. Pass 1 only needs row pointers plus one batch;
pass 2 holds exact CSR plus one batch; therefore B+S bounds the
simultaneously allocated cache-array payload.

Historical local GNU14.2 N10 alternating S=1/2,S=1, full Hilbert space
D=7776, coefficient-bound ON, one thread:

These measurements used int32 row pointers. The current int64-offset layout
adds `4*(D+1)` bytes to each CSR-containing payload, or 31,108 bytes here.

| Hamiltonian | Existing full padded+CSR maximum payload | Direct CSR cache payload upper bound |
|---|---:|---:|
| Real XYZ or complex DM | 12,731,908 B | **3,940,228 B** |
| U(1) XXZ | 4,074,628 B | **1,144,068 B** |
| Full 9-component tensor | 21,596,548 B | **7,252,228 B** |

For XYZ/complex DM this is a **69% reduction** in the maximum
co-resident cache-array payload relative to existing CSR construction
*when coefficient bounding is already ON*. It is not a 69% peak
RSS reduction. Direct CSR also avoids the unbounded original
padded+CSR peak (18,330,628 B for this case).

## Scientific evidence

The source-level change is unusually invasive because the original
physical row code moves into a shared routine. Therefore the
acceptance test has two parts: default-off equivalence to a
**separately compiled original source** and new-path equivalence
within the candidate.

In independent local GNU Fortran 14.2 runs:
- **128/128** old-source versus refactored-source native
  full H*x bitstreams matched, across N4/6/8/10 × four physical
  model families × T1/T4 × bound OFF/ON × padded/CSR-release,
  both `-O2` **and** the historical `-Ofast`.
- **32/32** direct-CSR physical cases with six storage/cap
  combinations produced exactly identical full complex
  H*x output bits under `-O2`, with two nonreal complex
  test vectors in each case.
- **32/32** physical cases under `-Ofast` passed exact
  coefficient-bound OFF/ON equality *within every layout*
  and the explicitly allowed floating-point tolerance
  for reassociation between the padded and CSR loops.
- N4/N6 independently constructed dense H matrices agreed
  with every H*x output; all five fail-closed invalid-input
  cases passed.
- Unmodified historical `make check` and all `ex1`–`ex8`
  examples passed with GNU Fortran 14.2 `-Ofast`.

The checked-in `tests/cpc_csr_direct_build_regression.py` and
`.github/workflows/main-csr-direct.yml` require native
GNU13/GNU14 success with `-O2` and `-Ofast` before any
adoption. The earlier general complex CSR, LP64 BLAS/LAPACK,
coefficient-bound and release checks remain active in their
own PR CI workflows.

The implementation is now integrated into upstream `QS-Cube/ED2:main`.
The historical validation above does not establish a PRESTO measurement,
journal-ready performance number, automatic default enable, or tagged
release. The default remains the
original padded cache, with no new externally visible
arrays unless this explicit experimental opt-in is used.

## PRESTO controlled comparison (6 December 2026)

A same-node experiment (PBS job 31595) compared the exact `4eaa78b` baseline
with the parallel-packing implementation on a 512-site periodic cubic
spin-half Heisenberg model (`J=1`, four flips, Gamma/trivial full Oh sector).
The reduced dimension is 125,820; the raw dimension is 2,829,877,120;
there are 3,126,102 ordered records. Explicit `MNTE=24` is safe for this
model only. The node had 96 physical Intel Xeon Platinum 9242 cores and
four NUMA domains. GNU Fortran 8.5.0, `-O2 -fopenmp`, LP64 OpenBLAS,
`OMP_PLACES=cores`, `OMP_PROC_BIND=spread`, `OMP_WAIT_POLICY=PASSIVE`,
and one BLAS thread were used for both sources.

All 60 runs (five lanes, four thread counts, three matched trials) passed.
The actual team size, raw and reduced dimensions, maximum representative
rank, rowptr, target and coefficient arrays, basis and complex H*x
fingerprints agreed across all runs. The analytic-state maximum error was
5.68e-13. Both builds passed the typed BLAS/LAPACK contract.

Median construction time (seconds):

| Lane | 1 thread | 8 threads | 32 threads | 96 threads |
| --- | ---: | ---: | ---: | ---: |
| Original direct, 64 rows | 32.5663 | 4.7052 | 3.1426 | 2.7252 |
| New direct, 64 rows | 31.3130 | 4.5536 | 2.8223 | 2.5758 |
| New direct, 1024 rows | 31.2701 | 4.1864 | 1.2845 | 0.6272 |
| New direct, 4096 rows | 31.2961 | 4.1113 | 1.1519 | 0.4811 |
| Existing padded then pack/release | 16.3030 | 2.2077 | 0.5995 | 0.2435 |

At 96 threads the median of matched old/new4096 construction-time ratios
is 5.74 (range 5.52--5.80), and of old/padded ratios 11.03 (11.03--11.37).
New4096 reaches 65.05x strong scaling relative to its own one-thread
median (67.8% efficiency). The maximum RSS across three 96-thread trials
is 89.12 MiB (old64), 89.38 MiB (new4096), and 143.25 MiB (padded).
Corresponding reported cache-array payload upper bounds are 60.62,
62.54, and 120.58 MiB. These are distinct metrics; RSS is not the array
payload. The measured improvement is construction only, not a solver
speedup. All H*x timing blocks (400 calls, three blocks per run) exceeded
0.2 seconds; median per-call timings were similar across lanes. These
results establish the memory/time tradeoff for this workload and node,
not a universally optimal batch size. The original padded default and
64-row direct default are preserved. A memory-aware automatic selection
or a one-pass low-memory builder would require separate validation.
