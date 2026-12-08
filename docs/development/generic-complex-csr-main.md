# Complex CSR for general ED2 — original-main integration

> **Upstream integration (19 November 2026):** The general ED2
> functionality documented here is included in `QS-Cube/ED2:main` through
> [PR #1](https://github.com/QS-Cube/ED2/pull/1). Branch names, PR numbers,
> and local measurements below document the development and verification
> history; they do not establish a separately tagged release or a
> measured reduction in whole-process peak RSS.

Status: integrated into official `main`, with the original development
history recorded below. This general implementation is independent of the
older cubic-specific PR13–21 stack. The ED2 default path is unchanged.

## User interface and scope

Use the exact opt-in environment variable:

    ED2_CSR_COMPLEX_CACHE=1 ./source/QS3ED2 < input.dat

The option is OFF by default (`unset` or `0`). The program
requires `wk_dim == THS`, a **fully cached** Hamiltonian.
It fails closed if a partial cache is requested, the setting is
not literally `0` or `1`, a target is outside the basis,
the int64 row offset or cache byte accounting would overflow,
or an allocation fails.

This option applies to both **exactly real** and **genuinely
complex** Hamiltonians: Dzyaloshinskii--Moriya interactions,
Cartesian fields and arbitrary model-compatible projected
Hilbert sectors are not excluded by design.

With only `ED2_CSR_COMPLEX_CACHE=1` enabled, the original padded arrays
`wk_loc` and `wk_ele` remain allocated; a **separate** CSR-like array copies every
non-sentinel row entry in original order, *including stored zero
coefficients*. We neither fuse duplicate indices nor reorder
floating-point operations. The existing complex Krylov vector
path is unchanged.

The separately optional [padded-cache release](csr-release-padded-main.md)
and [direct two-pass construction](direct-complex-csr-two-pass.md) change
which cache arrays remain allocated. Their prerequisites and memory
accounting are documented separately.

Therefore this is an extra-memory versus repeated-matvec
tradeoff, **not** a reduction in the program's total memory
allocation. The native startup output reports:

    Hamiltonian action: csr-complex cache entries=N, extra_bytes=B

The current explicit-kind source uses `8*(THS+1)+20*N` bytes:
int64 row pointers, int32 column indices, and 128-bit complex coefficients.
The source derives element sizes with `storage_size` and checks byte
arithmetic before allocation. CSR entry totals can exceed `2^31-1` while
reduced dimensions and LP64 library arguments remain int32. See
[integer kinds and allocation limits](integer-kinds.md#library-and-allocation-boundaries).
The original integration below used four-byte row pointers.

## Scientific integration proof

Unlike the prototype PR25, this patch is based **directly
on the original `ueda1984/ED2` main commit**
`49941dc4b437a8fb6c2b5c8dac7d621866731d7c`
and only introduces:
- `source/ham2vec.f90`: guarded one-time CSR construction
  after original Hamiltonian cache creation, plus a
  multiply loop that preserves the exact old complex
  accumulation order. Old branch used for opt-in OFF.
- `tests/cpc_csr_matvec_driver.f90`: independently compiled
  native driver that builds the **original** ED2 basis and
  Hamiltonian, applies H to *two deterministic complex vectors*,
  and records the entire real/imaginary IEEE bit pattern.
- `tests/cpc_csr_main_regression.py`: standard-library
  input generator for the alternating mixed spin-1/2/spin-1
  OBC non-U(1) XYZ+hx model at N4/6/8,
  with both real and truly complex DM terms. It verifies
  identical generated input SHA256, identical full H*x
  SHA256, exact output vector length and full-cache
  provenance. For N4/N6 the native driver also compares H*x
  against a separately constructed dense Hamiltonian H, with
  an absolute complex-vector tolerance of 1e-10. This test
  does not run TRLan or certify its eigenvalues or convergence.
  With the CI's `-O2 -fopenmp` build, every native H*x bit is
  required to match the legacy cached matvec exactly. The dense
  reference uses a distinct ED2 full-H construction path; it is
  an operator-action check, not an independent solver benchmark.
  Partial cache and malformed/oversized flags are
  independently checked to fail closed.
- `.github/workflows/main-generic-csr.yml`:
  two-compiler original-main build, old `make check`
  and the explicitly selected `ex1`–`ex8` subset of `make check-long`,
  full native H*x reference
  comparisons and archived run logs.

The strict bitwise policy above applies to `-O2`, not to arbitrary
compiler optimizations. The historical `-Ofast` default permits
reassociation between the padded and CSR multiplication loops. The
[release regression policy](csr-release-padded-main.md#compiler-floating-point-optimization-policy)
requires exact CSR-retained/CSR-released agreement and checks padded/CSR
agreement to `1e-12*max(1,max(|H*x|))` in that mode.

The branch does **not** import PR17–21 cubic source
modifications, newer two-stage Krylov enhancements,
permuted basis builders, program-format changes,
new public ABI or changes to the CPC manuscript.

## Relative priority of other experiments

- PR22 direct-real multiply is separate and may be useful
  with a rigorously real fully cached Hamiltonian but
  does not handle complex DM generically.
- PR23 padded dense-real copy, PR24 CSR-real and PR25
  prototype CSR-complex remain valuable **comparative
  experiments** and independent evidence. Do not merge
  their stacked branches wholesale into main.
- The generic CSR feature is intentionally opt-in
  until repeated controlled, hardware-bound performance
  studies and memory-budget reviews justify a
  default-enabled adaptive policy.

No PRESTO access is required for the correctness tests.
The earlier PRESTO operator exclusivity attestation is
unrelated to this scientific equivalence proof.
