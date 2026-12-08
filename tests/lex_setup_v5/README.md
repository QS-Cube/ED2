# Exact lex setup regression for v5

This supplementary gate compares the optimized setup with the separately
compiled, frozen v4 lex implementation. Each version is also checked against
the existing independent oracle, which enumerates every original input word
and bounded occupation directly.

```bash
python3 tests/lex_setup_v5/validate_setup_v5.py \
  --source /path/to/v5/source \
  --baseline-source /path/to/frozen-v4/source \
  --out /path/to/differential-output \
  --fc gfortran
```

The equivalent flags `--v5-source` and `--v4-source` are accepted. The default
oracle location is the sibling `tests/lex_basis` directory. A portable PRESTO
package can select its `tests/basis_validation` directory with `--oracle-dir`.
Both source arguments name the directory containing the Fortran files.

Python 3.6+ and GNU Fortran with OpenMP suffice. All drivers use `-O2 -fopenmp
-fcheck=all -fbacktrace -finit-integer=-991`. Sources are copied into private
snapshots before compilation; the audit records compiler, flags, source and
harness SHA-256 hashes. The original 80-fixture gate remains responsible for
the complete physical Hamiltonians, cache actions, checkpoint handling and
physical initial-vector reconstruction.

## Comparison contract

All 80 existing group fixtures and 32 additional fixtures are tested. The
additional cases cover higher-modulus complex phases, nonminimal periods,
inverse generators and uniformly duplicated words, the two one-dimensional
characters of S5, arbitrary site relabeling, many fixed point orbits,
nonabelian actions on unequal-spin orbits, and the transitive C5 x S3 action.

Every fixture has five executions:

- Frozen v4 group queries with one thread.
- Optimized v5 group queries with one thread.
- Optimized v5 group queries with four requested threads limited to two.
- Frozen v4 native lex basis preparation with one thread.
- Optimized v5 native lex basis preparation with four threads and requested
  `ED2_BASIS_CHUNK=17`.

Group preparation is repeated twice before each group-query execution. Group
output bytes must agree for the canonical image, six-factor transporter and
squared weight of every raw state. Native basis files must agree bit for bit
for representative ranks, norms, raw rankings and operation tuples. Empty
projected spaces must be rejected by both versions. This is a same-convention
v4-lex versus v5-lex test.

Actual driver team sizes are checked against the requested thread limits.
Both native basis versions use the explicit chunk limit 17; production clips
an individual anchor class's chunk to its candidate count when that is smaller.
An invalid `ED2_BASIS_CHUNK=0` test also verifies that each native parser
recognizes this exact environment option and emits its specific diagnostic.

## Adversarial collisions

Two S5 fixtures place five active sites at `[17, 18, 20, 21, 22]` in a 64-site
input. All 120 distinct group permutations fix every selected sparse probe,
`[1, 10, 19, 28, 37, 46, 55, 64]`. Thus every group element has the same probe
signature. The oracle explicitly verifies this property. Both the trivial
and sign characters are exercised, so distinct permutations with different
characters must remain distinct even when their probe images agree. These
cases test the exact full-permutation comparison behind the lookup shortcut.

## Rejections and setup lifecycle

The 12 existing rejection tests, 10 additional algebraic/resource tests and
the native chunk-option test are run on both versions, for 46 rejection records. Additional cases include
an identity with nontrivial character, a nonminimal-period phase conflict,
inconsistent inverse characters, an invalid S5 character, incomplete S4 word
coverage and invalid capacity/resource arguments.

Each version also executes 18 consecutive preparations in one process:
valid input, invalid input, and recovery to valid input, repeated for six
different cases. These sequences change group size, site count, capacities
and character. The driver requires rejection to clear readiness and group
statistics, then checks recovered canonical states and weights against the
independent oracle.

The unfiltered expected coverage is recorded in `expected_coverage.json`:
112 fixtures, 560 executions, 7,921 distinct raw-state contexts, 46 rejection
records and 36 consecutive lifecycle preparations across the two versions.
The audit's `status` reports the observed result. `--only TEXT` is for local
diagnostics and deliberately omits the full rejection/lifecycle gate.
