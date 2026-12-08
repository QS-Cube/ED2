# Native lex representative validation

This gate validates the production Fortran implementation against a separate
oracle that enumerates the original six-factor word set and every raw bounded
occupation directly. The oracle does not use a Schreier decomposition, point
stabilizers, an anchored candidate set, or production unranking routines.

## Run

```bash
python3 validate_v4.py \
  --source /path/to/v4/source \
  --baseline-source /path/to/frozen-v3/source \
  --out /path/to/validation-output \
  --fc gfortran
```

Python 3.6 or later and GNU Fortran with OpenMP are sufficient. The complete
structural, restart, dense Hamiltonian, cache, physical-basis mapping, and
Marshall-start checks use the Python standard library. NumPy, when present,
additionally evaluates all eigenvalues and maps all eigenvectors in five small
Hamiltonian fixtures. Without NumPy, the report explicitly says that the full
native matrices were verified and the additional eigensolver was not installed.

Source files are copied to a private snapshot before compiling. All drivers use
`-O2 -fopenmp -fcheck=all -fbacktrace -finit-integer=-991`. The report records exact
source and harness SHA-256 digests, compiler version, and flags. Each native run
retains its input, stdout, and output data.

`--group-only` tests the standalone group engine. `--only TEXT` selects fixtures
whose names include TEXT and intentionally skips the complete auxiliary gate.
The complete production/PRESTO gate should use neither filter.

Required portable files are:

- `validate_v4.py`
- `lex_driver.f90`
- `basis_driver.f90`
- `provenance_driver.f90`
- `reinitialize_driver.f90`
- `checkpoint_driver.f90`

## Qualified source, 2026-12-06

The `qualified_final/audit.json` run qualified these production files:

| File | SHA-256 |
|---|---|
| `input_param.f90` | `7733b42b186ed1ae1eeb18c8096013ee76f26a09554cfcc0e22f195ebeca05e5` |
| `lex_symmetry.f90` | `fdff31af3efa7b61544d27050d089278a7111e02e4c751c8248938db3b5ece35` |
| `state_lists.f90` | `f2c3e6b8b4d3613504ef2fa3389a13d0182945b21fad0e792806563ede3bcbb4` |
| `ham2vec.f90` | `98505a89273856695f19dfba6651733c7f0e459b25cab4fbff568b2f52699026` |

The JSON report is authoritative for digests and counts.

## Coverage and result

The final gate passed 80 fixtures, containing 4,657 distinct raw-state contexts,
in 480 case executions. The fixture matrix includes complex momenta, reflection
parities, S4 characters, arbitrary relabeling, multiple point orbits, unequal
local spins, zero-capacity sites, number intervals with zero padding, vacuum,
empty raw and projected spaces, and uniformly duplicated words. A seven-site
cycle explicitly exercises a colex representative that lacks the lex anchor.

For each fixture, standalone native queries run with one thread and with four
requested threads limited to an actual team of two, including repeated setup.
Native basis construction runs with one thread, four threads, and an actual
two-thread team with chunk size 17 and repeated setup. The default v4 path is
compared bit for bit with the separately compiled frozen v3 for raw norms,
representative ranks and operation tuples, basis ranks, and stored norms.

The independent comparisons verify the complete representative image, an exact
character-compatible transporter, identity preference for canonical inputs,
group order, input word multiplicity, point orbit minima, and squared norms.
For an allowed state, the oracle uses `d^2 |G| |G_state|`, where `d` is the uniform
word multiplicity.

Additional checks passed:

- 12 algebraic/resource certificate rejections.
- 36 changing-size valid → invalid → valid group preparations, with no stale
  readiness or corrupted recovered image.
- 16 wavefunction-basis metadata cases, including same-convention acceptance,
  both cross-convention rejections, absent legacy/lex metadata, altered ranks,
  norms, spins, capacities, generators, sector, unknown header, and truncation.
- 30 actual wavefunction read/write steps, including partial replacement of one
  vector followed by a rejected stale vector in either convention direction,
  same-convention basis changes, per-vector metadata independent of the sidecar,
  legacy colex (including a one-coordinate vector), and truncated metadata or
  coefficient payloads.
- 50 comparisons of complete native Hamiltonians and every column of the
  corresponding cached action: five Hamiltonians × two conventions × five
  cache settings (on demand, half, full, CSR, direct CSR).
- Five phase-aware monomial-unitary basis maps, all eigenvalue comparisons,
  and mapped eigenpair residual checks.
- Six reconstructions of a common Marshall-sign raw initial vector across
  colex/lex conventions and translation/reflection/full-point-group symmetry.

The largest native dense or cached matrix error was `5.33e-15`, the largest
colex/lex eigenvalue difference `3.11e-15`, and the largest mapped eigenvector
residual `2.40e-15`. The common raw initial-vector error was at most `3.23e-17`.

A separate execution with `python3 -S` disabled all site packages, including
NumPy, and passed all 55 matrix and basis-mapping records. This confirms that
the mandatory PRESTO physics gate works with the standard library alone.

## Physical initial-vector contract

For the even-size bipartite cubic benchmarks, let
`sigma(n) = product_s (-1)^(x_s+y_s+z_s)` over occupied sites. In the selected
sector, `sigma(g n) = chi(g) sigma(n)`. With normalized projected basis columns,
the coefficient of the same raw Marshall-sign vector is proportional to
`sigma(r) sqrt(|G|/|G_r|)`. Since ED2 stores
`list_r(r) = d sqrt(|G| |G_r|)`, the equivalent native coefficient is
`sigma(r)/list_r(r)`, followed by global normalization.

The six native reconstruction tests use the two-site-per-axis cube with three
spin flips. This includes genuine uniform duplicate-word factors of eight in
the reflection and full point-group word sets. The complete reconstructed raw
vectors match across the six representations.

## Test-development diagnostic retained

The first Hamiltonian test driver injected an oriented periodic wrap bond
directly into `ham2vec`, bypassing `read_ip`. Production `read_ip` sorts each
bond to `i < j` and reverses the DM coefficients for a reversed pair; the pair
creation/annihilation helpers require this normalized input contract. An
independent one-term-at-a-time check isolated the mismatch to XX, YY, and
Gamma-z terms at the reversed wrap bond. The test driver was corrected to
apply the same input normalization. All physical fixtures, including the
mixed-spin complex-momentum anisotropic cutoff fixture, remain in the final
gate and pass. No production Hamiltonian change was needed. The initial
failure and term-isolation logs are retained in the development evidence.

## Per-vector checkpoint delta

The actual multi-vector test reproduced the initial sidecar-only failure:
write colex vectors 1 and 2, overwrite only vector 1 under lex (also replacing
the shared sidecar), then load the stale colex vector 2 as lex. The first
implementation accepted that read. The final implementation embeds the complete
basis certificate in each `wfN.bin` and passes the rejecting regression in both
convention directions and for a same-lex changed basis. A separately compiled
old-source reproduction and the final 30-step native checkpoint test retain
their exact inputs and logs.

The identity-group shortcut has a supplementary independent check with 105
uniform identity words and 72 raw states. Lex, default colex, and frozen v3
outputs match bit for bit, including norms. Five invalid chunk-option tests
confirm that the shortcut retains option validation. Its evidence is
`identity_delta/audit.json`.
