# Verified compiler and BLAS/LAPACK backends

These are tested configurations of **development source**, not a formal release or a promise of universal portability.

| Platform | Compiler / LP64 libraries | Verified evidence |
| --- | --- | --- |
| Ubuntu 24.04 | GNU Fortran 13 + OpenBLAS/LAPACK | [Independent physics, complex BLAS and CSR CI](https://github.com/QS-Cube/ED2/actions/runs/44547996637) at `e56c33d5d3c41ef9391bf5874133fb4dda262c20` |
| Ubuntu 24.04 | GNU Fortran 14 + OpenBLAS/LAPACK | Same [CI](https://github.com/QS-Cube/ED2/actions/runs/44547996637) and source commit |
| Debian 13 | GNU Fortran 14.2 + system BLAS/LAPACK | [Full ex9 reproduction](release-qualification.md#completed-two-environment-ex9-audit-19-november-2026) including all nine two-body pairs |
| Ubuntu 24.04 | **Intel ifx 2026.2.0** + **oneMKL 2026.2, sequential LP64** | [Official-main ifx CI run #44547996336](https://github.com/QS-Cube/ED2/actions/runs/44547996336) at `e56c33d5d3c41ef9391bf5874133fb4dda262c20`: 49/49 independent physics at 1 thread, 49/49 at 4 threads, 8/8 native checks, typed ZHEEVR, CSR/dense-H, 12 partial-cache cases, `make distcheck` |

The Intel executable dynamically linked `libmkl_intel_lp64.so.3`,
`libmkl_sequential.so.3` and `libmkl_core.so.3`; no OpenBLAS was used.
Intel test build: `FC=ifx`, `FCFLAGS="-O2 -qopenmp -fp-model precise -qmkl=sequential"`, `--with-lapack=mkl`.

The Intel evidence does **not** cover a new full 1000-site ex9 computation,
ILP64, GPU offload, or other untested CPUs, systems, or scientific inputs.
GNU's two-environment ex9 agreement uses the same numerical implementation,
not an independent implementation.

## Independent little-group qualification (8 December 2026)

The development-fork [PR #83](https://github.com/ueda1984/ED2/pull/83)
completed the extended native little-group audit on PR merge checkout
`e98e0ef36acf5a7e9bbbfa023381184b125a2662`. Its subsequent integration
commit
[`3b01722e3f96323dc33de217da4783f2c6349935`](https://github.com/ueda1984/ED2/commit/3b01722e3f96323dc33de217da4783f2c6349935)
has the identical Git tree `37552ea88a606b43596bc17d0517310fa85aecf2`,
as checked from both commit objects. The two commits are distinct.
This is a completed development-source qualification, not a versioned
release.

The [audit script at that checkout](https://github.com/ueda1984/ED2/blob/e98e0ef36acf5a7e9bbbfa023381184b125a2662/tests/audit_pointgroup_spectra.py)
(blob `ffa0f6f1a3ee117151bdb9ceb7e0139830312c7a`) constructs
the fixed-population spin-half XXZ Hamiltonian independently in the
raw bit-mask space. It verifies exact one-dimensional character traces,
group closure and character compatibility, bond invariance, representative
ranks and normalization, full checkpoint metadata, and returned-vector
orthogonality and residuals. Both colex and lex representative conventions
and requested OpenMP counts 1 and 4 are used; BLAS is configured for one
worker. All cases are small enough for independent dense references.

| Compiler (Ubuntu 24.04) | Dense solves | Iterative solves | Expected empty-sector rejections | Maximum dense residual norm | Maximum iterative residual norm |
| --- | ---: | ---: | ---: | ---: | ---: |
| GNU Fortran 13.3.0 | 120 | 24 | 4 | 1.775e-14 | 9.525e-9 |
| GNU Fortran 14.2.0 | 120 | 24 | 4 | 1.775e-14 | 1.516e-8 |
| Intel ifx 2026.2.1 | 120 | 24 | 4 | 1.445e-14 | 1.408e-8 |
| Total / maximum | 360 | 72 | 12 | 1.775e-14 | 1.516e-8 |

All 444 native attempts met their expected outcomes, including 12
intentional rejections (not eigensolves); 84 additional spectral
decomposition checks passed. Per compiler, 31 sector fixtures give
124 dense attempts (including four empty-sector checks), and three
resolved A1 fixtures give 24 additional iterative solves. ALG=1 returns
one vector and ALG=2 returns two in these iterative tests. ALG=3 returns
all eigenvectors in the nonempty sectors. All residual norms above are
computed after expanding the saved native coefficients into the
independent raw-space basis, in the fixture's energy units. The dense
residual threshold was 5e-9, and the iterative residual threshold was
2e-6; the native iterative diagnostic must also agree with the
independent residual to within 1e-10. These thresholds are external
regression criteria, not solver stopping conditions or general
ground-state inclusion certificates.

The ring inversion and square-lattice X-point spectra decompose completely
into the tested real one-dimensional sectors. For the 4x4 three-flip
Gamma and M sectors, the omitted two-dimensional-irrep contribution
has dimension 14 (seven paired levels counting multiplicities); this
is checked as the spectral complement, not a native solution of the
C4v E irrep.

The GNU builds used `-O2 -fopenmp`. The new Intel job used ifx
2026.2.1 (20261118), oneMKL 2026.2 (APT 2026.2.2-7),
`-O2 -qopenmp -fp-model precise -qmkl=sequential`, and
`--with-lapack=mkl`; the linkage log confirms
`libmkl_intel_lp64.so.3`, `libmkl_sequential.so.3` and
`libmkl_core.so.3`. The earlier ifx 2026.2.0 evidence above remains
a distinct source/compiler record.

### Qualification receipts

The following job logs contain the exact `POINTGROUP_NATIVE_PASS` and
`POINTGROUP_EXTENDED_PASS` summaries. The Intel workflow also checks out
an older revision in a separate worktree for a distinct frozen scaleup
test; that is not the source of the little-group run.

| Compiler | Workflow/job | Evidence artifact ID |
| --- | --- | ---: |
| GNU 13 | [47981281527 / 147190925077](https://github.com/ueda1984/ED2/actions/runs/47981281527/job/147190925077) | 16132493325 |
| GNU 14 | [47981281527 / 147190925451](https://github.com/ueda1984/ED2/actions/runs/47981281527/job/147190925451) | 16132631742 |
| Intel ifx | [47981281326 / 147190925240](https://github.com/ueda1984/ED2/actions/runs/47981281326/job/147190925240) | 16132417030 |

The artifact SHA-256 values reported by the GitHub Actions API on
8 December 2026 are:

- GNU 13: `9a19c1b714f38009bea48e2a4596c8e61425b31af8d8327dba971a80ee02c679`
- GNU 14: `59f440c56242e3c385a7138017c5097bc4cbab0e3e06f3b43ad941971dad`
- Intel ifx: `b6caf3d8d36b47a5b27af2d427bfe0f5c685087b844c3442287b2c5ed04ae94a`

These are server-reported artifact digests, not independent local rehashes.
The retained CI logs support the summary; the artifact ZIP contents have
not been independently downloaded and re-audited for this documentation
update. CI artifacts are time-limited; preserve the logs and artifacts
in the publication evidence archive before expiry. The independent test
itself is included in the distributable source and can be rerun:

```bash
python3 -B tests/audit_pointgroup_spectra.py \\
  --exe "$PWD/source/QS3ED2" --output /tmp/ed2-pointgroup-audit
```

Use a fresh output directory, NumPy and the native executable built
from the intended checkout.

### Relationship to PRESTO performance measurements

The retained Stage 14 job 31851, wk_dim job 31789 and fixed-CSR/H-action
job 31838 all identify frozen source
`138162edcf22b88eb997201a97bd1e86f2555327` in their provenance records.
The full PRESTO ex9 job 31877 identifies
`954e3e20cdf36a0737915d773a043842bf4d7e70`. Git comparisons from each of
these two source commits to the integrated little-group snapshot
`3b01722e3f96323dc33de217da4783f2c6349935` show that the only changed
numerical source file under `source/` is `state_lists.f90` (31 lines
added and six removed, the initial counting-table allocation guard in
PR #81). The later little-group tests change no numerical Fortran.
The guard checks explicit array payload and allocation status; it
does not establish performance equivalence. Keep all PRESTO results
at their measured source revisions rather than relabeling them as
measurements of this later snapshot. A final-release source and any
new timing claims require their own qualification.

## Release-source archive integrity (no release is created)

Before naming a public release, freeze and review the target commit.
Run `make distcheck && make dist`, followed by:

```bash
python3 tests/release_archive_preflight.py \
  --archive qs3-ed2-X.Y.Z.tar.gz \
  --expected-commit "$(git rev-parse HEAD)" \
  --json-out source-archive-manifest.json
```

Use the actual archive filename, not `X.Y.Z`. When release metadata is
approved, add `--release-tag vX.Y.Z` to check consistency with `AC_INIT` and
`CITATION.cff`. The script checks all declared release inputs (including
every numerical module, test, example input and documentation page) against
the frozen Git source. Generated Autotools inputs are checked separately
against the build tree and included in the manifest. It rejects missing,
modified or unclassified archive members. The earlier 19 November preflight
checked only twelve selected files; its PASS did not certify archive
completeness. This does not make a tag, assign a DOI,
or substitute for independent numerical regression tests.

See [Release qualification](release-qualification.md) for the full release gate.
