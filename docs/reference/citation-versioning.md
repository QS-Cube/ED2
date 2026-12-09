# Citation and Versioning

Record the exact source revision used for a calculation. A branch name such
as `main`, the Read the Docs label `latest`, and a successful documentation
build each identify different things; none alone fixes the executable used
to produce a scientific result.

## Current citation

For the published ED2 v1.0.0 source, cite the version-specific software DOI:

> H. Ueda, D. Yamamoto, T. Shimokawa, ED2 (QS³-ED2): Exact Diagonalization
> for Quantum Spin Systems, version 1.0.0, Zenodo (2026).
> [10.5281/zenodo.24989283](https://doi.org/10.5281/zenodo.24989283).

| Identity | Value |
| --- | --- |
| GitHub release | [v1.0.0](https://github.com/QS-Cube/ED2/releases/tag/v1.0.0) |
| Source commit | `1514a1e9917943b5790d9f7fb938dbc11e7c3c80` |
| Version-specific DOI | [10.5281/zenodo.24989283](https://doi.org/10.5281/zenodo.24989283) |
| Concept DOI (all versions) | [10.5281/zenodo.24989282](https://doi.org/10.5281/zenodo.24989282) |
| GitHub publication | 2026-12-08 21:45:56 UTC (2026-12-09 06:45:56 JST) |
| Zenodo publication date metadata | 2026-12-08 (UTC release date) |

The Zenodo record preserves the exact qualified Autotools source tarball,
its checksum and its source manifest. The repository's
[CITATION.cff](https://github.com/QS-Cube/ED2/blob/main/CITATION.cff)
describes the published release; the DOI does not identify subsequent
development commits. The tag and original archive are not modified to add
a DOI retrospectively.

For another checkout or unpublished work, record the complete Git commit
used to build the executable:

```bash
git rev-parse HEAD
git status --short
```

If there are local changes, archive the patch and modified source files;
a commit hash alone does not describe a modified executable. Keep the
build log and compiler flags with the calculation results. Do not label
historical benchmark results as runs of v1.0.0 unless their source matches.

## Tags, releases, and documentation versions

The official [v1.0.0 release](https://github.com/QS-Cube/ED2/releases/tag/v1.0.0)
now identifies a fixed source commit. Check the current
[tags](https://github.com/QS-Cube/ED2/tags) and
[releases](https://github.com/QS-Cube/ED2/releases) before citing a release.
The `latest` documentation follows the configured development branch;
`stable` may move to a newer release. Neither label is immutable.

For a reproducible documentation/source comparison, record:

- the source commit used to build ED2;
- the Read the Docs build number and its checked-out commit;
- the documentation URL and the date consulted;
- any local source or documentation changes.

The [Read the Docs build history](https://app.readthedocs.org/projects/ed2/builds/)
provides the build's commit and command output. A successful build proves
that documentation was generated; numerical validation requires the
tests and reference calculations described in the user guide.

## Intended release policy

The intended naming convention for future releases is
`vMAJOR.MINOR.PATCH`:

| Component | Intended meaning |
|---|---|
| MAJOR | Changes incompatible with earlier documented input or behavior |
| MINOR | New features compatible with the previous public interface |
| PATCH | Compatible bug fixes, performance changes, or documentation fixes |

The first software version `v1.0.0` follows this scheme. Its tag, when
published, must identify the frozen, tested source commit with corresponding
documentation, verification evidence, and archive. A merge to `main`
alone does not complete that process.

For the full release gate, including the expensive cubic benchmark, see
[Release qualification and ex9 validation](release-qualification.md).
Check metadata using `python3 tests/check_release_metadata.py`. Development
may omit both fields; a version-only candidate returns `release_candidate`.
The final versioned source includes both `version` and the actual
`date-released`. Run `python3 tests/check_release_metadata.py --release-tag
v1.0.0` against the frozen final commit, and rerun all GNU/Intel/archive
checks on that *same* source tree. The tag-specific check rejects missing
release dates or mismatched versions. A passing check proves metadata
consistency, not that publication has actually occurred.

## Archival software DOI and article citation

The [v1.0.0 Zenodo archive](https://doi.org/10.5281/zenodo.24989283) is published. Use its
version DOI for reproducibility, and the concept DOI only when referring to
the software project across versions. Retain the source commit in either case.

A software-archive DOI and a journal-article DOI identify different works.
If an ED2 article is published, use its actual bibliographic metadata in
addition to the versioned software citation. The software DOI does not imply that a CPC article has been published.

## Reproducibility checklist

For published calculations, retain:

- source revision, local patch if any, and executable checksum;
- compiler version, compilation flags, BLAS/LAPACK implementation and ABI;
- operating system, processor, OpenMP and BLAS thread settings;
- all input and interaction files, including solver and symmetry parameters;
- enabled `ED2_*` options and the Hamiltonian-cache diagnostics;
- complete solver logs, convergence/residual checks, and output files;
- commands and results for the regression tests and independent reference
  calculations relevant to the model.

Historical timings and figures require their own source revision,
hardware, inputs, scripts, and raw data. A current successful build does
not retroactively establish that provenance.
