# Preparing the next release candidate

The scientific documentation, application recipes, reproducible figure
tools and final PRESTO scaleup results are qualified with distinct evidence.
Attach each review and native computation to its immutable source and inputs
when preparing a candidate.

This plan builds on [release qualification](release-qualification.md). It does
not change the approved version, release date, tag, published repository or
existing historical reference files. The proposed
[Apache-2.0 transition](license-transition.md) is a separate prepublication
review; do not change the effective license without scope and authorization.

## Define the candidate by its files

The independently reviewed documentation baseline is the development-fork
merge [`e1decf7fe76f684e393173d1282add5916e312f7`](https://github.com/ueda1984/ED2/commit/e1decf7fe76f684e393173d1282add5916e312f7).
The upstream comparison baseline for this preparation is
[`2bf0ea851170b4ec25b445d73cce07828005b862`](https://github.com/QS-Cube/ED2/commit/2bf0ea851170b4ec25b445d73cce07828005b862).
These are historical immutable references, not assertions about either branch's
future head. Record the actual candidate and reviewed upstream commits when
preparing integration:

```bash
python tests/docs_qa/candidate_inventory.py \
  --repo . --candidate-ref HEAD \
  --upstream-ref 2bf0ea851170b4ec25b445d73cce07828005b862 \
  --json-out /tmp/ed2-candidate-inventory.json
```

The inventory contains complete committed file hashes and the categorized
upstream diff. Its `working_tree_matches_candidate` field is false if local
edits or untracked files are present. Its `release_qualified` field remains
false even for a successfully collected inventory. This prevents a source
inventory from being mistaken for a successful build, a physics validation or
an actual release.

## Evidence that can be prepared now

| Deliverable | Concrete evidence to retain | What it establishes |
| --- | --- | --- |
| Native application recipes | Generated inputs, compiler/executable provenance, independent reference values, native outputs and comparison JSON | The documented small mixed-spin and source-response inputs execute and agree for the tested cases |
| Reproducible publication figures | Input JSON/CSV hashes, aggregation commands, vector figures and manifest | The figures are regenerated from the identified audited measurements with consistent units and captions |
| Built documentation | Strict MkDocs log and `check_site.py` JSON | Internal destinations, all 32 legacy theory anchors and required mathematical markup are present |
| Rendered documentation | `check_browser.py` JSON with Chromium/Playwright/MathJax versions | Actual formula rendering and mobile drawer navigation on the local built site |
| Source candidate | `candidate_inventory.py` JSON | Exact committed files and their difference from the reviewed upstream snapshot |

Run the documentation checks with the commands in
[`tests/docs_qa/README.md`](https://github.com/ueda1984/ED2/tree/main/tests/docs_qa).
The pinned local MathJax mode gives repeatable browser evidence. It does not
establish live CDN availability or a successful versioned Read the Docs
deployment; those are separately observed publication checks.

## Preserve the distinction between completed evidence and pending results

The [recorded lex capacity results](../vp/lex-capacity-results.md) qualify
campaign `31700` for its stated basis/H-action scope. The final
[scaleup archive](../vp/lex-scaleup-results.md) separately establishes all
eight `31702` cases and the retained native residual, normalization and
Rayleigh checks for four eigensolves, including $L=52$. The completed archive
replaces the earlier progress-only information. The absence of saved large
eigenvectors, checkpoint/observable steps and independent performance repeats
remains explicit. A reported Ritz-energy change or a small residual alone
does not identify the lowest eigenvalue.

The historical 1000-site ex9 audit and the
[completed PRESTO job 31877](release-qualification.md#completed-presto-full-ex9-audit-8-december-2026)
qualify their recorded source snapshots, not a future tag. Job 31877 used
the exact fork commit `954e3e20cdf36a0737915d773a043842bf4d7e70`
with both correlation formats and independent dimension/observable checks.
A fresh final-candidate ex9 qualification needs both complete correlation
files. The dedicated
[`ex9-reproduction.yml`](https://github.com/ueda1984/ED2/blob/main/.github/workflows/ex9-reproduction.yml)
workflow computes the full example with GNU 14, OpenMP 2 and BLAS 1 and
retains the immutable checkout, configured build, executable bytes, all
inputs, both correlation files and comparison receipt. Its final artifact
must be inspected before claiming success. It uses the existing wrapper,
which can also be run in a clean compute checkout:

```bash
sh tests/run_ex9_reproducibility.sh
```

Set the scheduler resources and OpenMP/BLAS settings as described in the
[full ex9 procedure](release-qualification.md#how-to-complete-the-1000-site-ex9-verification).
Do not run it inside a directory containing previous observable files.

## Freeze and check the distributable source

Once the source and metadata are final, qualify the exact commit and archive
using the existing checks. From a clean build checkout of that commit:

```bash
autoreconf -vfi
./configure FC=gfortran FCFLAGS='-O2 -fopenmp'
make -j2
make distcheck
make dist
python tests/check_release_metadata.py --release-tag v1.0.0
python tests/release_archive_preflight.py \
  --archive qs3-ed2-1.0.0.tar.gz \
  --expected-commit "$(git rev-parse HEAD)" \
  --release-tag v1.0.0 \
  --json-out /tmp/ed2-release-source-manifest.json
```

`make distcheck` tests an independently unpacked source distribution. The
preflight compares all declared authored files with the commit and separately
checks the generated Autotools files; it records the tested archive's SHA-256.
The metadata check verifies consistent values, not whether the planned date
is the actual publication date. Review that date before final qualification.
Retain and publish the byte-identical tested tarball rather than regenerating
an unverified copy after the final check.

The final candidate also needs its GNU 13/14, Intel ifx/LP64 oneMKL, independent
physics and documentation jobs recorded at that same commit. A green workflow
on an earlier commit or a successful documentation-only build cannot replace
those backend results. Changes made after qualification require the affected
checks on the new immutable candidate.

## Integration and publication remain separate actions

The development fork can hold the reviewed candidate, exact artifacts and
upstream diff while maintainer integration is prepared. Updating
`QS-Cube/ED2`, choosing the actual publication date, publishing a Git tag or
GitHub Release, and activating versioned documentation are separate actions
under the appropriate repository authority. Record their observed outcomes
after completion. Add an archival DOI only after it has actually been issued.
