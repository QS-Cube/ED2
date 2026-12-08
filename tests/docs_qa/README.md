# Built documentation and candidate-input checks

These tools preserve machine-readable evidence for three different questions:
whether the generated site links correctly, whether its equations and mobile
navigation actually work in Chromium, and which immutable Git files belong to
a prospective release. None publishes a release or qualifies a physics result.

## Static site check

Build with the pinned documentation dependencies, then check every generated
HTML page and internal target:

```bash
python -m pip install -r docs/requirements.txt
mkdocs build --strict --site-dir /tmp/ed2-site
python tests/docs_qa/check_site.py \
  --site /tmp/ed2-site --json-out /tmp/ed2-docs-static.json
```

The checker covers local links, fragment identifiers, stylesheets/scripts/image
targets, unique IDs, all 32 preserved theory anchors and their new destinations,
and the four theory chapters' minimum display-equation counts. It resolves the
publication path from the homepage canonical URL, including MkDocs' absolute
links in `404.html` under `/en/latest/`. External URLs are reported as unchecked;
an HTTP link to a paper is not validated by this command.

## Chromium and MathJax check

On a CI runner or workstation with browser installation available:

```bash
python -m pip install playwright==1.62.0
python -m playwright install --with-deps chromium
npm install --prefix /tmp/ed2-docs-browser --no-audit --no-fund mathjax@3.2.2
python tests/docs_qa/check_browser.py \
  --site /tmp/ed2-site \
  --mathjax-es5 /tmp/ed2-docs-browser/node_modules/mathjax/es5 \
  --json-out /tmp/ed2-docs-browser.json
```

The script creates a loopback HTTP server, launches Chromium, visits every
page containing math plus required theory/application/user pages, and waits for
MathJax startup. Every math container in the main content must have a rendered
`mjx-container`; MathJax errors and uncaught JavaScript errors fail the check.
At a 390-pixel mobile viewport it opens the navigation drawer and follows links
within both the theory and application sections. The report records the browser,
Playwright and MathJax versions, hashes of the tested HTML and loaded MathJax
assets, and the per-page math counts.

The local pinned MathJax assets are served by request interception at the
existing configured CDN URL. This exercises the generated site's real
`mathjax.js` configuration, markup, styles and navigation while keeping the
test independent of CDN availability. External webfonts are blocked and the
browser uses font fallbacks. This mode **does not validate the live CDN or the
deployed Read the Docs site**. Omitting `--mathjax-es5` performs a separate
live-CDN rendering check of the same local HTML; it still does not inspect a
deployed site. An unavailable browser/dependency/network returns failure and
must not be reported as a rendered-site pass.

`--executable-path /absolute/path/to/chromium` can select an already-installed
Chromium. It does not download or bypass installation/access restrictions.

## Immutable release-candidate inventory

```bash
python tests/docs_qa/candidate_inventory.py \
  --repo . --candidate-ref HEAD \
  --upstream-ref 2bf0ea851170b4ec25b445d73cce07828005b862 \
  --json-out /tmp/ed2-candidate-inventory.json
```

Use the actual reviewed upstream commit when that branch changes. Both refs
must already exist locally. The collector reads committed blobs directly from
Git, records every file's Git mode/blob ID/size/SHA-256 and an optional upstream
diff, and separately records whether the working tree matches the snapshot.
Uncommitted work is not silently folded into an immutable candidate. A `PASS`
means the inventory was collected; `release_qualified` always remains `false`.
The collector performs no fetch, branch update, merge, tag or release action.

See [the candidate plan](../../docs/reference/release-candidate-plan.md) and
[release qualification](../../docs/reference/release-qualification.md) for the
separate source-archive, backend, scientific and publication evidence.

## Frozen-candidate CI receipt collection and offline readback

For an already frozen candidate, manually dispatch the eight workflows in
the candidate plan using the authorized fork or upstream repository.
Choose a fresh completed first attempt for each workflow. Save a JSON object
mapping the exact eight workflow filenames (including `.yml`) to their
integer Actions run IDs in `/tmp/ed2-runs.json`. The contract is listed in
`candidate_ci_receipt.py`; do not mix runs from different branches or
checkouts. Re-dispatch a failed run rather than using a rerun attempt for
this conservative first-attempt collector.

With an authenticated GitHub CLI, the actual frozen candidate already
present in the local Git object database, and shell variables
`repository`, `candidate_ref`, `candidate_sha` and `candidate_tree`
set to the reviewed repository, branch and full commit/tree IDs:

```bash
python3 -B tests/docs_qa/candidate_ci_receipt.py \
  --repository "$repository" --branch "$candidate_ref" \
  --commit "$candidate_sha" --tree "$candidate_tree" \
  --runs /tmp/ed2-runs.json --git-repo . \
  --bundle /tmp/ed2-ci-receipts --report /tmp/ed2-receipt-report.json \
  --collect
```

This makes only read-only GET requests through `gh api`. It preserves
run/job/artifact API responses, job logs and original ZIPs in a fresh
directory, then audits the retained bytes. It rejects non-dispatch events,
rerun attempts, wrong checkout identities, incomplete or unsuccessful
jobs, missing or duplicate artifacts, and digest/ZIP CRC mismatches.
The first logged checkout SHA and the actual upload ID/digest must match;
later checkouts of frozen comparison sources cannot substitute for the
candidate. It also verifies all declared tarball source bytes and
executable modes against the local committed tree and the generated
manifest, plus the complete ex9 file hash list, source snapshots, saved
binaries, comparison receipt and both correlation outputs.

To audit the same preserved directory offline, repeat the command without
`--collect` and with a fresh report filename. This does not require access
to Actions after the original evidence expires. The collector never
overwrites a bundle or report. On failure, keep the partial evidence and
use a fresh directory for a new collection.

The success report is **receipt integrity only**: it always sets
`release_qualified=false` and `publication_performed=false`. It neither
proves independent physics for every artifact nor authorizes a license,
release date, public tag, upstream integration or deployed documentation.
A local bundle can be modified; preserve original API/log snapshots and
artifacts under the publication evidence process. Review scientific
outputs and applicable approval gates separately. If Actions changes
its log or artifact contract, the verifier must be reviewed rather than
silently weakening a check.

Run the offline synthetic positive/negative tests without network access:

```bash
python3 -B tests/docs_qa/test_candidate_ci_receipt.py
```
