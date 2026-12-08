# License transition review (proposal)

**Status: proposed; not in effect.** ED2 currently uses the repository's
[MIT license](https://github.com/QS-Cube/ED2/blob/main/LICENSE). The preferred
candidate for a future project-code license is Apache License 2.0
(`Apache-2.0`). Neither this review nor an unreleased version number changes
any existing grant. Do not describe ED2 as Apache-licensed until the scoped
transition has been approved and implemented.

## Why consider Apache-2.0?

The proposal retains permissive redistribution and commercial use while
making the patent grant and its termination conditions explicit. Section 3
of the [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0.html)
covers only patent claims that a contributor can license and that are
necessarily infringed by the relevant contribution alone or in combination
with the work to which it was submitted. It is not a freedom-to-operate
opinion or a blanket license to third-party patents. Section 4 governs
redistribution, preservation of notices and marking modified files. Section 5
addresses intentionally submitted contributions. It does not require
publication of all downstream modifications, academic citation or contributions
back to ED2. It does not establish restrictions on AI training.

## Scope and authority to review

The [MIT terms](https://opensource.org/license/mit) permit sublicensing and
redistribution while requiring the copyright and permission notices to be
retained. A new distribution of a derivative under Apache-2.0 with retained
MIT material is distinct from obtaining a direct Apache-2.0 grant for all
historical project contributions, including any applicable patent grant.
Do not infer the latter from the former. Existing lawful MIT copies remain
available on their existing terms. Do not alter historical tags, archived
source or benchmark receipts.

The current notice is `Copyright (c) 2023 QS-Cube`. Commit authorship, a
maintainer role and the names in `CITATION.cff` do not establish copyright
ownership or patent-licensing authority. Review the original code, later
contributions, institutional rights, relevant funding/collaboration terms,
and authorized patent grants. Record approvals against the specific scope
and revision. Where direct relicensing authority is not established, keep
that material under its valid existing terms, or obtain permission or
replace it following review. Do not claim a uniform Apache grant in that case.

## Inventory and distribution boundaries

Begin with the complete tracked tree and the exact checked Autotools
source distribution. Treat the following separately:

| Material | Review action |
| --- | --- |
| Original ED2 and later numerical contributions | Establish provenance and rights; preserve applicable MIT and other notices |
| Tests, examples, scripts and authored documentation | Confirm their owners and intended scope; do not assume identical rights across categories |
| Autoconf/Automake output and helper files | Preserve their embedded notices and applicable distribution exceptions; do not blanket-relabel them |
| Historical manuals, figures, data and reference outputs | Establish rights separately; retain immutable original evidence |
| External dependencies and optional linked libraries | Record the actual components and terms for each distributed build; do not relicense them as ED2 |

The checked distribution of fork main `7e7e2a7f2c96eedaf922b97eea775adc0bd7b577`
contains 405 declared source inputs and 20 generated build inputs (425 total).
The term "source inputs" in the archive manifest is a build classification,
not a legal ownership finding. The generated files include FSF notices,
GPL-2.0-or-later helper notices with a distribution exception, and the X
Consortium notice in `install-sh`. The source archive excludes some tracked
historical files, so a distribution scan alone cannot qualify the Git tree.
Use the generated-file notices themselves, not the project's top-level
license, to assess those terms.

## Proposed contribution practice

For new contributions, a proposed policy is to ask contributors to confirm
that they are authorized to submit their work under the applicable license,
identify material taken from other sources with its license and origin, and
preserve notices. Employer or institutional permission may be needed.
Consider the unmodified [Developer Certificate of Origin 1.1](https://developercertificate.org/)
and signed-off commits for future changes. A sign-off is not an assignment
of copyright, retrospective consent or proof of institutional patent rights.
Any adoption of DCO, contribution agreement or automated enforcement needs
separate review. No new contributor terms are imposed by this proposal.

## Transition gates

1. Freeze the reviewed MIT baseline and inventory source, generated files,
   documentation, historical material and dependencies. Retain old license
   texts and notices byte-for-byte where applicable.
2. Resolve the scope and approvals with the relevant rights holders and
   institutions. Choose a direct Apache-2.0 project-code grant or a clearly
   documented mixed-license derivative distribution, as authorized. If the
   scope is unresolved, retain MIT and do not publish a new license claim.
3. In a separate approved implementation PR, use the unmodified Apache 2.0
   text, preserve required legacy/third-party notices, add an accurate
   `NOTICE` if appropriate, and record SPDX expressions only after reviewing
   file-level applicability. Do not invent copyright holders or blindly
   insert SPDX headers. Confirm treatment of third-party build helpers.
4. Update `CITATION.cff`, README, site, release notes, contribution guidance,
   and distribution manifests consistently with the actual reviewed scope.
   Ensure source and binary packages carry the required license/notice files.
   Check the journal software archive and separate data/manuscript rights.
5. Verify the exact approved source with the
   [release qualification gates](release-qualification.md), including native
   tests, full ex9, documentation and unpacked source archive. Validate
   notice retention and license metadata in the actual archive. Record
   the final SHA and checksums; publish only after authorization.

This review is a technical plan, not a legal opinion, a rights clearance or
an affiliation with the Apache Software Foundation.
