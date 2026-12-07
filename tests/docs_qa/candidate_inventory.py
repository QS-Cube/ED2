#!/usr/bin/env python3
"""Record immutable Git candidate/upstream inputs without publishing or fetching."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo)] + list(args))


def resolve(repo, ref):
    return git(repo, "rev-parse", "--verify", "--end-of-options",
               ref + "^{commit}").decode("ascii").strip()


def files_at(repo, sha):
    files = []
    for record in git(repo, "ls-tree", "-r", "-z", sha).split(b"\0"):
        if not record:
            continue
        metadata, path = record.split(b"\t", 1)
        mode, kind, blob = metadata.decode("ascii").split()
        if kind != "blob":
            raise ValueError("Unsupported non-blob entry: " + path.decode("utf-8"))
        files.append({"path": path.decode("utf-8"), "mode": mode,
                      "git_blob": blob})
    blobs = sorted(set(row["git_blob"] for row in files))
    data = subprocess.check_output(
        ["git", "-C", str(repo), "cat-file", "--batch"],
        input=("\n".join(blobs) + "\n").encode("ascii"))
    position, metadata = 0, {}
    for expected in blobs:
        end = data.index(b"\n", position)
        identity, kind, length = data[position:end].decode("ascii").split()
        if identity != expected or kind != "blob":
            raise ValueError("Unexpected git cat-file response")
        size = int(length)
        content = data[end + 1:end + 1 + size]
        if len(content) != size or data[end + 1 + size:end + 2 + size] != b"\n":
            raise ValueError("Truncated git blob")
        metadata[expected] = {"bytes": size,
                              "sha256": hashlib.sha256(content).hexdigest()}
        position = end + 2 + size
    if position != len(data):
        raise ValueError("Extra git cat-file response data")
    for row in files:
        row.update(metadata[row["git_blob"]])
    return files


def category(path):
    if path.startswith("source/") and path.endswith(".f90"):
        return "numerical_fortran"
    if path.startswith("tests/"):
        return "tests_and_audits"
    if path.startswith("docs/"):
        return "documentation"
    if path.startswith(".github/workflows/"):
        return "ci_workflows"
    if path.startswith("scripts/"):
        return "analysis_scripts"
    if path.startswith("examples/ref_data/"):
        return "historical_reference_fixtures"
    if path.startswith("script_") or path.startswith("input/"):
        return "example_generators_and_inputs"
    return "build_metadata_or_other"


def audit(repo, candidate_ref, upstream_ref):
    candidate = resolve(repo, candidate_ref)
    files = files_at(repo, candidate)
    head = resolve(repo, "HEAD")
    dirty = git(repo, "status", "--porcelain=v1", "--untracked-files=normal").decode("utf-8").splitlines()
    result = {
        "schema_version": 1,
        "status": "PASS",
        "scope": "immutable committed Git tree and optional upstream diff inventory only",
        "candidate_commit": candidate,
        "candidate_tree": git(repo, "rev-parse", candidate + "^{tree}").decode("ascii").strip(),
        "working_head": head,
        "working_tree_matches_candidate": head == candidate and not dirty,
        "working_tree_status": dirty,
        "tracked_entries": len(files),
        "categories": dict(sorted(Counter(category(row["path"]) for row in files).items())),
        "files": files,
        "release_qualified": False,
        "publication_performed": False,
        "not_checked": [
            "native application and solver results",
            "compiler and BLAS/LAPACK backend CI at candidate_commit",
            "independently unpacked source-distribution build and byte identity",
            "fresh full ex9 observables at candidate_commit",
            "final PRESTO scaleup archive and scientific claim qualification",
            "actual release date, tag publication, archival DOI, deployed documentation",
        ],
    }
    if upstream_ref:
        upstream = resolve(repo, upstream_ref)
        delta = git(repo, "diff", "--no-renames", "--name-status", "-z",
                    upstream, candidate).split(b"\0")
        if delta[-1] == b"":
            delta.pop()
        if len(delta) % 2:
            raise ValueError("Unexpected name-status diff response")
        changed = [{"change": delta[i].decode("ascii"),
                    "path": delta[i + 1].decode("utf-8"),
                    "category": category(delta[i + 1].decode("utf-8"))}
                   for i in range(0, len(delta), 2)]
        ancestor = subprocess.call(["git", "-C", str(repo), "merge-base",
                                    "--is-ancestor", upstream, candidate])
        if ancestor not in (0, 1):
            raise ValueError("Could not establish upstream ancestry")
        result["upstream_comparison"] = {
            "upstream_commit": upstream,
            "upstream_is_ancestor": ancestor == 0,
            "changed_paths": changed,
            "changed_categories": dict(sorted(Counter(row["category"] for row in changed).items())),
            "diffstat": git(repo, "diff", "--stat", upstream, candidate).decode("utf-8"),
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--candidate-ref", default="HEAD")
    parser.add_argument("--upstream-ref", help="Already-local upstream commit/ref; this script never fetches")
    parser.add_argument("--json-out", type=Path, required=True)
    args = parser.parse_args()
    try:
        result = audit(args.repo.resolve(), args.candidate_ref, args.upstream_ref)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        result = {"status": "FAIL", "error": str(error), "release_qualified": False,
                  "publication_performed": False}
    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.json_out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if result["status"] == "PASS":
        print("ED2_CANDIDATE_INVENTORY_PASS commit={} files={} release_qualified=false".format(
            result["candidate_commit"], result["tracked_entries"]))
    else:
        print(json.dumps(result, indent=2, sort_keys=True), file=sys.stderr)
    return int(result["status"] != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
