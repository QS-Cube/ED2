#!/usr/bin/env python3
"""Collect and audit frozen-candidate Actions receipts, without publishing.

Only fresh workflow_dispatch attempts are accepted. No dispatch, checkout,
tag, release, push or merge is performed. The offline audit checks the saved
API responses, logs and artifact bytes, not the authenticity of a forged
local bundle or the independent correctness of every native calculation.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import re
import stat
import subprocess
import sys
import tarfile
import zipfile

from candidate_inventory import files_at, git, resolve

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from release_archive_preflight import source_paths, GENERATED_DIST

# Exact job/artifact pairs from the eight reviewed workflow definitions.
CONTRACT = {
    "main-generic-csr.yml": {
        "main + complex CSR exact physics (gfortran-{})".format(n):
        "main-generic-complex-csr-gnu{}".format(n) for n in (13, 14)},
    "main-csr-direct.yml": {
        "Physical direct CSR exact H*x and memory (GNU{})".format(n):
        "direct-complex-csr-gnu{}".format(n) for n in (13, 14)},
    "main-csr-release.yml": {
        "Complete CSR H-vector triplet equivalence (gfortran-{})".format(n):
        "main-csr-release-gnu{}".format(n) for n in (13, 14)},
    "certified-lex-basis.yml": {
        "certified-lex ({})".format(n):
        "certified-lex-gnu-{}".format(n) for n in (13, 14)},
    "intel-oneapi-ifx-mkl.yml": {
        "oneAPI ifx + oneMKL LP64 (Ubuntu 24.04)":
        "intel-ifx-oneapi-mkl-lp64-evidence"},
    "ed2-docs-qa.yml": {
        "build-docs": "ed2-docs-static-evidence",
        "Local documentation rendering with pinned MathJax": "ed2-docs-browser-evidence",
        "Audited evidence tables and publication figure generation": "ed2-audited-evidence-figures"},
    "release-readiness.yml": {
        "Citation and archived ex9 integrity (no ex9 compute)": "ed2-ex9-archived-reference-check",
        "Standalone GNU source-distribution reproducibility": "ed2-checked-gnu-source-distribution"},
    "ex9-reproduction.yml": {
        "Full ex9 energy and both correlation files (GNU 14)": "ed2-ex9-candidate-gnu14"},
}
EX9_FILES = ("eigenvalues.dat", "local_mag.dat", "two_body_cf_xyz.dat", "two_body_cf_z+-.dat")
EX9_EXTRA_SOURCE = (
    "input/input.dat", "script_cubic_sp_HB/mk_input.f90",
    "script_cubic_sp_HB/input_param.dat", "script_cubic_sp_HB/list_ij_cf.dat",
    "script_cubic_sp_HB/run.sh", "tests/run_ex9_reproducibility.sh",
    "tests/verify_ex9.py", "tests/scientific_applications/capture_build.py",
    ".github/workflows/ex9-reproduction.yml",
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique_object(pairs):
    obj = {}
    for key, value in pairs:
        require(key not in obj, "Duplicate JSON key: " + key)
        obj[key] = value
    return obj


def loads(data):
    return json.loads(data, object_pairs_hook=unique_object)


def read_json(path):
    return loads(path.read_bytes())


def write_json(path, data):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def hash_stream(stream):
    h = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        h.update(block)
    return h.hexdigest()


def file_digest(path):
    with path.open("rb") as stream:
        return hash_stream(stream)


def positive_int(value):
    return type(value) is int and value > 0


def check_request(request):
    require(re.fullmatch(r"[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+", request["repository"]),
            "Expected owner/repo")
    require(request["branch"] and not request["branch"].startswith("refs/"),
            "Specify a branch name, not refs/...")
    for key in ("commit", "tree"):
        require(re.fullmatch(r"[0-9a-f]{40}", request[key]), "Expected full " + key)
    runs = request["runs"]
    require(isinstance(runs, dict) and set(runs) == set(CONTRACT), "Require exactly eight workflow IDs")
    require(all(positive_int(value) for value in runs.values()) and len(set(runs.values())) == 8,
            "Run IDs must be distinct positive integers")


def index_response(data, key):
    rows = data[key]
    require(isinstance(rows, list) and data["total_count"] == len(rows),
            "Incomplete API response: " + key)
    result = {row["name"]: row for row in rows}
    require(len(result) == len(rows), "Duplicate " + key + " name")
    return result


def successful(row):
    return row.get("status") == "completed" and row.get("conclusion") == "success"


def check_metadata(request, workflow, run, job_response, artifact_response):
    run_id = request["runs"][workflow]
    expected_path = ".github/workflows/" + workflow
    require(run["id"] == run_id and run["repository"]["full_name"] == request["repository"] and
            run["head_repository"]["full_name"] == request["repository"],
            "Wrong run/repository: " + workflow)
    require(run["path"] in (expected_path, expected_path + "@refs/heads/" + request["branch"]),
            "Wrong workflow path: " + workflow)
    require(run["head_sha"] == request["commit"] and run["head_branch"] == request["branch"],
            "Wrong run commit/branch: " + workflow)
    require(run["event"] == "workflow_dispatch" and run["run_attempt"] == 1 and successful(run),
            "Require a fresh completed successful manual dispatch: " + workflow)
    jobs = index_response(job_response, "jobs")
    artifacts = index_response(artifact_response, "artifacts")
    require(set(jobs) == set(CONTRACT[workflow]), "Unexpected or missing jobs: " + workflow)
    require(set(artifacts) == set(CONTRACT[workflow].values()),
            "Unexpected or missing artifacts: " + workflow)
    require(len({job["id"] for job in jobs.values()}) == len(jobs),
            "Duplicate job ID: " + workflow)
    require(len({a["id"] for a in artifacts.values()}) == len(artifacts),
            "Duplicate artifact ID: " + workflow)
    for name, artifact_name in CONTRACT[workflow].items():
        job, artifact = jobs[name], artifacts[artifact_name]
        require(positive_int(job["id"]) and job["run_id"] == run_id and
                job["run_attempt"] == 1 and job["head_sha"] == request["commit"] and
                job["head_branch"] == request["branch"] and successful(job),
                "Wrong or unsuccessful job: " + name)
        steps = job["steps"]
        require(bool(steps) and all(step["status"] == "completed" and
                                    step["conclusion"] in ("success", "skipped") for step in steps),
                "Incomplete/failed job step: " + name)
        checkout = [step for step in steps if step["name"].startswith("Run actions/checkout@")]
        require(bool(checkout) and checkout[0]["conclusion"] == "success",
                "Missing successful primary checkout: " + name)
        arun = artifact["workflow_run"]
        require(arun["id"] == run_id and arun["head_sha"] == request["commit"] and
                arun["head_branch"] == request["branch"] and
                arun["repository_id"] == run["repository"]["id"] and
                arun["head_repository_id"] == run["head_repository"]["id"],
                "Wrong artifact run/repository: " + artifact_name)
        require(positive_int(artifact["id"]) and positive_int(artifact["size_in_bytes"]) and
                artifact["expired"] is False and isinstance(artifact.get("digest"), str) and
                re.fullmatch(r"sha256:[0-9a-f]{64}", artifact["digest"]),
                "Unavailable/undigested artifact: " + artifact_name)
    return jobs, artifacts


def check_log(log, job, artifact, commit):
    text = re.sub(r"\x1b\[[0-?]*[ -/]*[@-~]", "", log.decode("utf-8", errors="strict"))
    lines = text.splitlines()
    markers = [i for i, line in enumerate(lines)
               if re.search(r"\bgit log -1 --format=%H\s*$", line)]
    # The first checkout is the candidate; later frozen reference worktrees
    # are legitimate. Never accept a later matching SHA in its place.
    require(bool(markers) and markers[0] + 1 < len(lines),
            "No primary checkout SHA: " + job["name"])
    found = re.search(r"(?:^|\s)([0-9a-f]{40})\s*$", lines[markers[0] + 1])
    require(found is not None and found.group(1) == commit,
            "Primary checkout differs from candidate: " + job["name"])
    uploaded = re.findall(r"SHA256 digest of uploaded artifact zip is ([0-9a-f]{64})\b", text)
    require(uploaded == [artifact["digest"].split(":")[1]], "Upload digest mismatch: " + job["name"])
    pattern = (r"Artifact " + re.escape(artifact["name"]) +
               r"\.zip successfully finalized\. Artifact ID " + str(artifact["id"]) + r"\b")
    require(len(re.findall(pattern, text)) == 1, "Upload ID mismatch: " + job["name"])


def safe_name(name):
    path = PurePosixPath(name)
    require(bool(name) and "\\" not in name and not path.is_absolute() and
            ".." not in path.parts and str(path) == name.rstrip("/") and str(path) != ".",
            "Unsafe archive path: " + name)
    return str(path)


def zip_files(archive):
    result, seen = set(), set()
    for info in archive.infolist():
        name = safe_name(info.filename)
        require(name not in seen, "Duplicate ZIP member: " + name)
        seen.add(name)
        mode = info.external_attr >> 16
        require(not stat.S_ISLNK(mode), "Symlink ZIP member: " + name)
        if not info.is_dir():
            result.add(name)
    require(bool(result) and archive.testzip() is None, "Empty or corrupt ZIP")
    return result


def verify_zip(path, artifact):
    require(path.stat().st_size == artifact["size_in_bytes"], "Artifact length mismatch: " + path.name)
    require("sha256:" + file_digest(path) == artifact["digest"], "Artifact digest mismatch: " + path.name)
    with zipfile.ZipFile(path) as archive:
        return len(zip_files(archive))


def verify_distribution(path, request, files):
    with zipfile.ZipFile(path) as archive:
        # upload-artifact uses the least common ancestor of its input paths.
        # In a real runner the tarball is under ED2/ED2 and the JSON under
        # _temp. Accept flat or nested layouts, but exactly two distinct,
        # safe regular file paths with the required unique basenames.
        members = zip_files(archive)
        by_name = {PurePosixPath(member).name: member for member in members}
        require(len(members) == 2 and len(by_name) == 2 and
                "gnu-release-source-manifest.json" in by_name,
                "Unexpected distribution artifact contents")
        manifest = loads(archive.read(by_name["gnu-release-source-manifest.json"]))
        require(manifest["status"] == "PASS" and manifest["git_sha"] == request["commit"] and
                manifest["citation"]["status"] == "PASS", "Distribution receipt is not for candidate")
        name = manifest["archive_name"]
        require(safe_name(name) == name and "/" not in name and
                name != "gnu-release-source-manifest.json", "Unsafe distribution name")
        require(set(by_name) == {"gnu-release-source-manifest.json", name},
                "Unexpected distribution artifact contents")
        data = archive.read(by_name[name])
    require(digest(data) == manifest["archive_sha256"], "Distribution tarball digest mismatch")
    expected = {name: files[name]["sha256"] for name in source_paths(files)}
    generated_names = set(GENERATED_DIST) | {
        str(PurePosixPath(name).with_name("Makefile.in"))
        for name in files if PurePosixPath(name).name == "Makefile.am"}
    generated = manifest["generated_sha256"]
    require(manifest["source_sha256"] == expected and set(generated) == generated_names and
            not set(expected).intersection(generated), "Distribution source/generated set mismatch")
    hashes = dict(expected, **generated)
    require(manifest["verified_files"] == len(expected) and manifest["generated_files"] == len(generated)
            and manifest["archive_files"] == len(hashes), "Distribution counts mismatch")
    executable = manifest["executable_paths"]
    require(len(executable) == len(set(executable)) and set(executable) <= set(hashes),
            "Unexpected executable paths")
    require({name for name in expected if files[name]["mode"] == "100755"} ==
            set(executable).intersection(expected), "Distribution committed execute bits mismatch")
    root = manifest["package_root"]
    require(safe_name(root) == root and "/" not in root, "Unsafe tar root")
    seen, actual = set(), set()
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:*") as tar:
        for member in tar.getmembers():
            full = safe_name(member.name)
            require(full == root or full.startswith(root + "/"), "Unexpected tar root")
            require(full not in seen and (member.isfile() or member.isdir()), "Duplicate/unsupported tar member")
            seen.add(full)
            if member.isdir():
                continue
            rel = full[len(root) + 1:]
            require(rel in hashes and member.mode & 0o400 and
                    bool(member.mode & 0o100) == (rel in executable), "Unexpected file/mode: " + rel)
            with tar.extractfile(member) as stream:
                require(hash_stream(stream) == hashes[rel], "Tar member byte mismatch: " + rel)
            actual.add(rel)
    require(actual == set(hashes), "Missing distribution file")
    return {"archive_sha256": manifest["archive_sha256"], "source_files": len(expected),
            "generated_files": len(generated), "archive_files": len(actual),
            "metadata_mode": manifest["citation"]["mode"]}


def verify_ex9(path, request, files):
    with zipfile.ZipFile(path) as archive:
        members = zip_files(archive)
        sums = {}
        for line in archive.read("SHA256SUMS").decode("utf-8").splitlines():
            match = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
            require(match is not None, "Malformed ex9 SHA256SUMS")
            name = safe_name(match.group(2))
            require(name not in sums, "Duplicate ex9 digest")
            sums[name] = match.group(1)
        require(set(sums) == members - {"SHA256SUMS"}, "Incomplete ex9 digest set")
        for name, wanted in sums.items():
            with archive.open(name) as stream:
                require(hash_stream(stream) == wanted, "ex9 byte mismatch: " + name)
        receipt = loads(archive.read("provenance.json"))
        require(receipt["schema"] == "ed2-ex9-candidate-reproduction-v1" and receipt["status"] == "PASS" and
                receipt["repository"] == request["repository"] and
                receipt["checkout_commit"] == request["commit"] and receipt["checkout_tree"] == request["tree"] and
                receipt["workflow_run_id"] == str(request["runs"]["ex9-reproduction.yml"]) and
                receipt["workflow_attempt"] == "1" and receipt["event"] == "workflow_dispatch",
                "Wrong ex9 provenance")
        for name, value in (("checkout-commit.txt", request["commit"]),
                            ("checkout-tree.txt", request["tree"])):
            require(archive.read(name).decode("ascii").strip() == value, "Wrong ex9 checkout receipt")
        require(archive.read("initial-status.txt") == b"", "Dirty initial ex9 checkout")
        numerical = {name for name in files if name.startswith("source/") and
                     "/" not in name[len("source/"):] and name.endswith(".f90")}
        sources = {name: files[name]["sha256"] for name in numerical | set(EX9_EXTRA_SOURCE)}
        require(receipt["source_sha256"] == sources and receipt["source_matches_checkout"] is True,
                "ex9 source mismatch")
        for name, wanted in sources.items():
            require(sums.get("source-snapshot/" + name) == wanted, "ex9 snapshot mismatch: " + name)
        binaries = receipt["executable_sha256"]
        require(set(binaries) == {"source/QS3ED2", "script_cubic_sp_HB/mk_input"},
                "Missing ex9 executable")
        for name, wanted in binaries.items():
            require(sums.get("executables/" + PurePosixPath(name).name) == wanted,
                    "ex9 executable mismatch")
        build = loads(archive.read("build.json"))
        require(build["schema"] == "ed2-native-build-v1" and receipt["build_receipt_matches"] is True and
                build["executable_sha256"] == binaries["source/QS3ED2"] and
                build["source_sha256"] == {name: sources[name] for name in numerical},
                "ex9 native build receipt mismatch")
        execution = loads(archive.read("execution.json"))
        comparison = loads(archive.read("native-audit/comparison.json"))
        require(receipt["execution"] == execution and execution["status"] == "PASS" and
                type(execution["returncode"]) is int and execution["returncode"] == 0 and
                execution["timeout"] is False, "ex9 execution failed")
        require(receipt["comparison"] == comparison and comparison["status"] == "PASS" and
                comparison["mode"] == "computed_vs_archive" and
                receipt["all_four_output_files_present"] is True, "ex9 comparison failed")
        for name in EX9_FILES:
            require(archive.getinfo("raw-output/" + name).file_size > 0, "Empty ex9 output: " + name)
            require(sums.get("historical-reference/" + name) ==
                    files["examples/ref_data/cubic_sp_HB/" + name]["sha256"],
                    "ex9 historical reference mismatch: " + name)
        require(archive.getinfo("raw-output/output.dat").file_size > 0, "Missing native ex9 log")
    return {"hashed_files": len(sums), "source_files": len(sources),
            "executable_sha256": binaries, "comparison_mode": comparison["mode"]}


def gh_get(repository, endpoint, output):
    # Never send a user-supplied URL or non-GET method to gh.
    with output.open("xb") as stream:
        subprocess.run(["gh", "api", "--method", "GET", "repos/" + repository + "/actions/" + endpoint],
                       stdout=stream, check=True, timeout=900)


def collect(bundle, request):
    bundle.mkdir(parents=True, exist_ok=False)
    write_json(bundle / "request.json", request)
    for workflow, run_id in request["runs"].items():
        work = bundle / workflow
        work.mkdir()
        endpoint = "runs/" + str(run_id)
        for name, suffix in (("run.json", ""), ("jobs.json", "/jobs?per_page=100"),
                             ("artifacts.json", "/artifacts?per_page=100")):
            gh_get(request["repository"], endpoint + suffix, work / name)
        jobs, artifacts = check_metadata(request, workflow, read_json(work / "run.json"),
                                         read_json(work / "jobs.json"), read_json(work / "artifacts.json"))
        for name, artifact_name in CONTRACT[workflow].items():
            job, artifact = jobs[name], artifacts[artifact_name]
            gh_get(request["repository"], "jobs/{}/logs".format(job["id"]),
                   work / ("job-{}.log".format(job["id"])))
            gh_get(request["repository"], "artifacts/{}/zip".format(artifact["id"]),
                   work / (artifact_name + ".zip"))
        print("COLLECTED", workflow, run_id, flush=True)


def audit(bundle, request, repo):
    require(read_json(bundle / "request.json") == request, "Saved request differs from explicit target")
    require(resolve(repo, request["commit"]) == request["commit"] and
            git(repo, "rev-parse", request["commit"] + "^{tree}").decode("ascii").strip() == request["tree"],
            "Local committed Git tree does not match requested candidate")
    files = {row["path"]: row for row in files_at(repo, request["commit"])}
    records, artifact_paths = [], {}
    seen_jobs, seen_artifacts = set(), set()
    for workflow, run_id in request["runs"].items():
        work = bundle / workflow
        jobs, artifacts = check_metadata(request, workflow, read_json(work / "run.json"),
                                         read_json(work / "jobs.json"), read_json(work / "artifacts.json"))
        for name, artifact_name in CONTRACT[workflow].items():
            job, artifact = jobs[name], artifacts[artifact_name]
            require(job["id"] not in seen_jobs and artifact["id"] not in seen_artifacts,
                    "ID reused across workflows")
            seen_jobs.add(job["id"])
            seen_artifacts.add(artifact["id"])
            log = (work / ("job-{}.log".format(job["id"]))).read_bytes()
            check_log(log, job, artifact, request["commit"])
            path = work / (artifact_name + ".zip")
            count = verify_zip(path, artifact)
            artifact_paths[artifact_name] = path
            records.append({"workflow": workflow, "run_id": run_id, "job": name, "job_id": job["id"],
                            "artifact_id": artifact["id"], "artifact_name": artifact_name,
                            "artifact_sha256": artifact["digest"], "zip_regular_files": count,
                            "job_log_sha256": digest(log)})
    distribution = verify_distribution(artifact_paths["ed2-checked-gnu-source-distribution"], request, files)
    ex9 = verify_ex9(artifact_paths["ed2-ex9-candidate-gnu14"], request, files)
    return {"status": "PASS", "request": request, "workflows": len(CONTRACT),
            "jobs": len(records), "artifacts": len(artifact_paths), "records": records,
            "distribution": distribution, "ex9": ex9,
            "release_qualified": False, "publication_performed": False,
            "scope": "Candidate-bound receipt, artifact integrity and source/ex9 readback; not release approval",
            "not_checked": ["independent native recomputation or full semantic audit of every artifact",
                            "authenticity of altered local API/log snapshots",
                            "rights, final publication metadata, journal claims, deployed site, upstream approval"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True)
    parser.add_argument("--branch", required=True)
    parser.add_argument("--commit", required=True)
    parser.add_argument("--tree", required=True)
    parser.add_argument("--runs", required=True, type=Path, help="JSON map: workflow filename to run ID")
    parser.add_argument("--bundle", required=True, type=Path)
    parser.add_argument("--git-repo", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path, help="New report path outside the bundle")
    parser.add_argument("--collect", action="store_true", help="Fetch exact run IDs, logs and ZIPs with gh; otherwise offline")
    args = parser.parse_args()
    if args.report.exists():
        parser.error("Report already exists; choose a new path")
    try:
        request = {"repository": args.repository, "branch": args.branch, "commit": args.commit,
                   "tree": args.tree, "runs": read_json(args.runs)}
        check_request(request)
        require(resolve(args.git_repo, request["commit"]) == request["commit"] and
                git(args.git_repo, "rev-parse", request["commit"] + "^{tree}").decode("ascii").strip() == request["tree"],
                "Local candidate commit/tree unavailable or mismatched")
        if args.collect:
            collect(args.bundle, request)
        report = audit(args.bundle, request, args.git_repo)
    except (OSError, ValueError, KeyError, TypeError, AttributeError, RuntimeError,
            subprocess.SubprocessError, zipfile.BadZipFile, tarfile.TarError) as error:
        report = {"status": "FAIL", "error": str(error), "release_qualified": False,
                  "publication_performed": False}
    args.report.parent.mkdir(parents=True, exist_ok=True)
    write_json(args.report, report)
    if report["status"] == "PASS":
        print("ED2_CANDIDATE_RECEIPTS_PASS workflows={} jobs={} artifacts={} release_qualified=false".format(
            report["workflows"], report["jobs"], report["artifacts"]))
    else:
        print("ED2_CANDIDATE_RECEIPTS_FAIL " + report["error"], file=sys.stderr)
    return int(report["status"] != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
