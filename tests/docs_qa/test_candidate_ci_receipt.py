#!/usr/bin/env python3
"""Offline fixtures for candidate receipt validation; no GitHub or native run."""
import copy
import hashlib
import io
import json
from pathlib import Path
import tarfile
import tempfile
import unittest
import zipfile

import candidate_ci_receipt as receipt

SHA = "a" * 40
TREE = "b" * 40
WORKFLOW = "ex9-reproduction.yml"
REPOSITORY = "owner/repo"
BRANCH = "qualification/frozen"
JOB, ARTIFACT = next(iter(receipt.CONTRACT[WORKFLOW].items()))


def request():
    return dict(repository=REPOSITORY, branch=BRANCH, commit=SHA, tree=TREE,
                runs={workflow: i + 1 for i, workflow in enumerate(receipt.CONTRACT)})


def metadata():
    req = request()
    run_id = req["runs"][WORKFLOW]
    repo = dict(id=1, full_name=REPOSITORY)
    run = dict(id=run_id, repository=repo, head_repository=repo,
               path=".github/workflows/" + WORKFLOW, head_sha=SHA, head_branch=BRANCH,
               event="workflow_dispatch", run_attempt=1, status="completed", conclusion="success")
    job = dict(id=101, run_id=run_id, run_attempt=1, head_sha=SHA, head_branch=BRANCH,
               name=JOB, status="completed", conclusion="success",
               steps=[dict(name="Run actions/checkout@v4", status="completed", conclusion="success")])
    art = dict(id=201, name=ARTIFACT, size_in_bytes=123, expired=False, digest="sha256:" + "d"*64,
               workflow_run=dict(id=run_id, head_sha=SHA, head_branch=BRANCH,
                                 repository_id=1, head_repository_id=1))
    return req, run, dict(total_count=1, jobs=[job]), dict(total_count=1, artifacts=[art])


def good_log(artifact):
    return ("2026-01-01T00:00:00Z [command]/usr/bin/git log -1 --format=%H\n"
            "2026-01-01T00:00:01Z " + SHA + "\n"
            "[command]/usr/bin/git log -1 --format=%H\n" + "c"*40 + "\n"
            "SHA256 digest of uploaded artifact zip is " + artifact["digest"][7:] + "\n"
            "Artifact " + artifact["name"] + ".zip successfully finalized. Artifact ID " +
            str(artifact["id"]) + "\n").encode()


def write_zip(path, contents):
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as out:
        for name, value in contents.items():
            out.writestr(name, value)


class ReceiptTests(unittest.TestCase):
    def test_contract(self):
        self.assertEqual(len(receipt.CONTRACT), 8)
        self.assertEqual(sum(map(len, receipt.CONTRACT.values())), 15)
        receipt.check_request(request())
        bad = request()
        bad["runs"].pop(WORKFLOW)
        with self.assertRaises(ValueError):
            receipt.check_request(bad)

    def test_metadata_and_negative_cases(self):
        receipt.check_metadata(metadata()[0], WORKFLOW, *metadata()[1:])
        for field, value in (("head_sha", "f"*40), ("event", "pull_request"),
                             ("run_attempt", 2), ("head_branch", "wrong"), ("conclusion", "failure")):
            req, run, jobs, arts = metadata()
            run[field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                receipt.check_metadata(req, WORKFLOW, run, jobs, arts)
        for group, field, value in (("jobs", "conclusion", "skipped"), ("jobs", "run_attempt", 2),
                                   ("artifacts", "expired", True), ("artifacts", "digest", None)):
            req, run, jobs, arts = metadata()
            (jobs if group == "jobs" else arts)[group][0][field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                receipt.check_metadata(req, WORKFLOW, run, jobs, arts)
        req, run, jobs, arts = metadata()
        arts["total_count"] = 2
        with self.assertRaises(ValueError):
            receipt.check_metadata(req, WORKFLOW, run, jobs, arts)

    def test_primary_checkout_and_upload(self):
        _, _, jobs, arts = metadata()
        job, art = jobs["jobs"][0], arts["artifacts"][0]
        log = good_log(art)
        receipt.check_log(log, job, art, SHA)
        # A later reference checkout matching the candidate cannot conceal a wrong primary checkout.
        wrong = log.replace(SHA.encode(), b"c"*40, 1).replace(b"c"*40 + b"\nSHA256", SHA.encode() + b"\nSHA256", 1)
        for bad in (wrong, log.replace(b"201\n", b"202\n"), log.replace(b"d"*64, b"e"*64)):
            with self.assertRaises(ValueError):
                receipt.check_log(bad, job, art, SHA)

    def test_zip_identity_and_unsafe_path(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "a.zip"
            write_zip(path, {"data.txt": b"test"})
            art = dict(size_in_bytes=path.stat().st_size, digest="sha256:" + receipt.file_digest(path))
            self.assertEqual(receipt.verify_zip(path, art), 1)
            with self.assertRaises(ValueError):
                receipt.verify_zip(path, dict(art, digest="sha256:" + "0"*64))
            write_zip(path, {"../bad": b"test"})
            with zipfile.ZipFile(path) as archive, self.assertRaises(ValueError):
                receipt.zip_files(archive)

    def test_distribution_readback(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "dist.zip"
            source = {name: b"source\n" for name in receipt.source_paths([])}
            generated = {name: b"generated\n" for name in receipt.GENERATED_DIST}
            generated["Makefile.in"] = b"generated\n"
            files = {name: dict(sha256=receipt.digest(data), mode="100644")
                     for name, data in source.items()}
            contents = dict(source, **generated)
            tarbytes = io.BytesIO()
            with tarfile.open(fileobj=tarbytes, mode="w:gz") as tar:
                for name, data in contents.items():
                    member = tarfile.TarInfo("package/" + name)
                    member.size, member.mode = len(data), 0o644
                    tar.addfile(member, io.BytesIO(data))
            data = tarbytes.getvalue()
            manifest = dict(status="PASS", git_sha=SHA, citation=dict(status="PASS", mode="release_candidate"),
                            archive_name="package.tar.gz", archive_sha256=receipt.digest(data), package_root="package",
                            source_sha256={n: receipt.digest(v) for n,v in source.items()},
                            generated_sha256={n: receipt.digest(v) for n,v in generated.items()},
                            executable_paths=[], verified_files=len(source),
                            generated_files=len(generated), archive_files=len(contents))
            def write(prefix_manifest="", prefix_tar="", extra=None):
                members = {prefix_manifest + "gnu-release-source-manifest.json": json.dumps(manifest),
                           prefix_tar + "package.tar.gz": data}
                members.update(extra or {})
                write_zip(path, members)
            for prefixes in (("", ""), ("_temp/", "ED2/ED2/")):
                write(*prefixes)
                self.assertEqual(receipt.verify_distribution(path, request(), files)["archive_files"], len(contents))
            for extra in ({"other/gnu-release-source-manifest.json": json.dumps(manifest)},
                          {"other/package.tar.gz": data}, {"other/unexpected.txt": b"x"}):
                write("_temp/", "ED2/ED2/", extra)
                with self.assertRaises(ValueError):
                    receipt.verify_distribution(path, request(), files)
            manifest["source_sha256"]["LICENSE"] = "f"*64
            write("_temp/", "ED2/ED2/")
            with self.assertRaises(ValueError):
                receipt.verify_distribution(path, request(), files)

    def test_ex9_readback(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ex9.zip"
            req = request()
            data = {"checkout-commit.txt": (SHA+"\n").encode(), "checkout-tree.txt": (TREE+"\n").encode(),
                    "initial-status.txt": b"", "raw-output/output.dat": b"native log\n"}
            source = {name: b"source\n" for name in ("source/main.f90",) + receipt.EX9_EXTRA_SOURCE}
            files = {name: dict(sha256=receipt.digest(v), mode="100644") for name,v in source.items()}
            for name, value in source.items():
                data["source-snapshot/" + name] = value
            for name in receipt.EX9_FILES:
                data["raw-output/" + name] = b"output\n"
                data["historical-reference/" + name] = b"reference\n"
                files["examples/ref_data/cubic_sp_HB/" + name] = dict(sha256=receipt.digest(b"reference\n"), mode="100644")
            binaries = {}
            for name in ("source/QS3ED2", "script_cubic_sp_HB/mk_input"):
                data["executables/" + name.split("/")[-1]] = b"binary\n"
                binaries[name] = receipt.digest(b"binary\n")
            hashes = {name: row["sha256"] for name,row in files.items() if name in source}
            build = dict(schema="ed2-native-build-v1", executable_sha256=binaries["source/QS3ED2"],
                         source_sha256={"source/main.f90": hashes["source/main.f90"]})
            execution = dict(status="PASS", returncode=0, timeout=False)
            comparison = dict(status="PASS", mode="computed_vs_archive")
            provenance = dict(schema="ed2-ex9-candidate-reproduction-v1", status="PASS", repository=REPOSITORY,
                              checkout_commit=SHA, checkout_tree=TREE, workflow_run_id=str(req["runs"][WORKFLOW]),
                              workflow_attempt="1", event="workflow_dispatch", source_sha256=hashes,
                              source_matches_checkout=True, executable_sha256=binaries, build_receipt_matches=True,
                              execution=execution, comparison=comparison, all_four_output_files_present=True)
            for name, value in (("build.json", build), ("execution.json", execution),
                                ("native-audit/comparison.json", comparison), ("provenance.json", provenance)):
                data[name] = json.dumps(value).encode()
            def write():
                sums = "".join(receipt.digest(v) + "  " + name + "\n" for name,v in sorted(data.items()))
                write_zip(path, dict(data, SHA256SUMS=sums.encode()))
            write()
            self.assertEqual(receipt.verify_ex9(path, req, files)["comparison_mode"], "computed_vs_archive")
            data["source-snapshot/source/main.f90"] = b"tampered source\n"
            write()
            with self.assertRaises(ValueError):
                receipt.verify_ex9(path, req, files)


if __name__ == "__main__":
    unittest.main()
