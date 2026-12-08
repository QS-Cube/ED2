#!/usr/bin/env python3
"""Python 3.6-compatible PBS submission/entry for the standalone CSR comparison.

The submit side records only named compiler/runtime settings. The Python
executable for a compute node is resolved there, independently of the login
node. STDOUT of submit is exactly the qsub job ID for command substitution.
"""
import argparse
import datetime
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import tempfile
import time


ROOT = Path(__file__).resolve().parents[2]
PROFILES = {
    "smoke": {"queue": "debug", "cpus": 4, "memory_gib": 8,
              "walltime": "00:45:00", "budget_seconds": 2400},
    "ab": {"queue": "standard", "cpus": 96, "memory_gib": 64,
           "walltime": "12:00:00", "budget_seconds": 39600},
}
FORWARDED = ("ED2_FC", "ED2_FCFLAGS", "ED2_LIBS", "ED2_LDFLAGS", "BLASDIR",
             "ED2_CSR_SCRATCH_DIR")


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def write_json(path, value):
    pending = path.with_name(path.name + ".tmp")
    pending.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    os.replace(str(pending), str(path))


def read_result(path):
    try:
        value = json.loads(path.read_text())
        if not isinstance(value, dict):
            raise ValueError("expected a JSON object")
        return value, None
    except (OSError, ValueError) as exc:
        return {}, "{}: {}".format(path.name, exc)


def archive_fallback(out, log_path):
    """Preserve this run's small evidence without build products or proofs."""
    destination = Path(str(out) + ".tar.gz")
    pending = Path(str(destination) + ".tmp")
    try:
        with tarfile.open(str(pending), "w:gz") as archive:
            for path in sorted(out.rglob("*")):
                relative = path.relative_to(out)
                if (path.is_file() and not path.is_symlink() and
                        "build" not in relative.parts and
                        path.suffix in (".json", ".log", ".csv", ".txt")):
                    archive.add(str(path), arcname=str(Path(out.name) / relative), recursive=False)
            archive.add(str(log_path), arcname=out.name + "/wrapper.job.log", recursive=False)
        os.replace(str(pending), str(destination))
    except Exception:
        if pending.exists():
            pending.unlink()
        raise


def submit(profile):
    limits = PROFILES[profile]
    (ROOT / "submissions").mkdir(exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
    environment = {key: os.environ[key] for key in FORWARDED if key in os.environ}
    config = {"profile": profile, "root": str(ROOT), "limits": limits,
              "environment": environment, "submitted_utc": utc()}
    fd, name = tempfile.mkstemp(prefix="csr-" + profile + "-", suffix=".json",
                                dir=str(ROOT / "submissions"))
    with os.fdopen(fd, "w") as stream:
        json.dump(config, stream, indent=2, sort_keys=True)
        stream.write("\n")
    exports = ["ED2_CSR_CONFIG=" + name]
    compute_python = os.environ.get("ED2_CSR_COMPUTE_PYTHON")
    if compute_python:
        exports.append("ED2_CSR_COMPUTE_PYTHON=" + compute_python)
    if any(any(char in item for char in (",", "\n", "\r")) for item in exports):
        raise ValueError("PBS environment paths must not contain commas or newlines")
    command = ["qsub", "-N", "ED2-csr-" + profile, "-q", limits["queue"],
               "-l", "select=1:ncpus={}:mem={}gb".format(limits["cpus"], limits["memory_gib"]),
               "-l", "walltime=" + limits["walltime"], "-l", "place=exclhost",
               "-v", ",".join(exports), str(ROOT / "tests/large_capacity/csr_compare.pbs")]
    result = subprocess.run(command, cwd=str(ROOT), stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, universal_newlines=True)
    if result.returncode:
        sys.stderr.write(result.stderr)
        raise RuntimeError("qsub failed; submission config retained at " + name)
    jobid = result.stdout.strip()
    if not re.match(r"^[0-9]+(?:\.[A-Za-z0-9_.-]+)?$", jobid):
        raise RuntimeError("qsub returned an unexpected job ID; do not resubmit blindly: " + repr(jobid))
    print("Config: " + name, file=sys.stderr)
    print("Results: " + str(ROOT / "results" / ("csr-" + profile + "-" + jobid)), file=sys.stderr)
    print(jobid)


def entry():
    started = time.monotonic()
    started_utc = utc()
    config = json.loads(Path(os.environ["ED2_CSR_CONFIG"]).read_text())
    root = Path(config["root"]).resolve()
    if root != ROOT:
        raise ValueError("Submission root differs from this entry wrapper")
    jobid = os.environ["PBS_JOBID"]
    if not re.match(r"^[0-9]+(?:\.[A-Za-z0-9_.-]+)?$", jobid):
        raise ValueError("Unexpected PBS job ID")
    profile = config["profile"]
    limits = config["limits"]
    out = root / "results" / ("csr-" + profile + "-" + jobid)
    out.parent.mkdir(exist_ok=True)
    command = [sys.executable, "-u", str(root / "tests/large_capacity/run_csr_compare.py"),
               "--profile", profile, "--out", str(out),
               "--memory-gib", str(limits["memory_gib"]),
               "--cpu-limit", str(limits["cpus"]),
               "--budget-seconds", str(limits["budget_seconds"])]
    env = dict(os.environ)
    env.update(config["environment"])
    env["PYTHONUNBUFFERED"] = "1"
    error = None
    returncode = 1
    log_path = Path(str(out) + ".job.log")
    with log_path.open("x") as log:
        def emit(line):
            print(line, flush=True)
            log.write(line + "\n")
            log.flush()
        emit("ED2_COMPUTE_PYTHON {} {}".format(sys.executable, sys.version.replace("\n", " ")))
        emit("START " + json.dumps(command))
        try:
            process = subprocess.Popen(command, cwd=str(root), env=env,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                       universal_newlines=True, bufsize=1)
            for line in process.stdout:
                emit(line.rstrip("\n"))
            returncode = process.wait()
        except Exception as exc:
            error = "{}: {}".format(type(exc).__name__, exc)
            emit("ED2_WRAPPER_FAIL " + error)
        status, status_error = read_result(out / "job-status.json")
        audit, audit_error = read_result(out / "audit.json")
        evidence = Path(str(out) + ".tar.gz")
        failures = [value for value in (error, status_error, audit_error) if value]
        if returncode == 0:
            if status.get("status") != "PASS" or audit.get("status") != "PASS":
                failures.append("Runner exited zero without matching PASS status and audit")
        elif status.get("status") != "FAIL" or audit.get("status") not in ("FAIL", "INCOMPLETE"):
            failures.append("Runner exit code {} contradicts the saved result state".format(returncode))
        if status.get("runner_returncode") != returncode:
            failures.append("Saved runner return code differs from the observed exit code")
        if not evidence.is_file() or evidence.stat().st_size == 0:
            failures.append("Runner evidence archive is missing or empty")
        if failures:
            out.mkdir(exist_ok=True)
            error = "; ".join(failures)
            emit("ED2_WRAPPER_FAIL " + error)
            # Preserve completed counts and summaries, but never leave a
            # RUNNING/PASS label after an incomplete or contradictory exit.
            status["runner_status_before_wrapper"] = status.get("status")
            audit["runner_audit_status_before_wrapper"] = audit.get("status")
            audit["status"] = "FAIL" if audit.get("status") == "FAIL" else "INCOMPLETE"
            audit["failure"] = audit.get("failure") or error
            status.update(status="FAIL", audit_status=audit["status"], jobid=jobid,
                          profile=profile, runner_returncode=returncode,
                          wrapper_returncode=returncode or 1,
                          started_utc=status.get("started_utc", started_utc), ended_utc=utc(),
                          wall_seconds=time.monotonic() - started,
                          python_version=sys.version, python_executable=sys.executable,
                          command=command, wrapper_error=error)
            write_json(out / "job-status.json", status)
            write_json(out / "audit.json", audit)
            returncode = returncode or 1
            try:
                archive_fallback(out, log_path)
            except Exception as exc:
                archive_error = "Fallback evidence archive failed: {}: {}".format(type(exc).__name__, exc)
                emit("ED2_WRAPPER_FAIL " + archive_error)
                status["wrapper_error"] += "; " + archive_error
                write_json(out / "job-status.json", status)
                return returncode
        emit("EVIDENCE " + str(evidence))
    return returncode


def main():
    if sys.version_info < (3, 6):
        raise RuntimeError("ED2 CSR comparison requires Python 3.6 or newer on this node")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("submit", "entry"))
    parser.add_argument("profile", choices=tuple(PROFILES), nargs="?", default="smoke")
    args = parser.parse_args()
    if args.action == "submit":
        submit(args.profile)
        return 0
    return entry()


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print("ED2_CSR_PBS_FAIL: {}: {}".format(type(exc).__name__, exc), file=sys.stderr)
        sys.exit(1)
