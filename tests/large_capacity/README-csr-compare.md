# Standalone cubic CSR construction comparison

This harness compares the current source's three construction methods on
one process at a time, using one compiled executable:

* `two_pass`: exact direct CSR, 4096 staging rows by default;
* `spool`: one physical row generation plus scratch write/read, same batch size;
* `padded_pack`: full padded cache followed by CSR packing and release.

It needs no earlier SCALE/AB installation. Python 3.6 or newer, a GNU
Fortran compiler with OpenMP and LP64 BLAS/LAPACK are required on the
compute node. Peak RSS uses `/usr/bin/time` where available, with a Linux
`wait4` per-child measurement as a fallback. The source, harness, compiler, flags and
runtime library information are retained with the result. It is a
construction comparison, not a Lanczos benchmark.

## Profiles

| Profile | Cubic case | Default threads | Trials per condition | PBS request |
| --- | --- | --- | ---: | --- |
| `smoke` | L4, three flips, trivial full-Oh sector | 1, 4 | 1 | debug, 4 CPUs, 8 GiB, 45 minutes |
| `ab` | L8, four flips, trivial full-Oh sector | 1, 8, 32, 96 | 3 | standard, 96 CPUs, 64 GiB, 12 hours, exclusive host |

All cases are periodic simple-cubic spin-1/2 isotropic nearest-neighbour
Heisenberg models with J=1. The safe explicit maximum hopping count `6*m`
is specific to this model. Do not reuse it for a general ED2 input.
The expected dimensions are obtained independently from the integer
Burnside preflight. All lanes must agree on complete basis, ordered CSR,
and complex H*x fingerprints and the requested OpenMP team size.

## PRESTO submission

Run from the unpacked source root. Keep the compiler/library settings that
already worked on PRESTO. For the previously used private OpenBLAS:

```bash
export BLASDIR="$HOME/ED2_XDiag_benchmark_20261120/ed2_latest_main_presto_20261120/blas_private/lib"
export ED2_FC=gfortran
export ED2_FCFLAGS="-O2 -fopenmp"
export ED2_LIBS="-llapack -lblas"
export ED2_LDFLAGS=""
JOBID=$(bash tests/large_capacity/submit_csr_compare.sh smoke)
RUN="results/csr-smoke-$JOBID"
tail -n 30 -F "$RUN.job.log"
```

Ctrl+C stops the log viewer; the PBS job continues. After completion:

```bash
cat "$RUN/job-status.json"
cat "$RUN/audit.json"
cat "$RUN/summary.csv"
ls -lh "$RUN.tar.gz"
```

After the smoke audit passes, run the matched comparison:

```bash
JOBID=$(bash tests/large_capacity/submit_csr_compare.sh ab)
RUN="results/csr-ab-$JOBID"
tail -n 30 -F "$RUN.job.log"
```

Use the final archive for review. The audit and summary are updated as
trials finish, so they can also be inspected while the job runs. A job
vanishing from `qstat` is not a success criterion; inspect the persisted
status and audit. On a cluster without retained PBS history, the PBS
standard-output file is also useful for an interpreter/startup failure.

The login-node interpreter is `${ED2_SCALE_PYTHON:-python3}`. The compute
interpreter is resolved on the compute node as
`${ED2_CSR_COMPUTE_PYTHON:-python3}`. An identically named absolute path
on the login and compute nodes need not refer to the same Python version.

## Scratch placement and memory interpretation

If a site-specific scratch base is required, set `ED2_CSR_SCRATCH_DIR` to
an existing writable directory visible on the compute node **before
submission**. Otherwise the runner uses the compute node's temporary
directory. Each trial uses a fresh owned subdirectory and sets both
`TMPDIR` and `FORT_TMPDIR` to it. The harness records the filesystem and
available space so the storage choice is visible in the evidence.

The spool file contains 20 bytes per retained record and is read back
before H*x timings. For the L8 case this is approximately 59.63 MiB.
The process peak RSS, explicitly accounted cache-array payload and
temporary-file payload are different measurements. A RAM-backed scratch
filesystem and the OS page cache can consume additional memory. No speed
or total memory advantage for `spool` is assumed before this comparison.

## Local checks

Run only on a compute resource appropriate to the requested size:

```bash
python3 -B tests/large_capacity/run_csr_compare.py \
  --profile smoke --threads 1,2 --cpu-limit 2 --out /tmp/ed2-csr-smoke
```

Use a new output path for each run. Optional CLI controls include
`--trials`, `--blocks`, `--reps`, `--batch-rows`, `--scratch`,
`--memory-gib`, and `--budget-seconds`. The AB defaults use three H*x
blocks of 400 calls. Report the observed block duration, not just the
requested repetition count, before using a timing for analysis.
