# Single-node capacity near the 32-bit reduced-index limit

ED2 keeps reduced state indices and LP64 BLAS dimensions in signed 32-bit
integers. Raw basis labels, CSR offsets, array extents that require a terminal
element, byte counts and boundary loop counters use checked 64-bit arithmetic.
The supported reduced-index interval ends at `2,147,483,647`; a larger reduced
dimension must be rejected before narrowing. This does not imply that a
matrix or eigensolve of that dimension fits in the available RAM.

This work is independent of particle count and lattice geometry. It does not
add MPI, change the reduced-basis convention, or assume translation symmetry.
The applicable physical model, symmetry tables, raw-rank range, library
interfaces and memory allocation still impose their own limits.

!!! note "Archived endpoint execution with a larger memory budget"

    The [single-node capacity results](../vp/single-node-capacity.md#recorded-node384-capacity-campaign)
    document a completed native conventional-Lanczos solve at `D=INT32_MAX`
    for the diagonal model `H=-S_1^z`, plus separate allocated synthetic
    CSR endpoint tests. Its production sources match this capacity update;
    the `node384` launcher and endpoint helper are archive-specific extensions.
    The runner used a 320-GiB declared budget and a 239-GiB payload cap.
    This result does not change the standard 64-GiB profile or qualify
    interacting models, nontrivial symmetry, checkpoints or observables
    at that dimension.

The subsequent [configurable lex resource limits](https://github.com/ueda1984/ED2/blob/e50f13767778321644d02a63782eb6d5d1ab4ed5/docs/development/lex-resource-limits.md)
update extends symmetry preparation controls and resident symmetry-memory
accounting. The archived endpoint evidence remains tied to its original
source revision.

## What a 64-GiB allocation can establish

At dimension `2,147,483,647`, a representative-rank/normalization pair occupies
almost 32 GiB and one complex double-precision vector occupies almost 32 GiB.
Four such vectors plus the resident basis require almost 160 GiB, before
Hamiltonian storage, symmetry tables, allocator overhead or thread stacks.
An all-CSR representation adds `8*(D+1) + 20*E` bytes, where `E` counts retained
records, including duplicate targets and explicit zero coefficients. The
32-bit reduced-index endpoint therefore cannot be exercised as a full
physical eigensolve in the usual 64-GiB PRESTO allocation.

There are four distinct kinds of evidence:

| Check | Allocation | What it establishes |
| --- | --- | --- |
| Boundary helpers and shifted-offset fixtures | Small | Actual checked arithmetic accepts `D+1=2^31`, rejects an out-of-range index, and evaluates production H*x at large offsets without allocating billions of entries. |
| Small generic model and solver gates | Small | Retained/two-pass basis builds preserve ordered records and H*x for the tested models; conventional and thick-restart Lanczos ground energies agree with dense diagonalization. |
| Bounded checkpoint fixtures | Small | V3 chunked writes and reads round-trip in both basis conventions; independently modified, reordered, nonfinite and truncated records are rejected. |
| Physical synthetic CSR ladder | Up to the declared payload cap | The production cached H*x accesses physically allocated 32-bit targets and 64-bit CSR arrays, with two independent Fourier-vector checks. It measures storage and kernel capacity, not a large spin-model eigensolve. |

The last test uses a general complex Hermitian circulant operator with 37
records per row. There is no spin or lattice basis enumeration. Its known
Fourier eigenvectors provide a cheap independent oracle at large dimensions.
The 37-record width is a test parameter, not an ED2 model assumption.

With an unconstrained 64-GiB allocation, the capacity profile permits 75% of
the allocation minus a further 1-GiB reserve: just under 47 GiB of initialized
array payload. The final fixture is then `D=63,399,296`,
`E=2,345,773,952`. This physically crosses the 32-bit **CSR record-offset**
limit while leaving the **reduced dimension** below that limit. A lower
cgroup limit reduces the ladder. These are planned sizes; only a completed
PRESTO result establishes that the corresponding test actually ran.

## Generic phased memory plan

Use `tests/large_capacity/capacity_plan.py` with dimensions and capacities
obtained from the actual model. It performs integer arithmetic only; it
does not enumerate a basis or allocate a Hamiltonian. The existing cubic
Burnside estimator is a separate, model-specific tool.

```bash
python3 tests/large_capacity/capacity_plan.py \
  --dimension 50000000 --records 1000000000 --width 25 \
  --method spool --basis-method two_pass --vectors 4 \
  --threads 96 --memory-gib 64 --auxiliary-bytes 1073741824
```

The caller must supply resident model/symmetry/rank tables and worker scratch
in `--auxiliary-bytes`, plus extra solver arrays in `--solver-extra-bytes`.
`--vectors` counts every simultaneously live complex vector, including the
caller-owned result vector. For normal Lanczos, use at least four. For
thick-restart Lanczos, count the actual `NOM+1` Krylov vectors and `NOK`
restart vectors; additional small matrices and workspace are separate.
Dense diagonalization needs its quadratic arrays explicitly budgeted and is
not an alternative at the 32-bit endpoint.

The plan uses `B=min(batch_rows,D)`, `R=8*(D+1)`, `C=R+20*E`,
`S=20*width*B`, and `P=20*width*D`. Cache construction peaks are:

| Cache path | Peak cache array payload | Retained cache | Scratch file |
| --- | --- | --- | --- |
| Two-pass direct | `C+S`, plus bounded occupation scratch | `C` | 0 |
| Spool direct | `max(R+2*S+occupation_scratch,C)` | `C` | `20*E` |
| Padded, then CSR and release | `max(P+occupation_scratch,P+C)` | `C` | 0 |
| Padded retained | `P+occupation_scratch` | `P` | 0 |
| No cache | 0 | 0 | 0 |

The bounded occupation table is at most 64 KiB per worker and 8 MiB per team.
The planner treats the basis-build, cache-build and solver phases separately;
it does not sum arrays that are not simultaneously live. Process RSS can
exceed the declared array payload. Spool page cache is operating-system
memory and is not included in process RSS or these array formulas.

`ED2_BASIS_BUILD=two_pass` removes per-state retained candidate buffers and
allocates the final rank and normalization arrays exactly after a counting
pass. Its resident basis is `16*D` bytes plus at most 8 MiB of partition
metadata, existing model/symmetry/rank tables, and per-worker scratch.
The second enumeration trades work for lower peak memory. The retained
builder remains available. Its temporary capacity depends on the build;
without `--basis-extra-bytes` the planner reports its basis peak as unknown
and does not approve all phases.

The JSON distinguishes `fits_payload_budget` from a guarantee of execution.
It reports an estimate under the supplied auxiliary-memory assumptions.
Exit 0 means every estimated phase fits the chosen payload budget; exit 2
means that a phase does not fit or a phase peak is unknown. Invalid dimensions
and unsafe CSR terminal offsets are rejected. The planner never infers a
dimension from a particle count or changes compiler integer defaults.

## Runtime allocation guard

`ED2_MEMORY_LIMIT_BYTES` is an optional positive decimal int64 byte budget.
Before major cache, solver and restart allocations, ED2 checks the
explicitly modeled simultaneous array payload and gives a diagnostic when
that payload exceeds the budget. The initial exact and temporary
combinatorial counting tables are checked before allocation, as is the
cumulative table together with the retained exact table. Each table contains
`(NOS+2)*(NODmax+1)` int64 entries; the two named live tables therefore
require `16*(NOS+2)*(NODmax+1)` bytes in addition to resident input/tables.
Compiler-generated temporaries (including any required transpose temporary)
are not included in this explicit payload. The two-pass basis builder checks its final
arrays together with known resident input and basis tables, and the lex
candidate counting table is checked before allocation. Solvers include their
returned vectors, Krylov/restart work arrays, resident input/cache storage
and queried LAPACK workspaces. Allocation `STAT` failures are also reported
explicitly.

The retained basis builders' candidate-buffer growth is not fully covered by
this runtime budget. Use `ED2_BASIS_BUILD=two_pass` for capacity-limited jobs;
the retained builders remain available for smaller problems and comparisons.

This is a necessary-fit guard, not an operating-system RSS limiter. Internal
compiler temporaries, existing symmetry/rank tables not counted by a given
caller, runtime mappings, allocator overhead and thread stacks still need
headroom. Set it below the scheduler allocation and use the phase planner
with the actual auxiliary requirements. The capacity runner additionally
limits the child address space, checks node/cgroup availability, and retains
an explicit reserve. It does not silently select an ILP64 library or replace
a failed requested calculation with a smaller physical problem.

## Reproducible controls

| Setting | Default | Capacity behavior |
| --- | --- | --- |
| `ED2_BASIS_BUILD=retained\|two_pass` | `retained` | `two_pass` counts and then fills exact final basis arrays; both colex and lex conventions are preserved. |
| `ED2_MEMORY_LIMIT_BYTES` | Unset | Checks modeled simultaneous payload before major allocations; callers must reserve unmodeled memory. |
| `ED2_CHECKPOINT_FORMAT=auto\|v2\|v3` | `auto` | V3 above65,536 retained states; V3 limits rank/norm verification scratch to1MiB and uses bounded records. |
| `ED2_CACHE_OCCUPATIONS=0\|1` | `1` | Bounded integer occupation lookup with a generic counting fallback; read only while building cached rows. |
| `ED2_CSR_SPOOL_FIRST_TOUCH=0\|1` | `1` | Parallel initial writes to final spool-restored CSR arrays. |
| `ED2_CSR_PARALLEL_PACK=0\|1` | `1` | Parallel ordered padded-to-CSR copy. |

Top-level cache enable flags remain off by default. The three accelerators
can be disabled independently. They use no three-particle identities or
geometry-specific transition bound. Translation-based basis conventions
remain separately selectable with the existing representative controls.

## PRESTO one-job qualification

Keep the source directory unchanged during the job. Configure the compiler
and LP64 libraries already used successfully on PRESTO, for example:

```bash
export ED2_FC=gfortran
export ED2_FCFLAGS='-O2 -fopenmp'
export ED2_LIBS='-llapack -lblas'
export BLASDIR="$HOME/ED2_XDiag_benchmark_20261120/ed2_latest_main_presto_20261120/blas_private/lib"
```

The compute-node interpreter is chosen on that node; it is not inferred from
the login-node `/usr/bin/python3`. Python 3.6 is supported. If necessary set
`ED2_CAPACITY_COMPUTE_PYTHON=/bin/python3` before submission.

```bash
JOBID=$(bash tests/large_capacity/capacity_submit.sh smoke)
bash tests/large_capacity/capacity_status.sh
```

The smoke profile requests 4 CPUs, 8 GiB, a 45-minute debug allocation and a
2,400-second internal budget. It limits physical array payload to 256 MiB.
After smoke passes, submit the full capacity profile:

```bash
JOBID=$(bash tests/large_capacity/capacity_submit.sh capacity)
RUN="$PWD/results/capacity-capacity-$JOBID"
tail -n 30 -F "$RUN.job.log"
```

This requests 96 CPUs, 64 GiB and 12 hours on one exclusive host, with a
39,600-second internal budget. Tests run as serial child processes with
OpenMP within each native test; the campaign never overlaps large allocations.
`--memory-gib` and `--cpus` can reduce a submission's resources but cannot
increase the profile limits. CPU affinity and Linux cgroup limits are recorded.
The native fixture checks its exact array payload before allocation; the
runner also sets a process address-space limit and checks available memory
before each physical case. Allocation and oracle failures fail the job.

`capacity_status.sh` reads the latest recorded submission, so it also works
after reconnecting when `$RUN` is unset. The evidence archive is adjacent to
the run directory. It contains source snapshots and SHA-256 hashes, compiler
and BLAS checks, generic-model inputs, small checkpoint fixtures and proofs, numerical error
records, status files and logs. Large synthetic arrays are not written to
disk. Final native RSS is the per-child Linux `wait4` high-water mark; periodic
progress uses sampled `/proc` values. Neither is an operating-system page-cache
measurement or a simultaneous sum over a process tree.

The job's outcomes are explicit:

- `PASS`: all requested gates and physical cases completed. For the capacity
  profile this also requires an actual CSR offset above `INT32_MAX`.
- `PARTIAL`: the RAM-bounded cases passed, but a smaller allocation could not
  physically cross the CSR offset limit. Exit code 2.
- `INCOMPLETE`: a signal or the time budget stopped the campaign. Exit code 2.
- `FAIL`: compilation, allocation, library contract or numerical validation
  failed. Exit code 1.

No outcome from this suite alone certifies a two-billion-state physical
Hamiltonian, a particular model's raw-rank representability, or a full solver
at the largest physical CSR fixture. The native endpoint arithmetic, generic
small-model behavior, large retained-record storage and actual solver-scale
limits are reported separately.
