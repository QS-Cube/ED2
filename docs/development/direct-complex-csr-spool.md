# Single-generation CSR with scratch storage

## Purpose and explicit selection

The direct CSR builder normally generates each Hamiltonian row twice:
first to count the retained records, then to fill exact-sized CSR arrays.
`ED2_CSR_DIRECT_METHOD=spool` offers a separate, opt-in construction method.
It generates each row once, temporarily writes the ordered records to an
unnamed scratch file, and reads them into exact-sized final CSR arrays.
The physical row generator, retained zeros and duplicate targets, complex
coefficients, row order, and CSR H*x implementation are shared with the
existing method.

```bash
export ED2_CSR_COMPLEX_CACHE=1
export ED2_CSR_RELEASE_PADDED_CACHE=1
export ED2_CSR_DIRECT_BUILD=1
export ED2_CSR_DIRECT_METHOD=spool
export ED2_CSR_DIRECT_BATCH_ROWS=4096
./source/QS3ED2 < input.dat > spool-csr.log
```

The batch setting accepts 1 through 65536 and defaults to 64. Choose it
with the actual row-capacity bound and available memory in mind. The
method setting accepts exactly `two_pass` or `spool` after surrounding
spaces are trimmed; it is read only when direct construction is active.
The direct-builder requirements are unchanged: complex CSR, padded-cache
release, a positive reduced dimension, and a fully cached matrix.
The historical padded cache remains the overall default. Direct mode
continues to use `two_pass` unless explicitly overridden.

## Construction and integer boundaries

Each batch uses the existing physical row generator to fill bounded
staging arrays and record the number of occupied records in each row.
After the OpenMP region, a checked int64 prefix sum forms the final row
offsets. A parallel copy packs the occupied records in their original
order into contiguous target and coefficient buffers. A single thread
writes those buffers sequentially to the scratch stream, without storing
the unused padded capacity.

After the last batch, the builder releases the padded and packed staging
buffers. It allocates the final target and coefficient arrays to exactly
the retained record count, then reads each batch directly into its final
contiguous spans. The row pointers determine all spans; no row generator
is called during this read. The scratch file is closed and deleted before
the builder returns.

CSR offsets, entry counts, stream positions and byte-accounting arithmetic
use int64. Reduced row and target indices retain their int32/LP64 contract.
The implementation checks products and sums before allocation or stream
operations, checks the native stream representation, and verifies the
expected stream size and final position. It checks I/O status rather than
accepting a partial write or read. Handled I/O errors explicitly close the
scratch file with deletion and terminate with a diagnostic; they do not
silently switch methods or expose a completed cache.

## Memory and scratch capacity

Let `D` be the reduced dimension, `E` the retained record count, `W` the
padded row capacity, and `B=min(D,batch_rows)`. In the supported layout,
an int32 target and complex128 coefficient occupy 20 bytes per record.
Define `R=8*(D+1)`, `S=20*W*B`, and `C=R+20*E`.

| Method | Simultaneous cache-array payload upper bound | Temporary file payload | Physical row generations |
| --- | ---: | ---: | ---: |
| Direct `two_pass` | `C+S` | 0 | `2*D` |
| Direct `spool` | `max(R+2*S, C)` | `20*E` | `D` |
| Padded, then pack/release | `C+20*W*D` | 0 | `D` |

The spool method can use **more** staging memory than `two_pass` for a tiny
problem or an excessively large batch. The formula, rather than the name
of the method, determines its bound. The final CSR size is unchanged.

These are array-payload and file-payload bounds, not process RSS or a batch
scheduler's total memory charge. Basis arrays, thread stacks, allocation
metadata, compiler I/O buffers and filesystem page cache are additional.
A scratch filesystem backed by RAM can consume memory comparable to the
file payload. A disk-backed file can also populate the OS page cache.
Record the scratch filesystem and the scheduler's memory measurement when
comparing methods.

For the previously measured L8, four-flip full-Oh case, `D=125820`,
`E=3126102`, explicit `W=25`, and `B=4096`. Arithmetic gives final CSR
payload 63,528,608 bytes, direct two-pass payload bound 65,576,608 bytes,
spool array-payload bound 63,528,608 bytes, and scratch payload 62,522,040
bytes. This is a capacity calculation from the previous experiment,
**not a new spool timing or RSS measurement**.

## Scratch placement and performance interpretation

The native builder uses standard Fortran `STATUS='SCRATCH'`, unformatted
stream I/O. The compiler runtime chooses a fresh unnamed file; ED2 never
overwrites a named user file. On GNU Fortran, set `TMPDIR` to a suitable
temporary directory. GNU may fall back to a system temporary directory
if the requested location cannot be used. Intel Fortran on Linux searches
`FORT_TMPDIR`, then `TMPDIR`, and otherwise uses the current directory.
Set both environment variables to the same existing writable directory
when comparing these compilers. These are runtime-specific behaviors:
see the [GNU TMPDIR documentation](https://gcc.gnu.org/onlinedocs/gfortran/TMPDIR.html)
and [Intel OPEN STATUS documentation](https://www.intel.com/content/www/us/en/docs/fortran-compiler/developer-guide-reference/2026-1/open-status-specifier.html).

Normal completion and handled I/O failures delete the file. Do not assume
portable cleanup after a machine crash or forced process termination.
Use the cluster's job-local scratch policy for such cleanup.

Avoid inferring speed from the number of row generations alone. The spool
method removes repeated representative searches, but adds packing and
sequential writes and reads. Its benefit depends on the Hamiltonian,
thread count, scratch filesystem and caching state. Compare full cache
construction time on the same node with matched trials. Keep H*x timing
separate: both methods produce the same final arrays and use the same
matrix-vector kernel. No PRESTO spool speedup is established by this change.

Identical arrays do not guarantee identical H*x timings. In the original
spool implementation, readback and padded packing were serial, whereas
the two-pass builder filled final spans in parallel. This could change
first-touch placement on a NUMA machine. The later capacity-enabled
development source adds default-on parallel first touch of spool CSR
arrays before serial readback, and parallel padded packing. These are
independently controllable; actual placement depends on runtime and OS.
See [single-node capacity](near-int32-capacity.md) for the controls.
Measure H*x for all methods with the same affinity policy; do not remove
those measurements when interpreting a faster construction time.

## Regression coverage

`tests/cpc_csr_direct_build_regression.py` compares padded, packed/released,
direct `two_pass`, and direct `spool` construction for mixed spin-1/2 and
spin-1 models with real XYZ, complex DM, U(1) XXZ, and full exchange tensors.
It checks full ordered CSR-array fingerprints, two complete complex H*x
vectors, small independent dense-H references, coefficient-bound settings,
partial final batches, and batch limits. Under GNU `-Ofast`, the existing
padded-versus-CSR floating-point tolerance policy remains in force;
different direct construction methods must still agree exactly.

The suite also checks invalid method and batch settings, reported array
and disk payloads, and physical row-generation counts. A child-only POSIX
file-size limit exercises a real scratch-write failure and deletion where
that facility is available. The GNU 13/14 workflows run the direct suite
under `-O2` and `-Ofast`; the Intel ifx workflow runs it under its precise
LP64 build. Check the CI result for the exact revision being used.
