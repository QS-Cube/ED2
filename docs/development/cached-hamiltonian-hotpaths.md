# Cached Hamiltonian work and exact arithmetic

The fully cached complex H*x action now avoids dispatching an OpenMP
region that has no rows to process. The change is automatic and adds no
environment setting, working array, cache format, representative
convention, or integer interface. Cache construction is unchanged.

## Skip the empty uncached H*x region

`ham_to_vec_wave_vector` first evaluates the cached rows, then evaluates
any remaining rows directly from the physical operators. When
`wk_dim == lv`, the first loop has already computed every output row.
The routine now returns after that loop's OpenMP synchronization.

This avoids dispatching an additional OpenMP region with zero iterations
on every fully cached call. It applies to both padded and complex CSR
storage. Partially cached and uncached actions continue into the original
physical loop. No arithmetic expression or record accumulation order in
H*x is changed.

The removed cost depends on the OpenMP runtime, thread count and waiting
policy. Its fraction of total time is expected to become smaller when
each H*x application does more work; do not extrapolate a small-matrix
speedup to a large matrix or to a complete eigensolve.

## Qualification

`tests/cpc_cache_hotpath_regression.py` covers mixed spin-1/2 and spin-1
full-tensor interactions, a vacuum sector, fixed and variable one-slot
occupations, sparse negative/complex interactions, and an empty
Hamiltonian. It exercises fully padded, retained CSR, released CSR,
two-pass, spool, partially cached and uncached actions with one and four
threads. There are 82 cases; each checks two nonreal complex vectors
against an independently formed dense Hamiltonian.

When a reference executable is supplied, all old/new H*x bit patterns
within the same layout and all ordered CSR bytes must match exactly.
GNU CI builds the reference from commit
`2e2fad6d45b8d8dc6be72981d9f7abb526192112`, using the same test driver and
compiler flags. The Direct CSR workflow resolves that commit from the
candidate's own full Git history, checks ancestry and the pinned tree
`e26ec1cd65d5e6045a772fa9be1f0e822285981e`, and saves the reference
checkout receipt alongside the validation output. It does not require a
separate checkout of the development fork. It retains that cross-build requirement under both `-O2`
and `-Ofast`. Only comparisons between different layouts use the
established fast-math tolerance when explicitly requested. Partial and
uncached layouts retain their established numerical comparison because
they multiply individual diagonal contributions before summation.

The existing broader direct-CSR regression and historical-main bitwise
comparison remain in CI. Intel ifx runs the focused cases under its
precise LP64 policy. Consult the checks for the exact revision rather
than treating the existence of a workflow as a successful run.

## Other experiments

A private scalar accumulator for each H*x row was evaluated separately.
It changed GNU `-Ofast` output bits relative to the previous
implementation, so that alternative was excluded. The accepted
implementation retains the original H*x arithmetic statements.

A thread-private table of integer site occupations was also prototyped
to replace repeated `COUNT` scans during row construction. It passed
old/new ordered-CSR and H*x comparisons, but local construction timings
did not establish a consistent benefit across the tested sizes and
thread counts. That prototype was not part of the accepted empty-loop source change.
In particular, that change added no occupation-table allocation or
new construction-memory requirement. The later capacity-enabled
development source independently includes a default-on bounded integer
occupation lookup with a counting fallback. See
[single-node capacity](near-int32-capacity.md) for its control and
scratch limits; this is a separate optimization and evidence scope.

## Performance evidence boundary

Evaluate construction time separately from H*x time, using identical
inputs, cache methods, thread placement, flags and measurement lengths.
Alternate the old/new execution order and retain all trials. Full basis,
ordered CSR and H*x fingerprints must agree before timing comparisons are
accepted. A local timing result does not establish a PRESTO speedup.

PRESTO scale-up source snapshots based on
`2e2fad6d45b8d8dc6be72981d9f7abb526192112` precede this change. They remain
valid measurements of that snapshot; evaluating this change requires a
new matched comparison with the source revisions recorded.
