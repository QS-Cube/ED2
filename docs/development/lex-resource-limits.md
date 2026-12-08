# Configurable certified lex resource limits

`ED2_REPRESENTATIVE=lex` is an explicit choice of representative convention.
The default remains `colex`, and this change preserves the existing lex
certification, rank ordering, normalization and transporter phases. It exposes
resource ceilings that previously prevented a larger valid group from being
prepared even when the node had sufficient memory.

The implementation accepts the same six site permutations, local occupation
capacities and one-dimensional characters as before. No particle-count,
translation-coordinate or cubic-lattice case is added to production code.
The cubic examples in the [PRESTO campaign](lex-capacity-presto.md) are test
inputs only.

## Controls and defaults

| Environment variable | Default | Accepted values |
| --- | ---: | --- |
| `ED2_LEX_MAX_WORDS` | `200000` | Decimal integer from 1 through 2,147,483,646 |
| `ED2_LEX_MAX_STABILIZER` | `4096` | Decimal integer from 1 through 1,048,576 |
| `ED2_LEX_MAX_TABLE_BYTES` | `268435456` | Positive decimal signed-int64 byte count |

These variables are read only on the lex route. An unset value keeps its
default. Empty values, signs, fractions, exponent notation, embedded separators
and overflow are rejected. Leading and trailing blanks are permitted. The
two ordinary-integer limits preserve headroom for dictionary sizes, loop
termination and endpoint arithmetic. They are implementation limits, not a
promise that their maximum setting is computationally practical.

The table limit covers the modeled peak of the lex tables and explicit setup
workspace, including overlapping old/new buffers during growth and allocated
point-index descriptors. Its default is 256 MiB. Raising a word ceiling does
not automatically raise this separate memory ceiling.

For a separately budgeted larger calculation, for example:

```bash
export ED2_REPRESENTATIVE=lex
export ED2_BASIS_BUILD=two_pass
export ED2_LEX_MAX_WORDS=2000000
export ED2_LEX_MAX_TABLE_BYTES=17179869184
```

The last value is a 16-GiB allowance for symmetry preparation; it is not the
whole-job budget. Set `ED2_MEMORY_LIMIT_BYTES` from the allocated memory and
the actual simultaneous model, basis, cache and solver arrays, leaving room
for the operating system and unmodeled runtime storage. The PRESTO campaign
derives both settings and checks the node and cgroup headroom.

No failed lex request silently switches to another convention or a smaller
physical problem. A failed resource check reports its cause and stops.

## Memory accounting across calculation phases

The input reader checks the six-dimensional phase table and other input arrays
before allocation, using checked int64 products. During lex setup, the process
budget first reserves existing input arrays, basis counting tables and any
already allocated vectors, plus the temporary copy of the six generators.
The remaining allowance bounds lex tables and setup workspace:

\[
B_{\mathrm{lex,eff}}=\min\left(B_{\mathrm{lex,requested}},
 B_{\mathrm{process}}-B_{\mathrm{resident}}-B_{\mathrm{generators}}\right).
\]

If the process budget is unset, the requested lex ceiling alone applies.
Every explicit lex table reservation uses this effective bound.

After setup, the input memory-accounting routine observes the resident lex
counter through a pointer to a saved module variable. Cache construction,
Lanczos, thick-restart Lanczos, dense solver and checkpoint/restart guards
therefore include the current symmetry tables. A reset or failed setup sets
the same counter to zero; repeated setup does not add the previous tables
again. The basis guard no longer adds a duplicate copy of this counter.

These checks describe explicitly modeled major arrays. They do not impose an
RSS limit or account for every compiler temporary, worker stack, allocation
header, library mapping or operating-system page cache. Independent scheduler
limits and an explicit reserve remain necessary for capacity jobs. The
retained basis builder's temporary growth still has the limitations documented
in the [single-node capacity guide](near-int32-capacity.md).

## What becomes possible, and what remains expensive

For the periodic simple-cubic full-Oh test generators, the original ordered
word count is `48*L**3`. Thus the default word cap admits `L=16` and rejects
`L=17`. This is a limit of that chosen input and lex setting; it is not a
universal maximum lattice length in ED2.

The current algorithm stores full-site transporter permutations. For a
transitive action on `N` sites, its two main transporter arrays occupy
`8*N*(N+1)` bytes. Disconnected actions retain corresponding arrays for each
point orbit; the implementation now checks their aggregate lower bound before
building the first orbit. Stabilizer tables, metadata and temporary work add
to this lower bound.

| Cubic test length | Sites | Ordered words | Two principal transporter arrays |
| ---: | ---: | ---: | ---: |
| 16 | 4,096 | 196,608 | about 128 MiB |
| 18 | 5,832 | 279,936 | about 260 MiB |
| 24 | 13,824 | 663,552 | about 1.42 GiB |
| 32 | 32,768 | 1,572,864 | about 8.00 GiB |

Increasing the ceilings does not remove quadratic table storage, serial setup
cost, candidate enumeration, or the Hamiltonian builder's general bond scan.
The reduced-basis INT32 limit and raw-rank INT64 limit also remain unchanged.
The campaign consequently reports setup, basis and optional cache/H*x stages
separately. Completion of a basis stage establishes that basis calculation,
not an unmeasured large eigensolve.

The [completed PRESTO L16–32 campaign](../vp/lex-capacity-results.md)
records basis and cached matrix-action results using these opt-in limits.
Those measured cases do not extend the evidence to an eigensolver or to
the theoretical int32 endpoint.

## Validation

`tests/lex_limits_regression.py` compares default, explicit-default and raised
limits against an independent full-word/occupation oracle. It covers mixed
local spins, disconnected actions, complex characters, relabelled sites,
both representative conventions, retained/two-pass construction, repeated
setup and OpenMP teams. An optional frozen source directory verifies exact
rank, normalization and transporter output against the preceding main.

Boundary tests cover malformed settings, endpoint values, aggregate orbit
memory refusal and more than 200,000 duplicate input words on a tiny group.
The latter crosses the old word limit without conflating it with large memory
capacity. `tests/lex_resource_memory.py` checks setup/reset ownership and
input/cache/solver/checkpoint budget behavior. The existing certified-group,
physical-equivalence, capacity, checkpoint and compiler CI gates remain in
place.

Reported point-descriptor sizes can differ between compilers. Numerical
fingerprints must remain exact within each convention; historical byte counts
that omitted those descriptors are not a correctness reference.
