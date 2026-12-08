#!/usr/bin/env python3
"""Geometry-independent LP64 array-payload planning (Python 3.6+).

All arithmetic is Python integer arithmetic. No basis or matrix is allocated.
This is an explicit-input capacity calculation, not a model dimension oracle
or a prediction of process RSS. Caller-supplied auxiliary memory must include
the actual spin, symmetry, rank, solver and thread working storage.
"""
from __future__ import print_function
import argparse
import json

INT32_MAX = (1 << 31) - 1
INT64_MAX = (1 << 63) - 1
GIB = 1 << 30


def integer(value, name, minimum=0, maximum=INT64_MAX):
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(name + ' must be an integer')
    if value < minimum or value > maximum:
        raise ValueError('{} must be in [{}, {}]'.format(name, minimum, maximum))
    return value


def plan(dimension, records, width, method='spool', vectors=4,
         batch_rows=64, threads=1, auxiliary_bytes=0,
         basis_method='two_pass', basis_extra_bytes=None,
         solver_extra_bytes=0, memory_bytes=64 * GIB, fraction_percent=75,
         reserve_bytes=GIB, occupations=True):
    """Return phased array peaks; unknown retained-basis workspace stays unknown.

    `auxiliary_bytes` is resident through every phase. `solver_extra_bytes`
    excludes the explicitly counted complex vectors. `basis_extra_bytes`
    excludes resident basis records and all auxiliary memory. two_pass basis
    includes the maximum bounded 8-MiB partition-count table. Occupation
    scratch is conservatively counted at its 8-MiB team / 64-KiB worker cap.
    """
    integer(dimension, 'dimension', 1, INT32_MAX)
    integer(records, 'records')
    integer(width, 'width', 1, INT32_MAX)
    integer(vectors, 'vectors', 0, INT32_MAX)
    integer(batch_rows, 'batch_rows', 1, 65536)
    integer(threads, 'threads', 1, INT32_MAX)
    for name, value in [('auxiliary_bytes', auxiliary_bytes),
                        ('solver_extra_bytes', solver_extra_bytes),
                        ('memory_bytes', memory_bytes), ('reserve_bytes', reserve_bytes)]:
        integer(value, name)
    integer(fraction_percent, 'fraction_percent', 1, 100)
    if basis_method not in ('resident', 'two_pass', 'retained'):
        raise ValueError('unknown basis method')
    if method not in ('none', 'padded', 'padded_pack', 'two_pass', 'spool', 'synthetic_csr'):
        raise ValueError('unknown cache method')
    if method != 'none' and records > dimension * width:
        raise ValueError('records exceeds dimension * certified row width')
    if records >= INT64_MAX:
        raise ValueError('terminal CSR offset records+1 exceeds int64')
    if basis_extra_bytes is not None:
        integer(basis_extra_bytes, 'basis_extra_bytes')
    basis = 16 * dimension
    rowptr = 8 * (dimension + 1)
    csr_records = 20 * records
    csr = rowptr + csr_records
    padded = 20 * dimension * width
    staging = 20 * min(batch_rows, dimension) * width
    occupation = min(64 * 1024 * threads, 8 * 1024 * 1024) if occupations else 0
    vector_bytes = 16 * dimension * vectors
    count_table = 8 * 1024 * 1024 if basis_method == 'two_pass' else 0
    disk = 0
    if method == 'none':
        cache_resident = cache_peak = 0
        occupation = 0
    elif method == 'padded':
        cache_resident = padded
        cache_peak = padded + occupation
    elif method == 'padded_pack':
        cache_resident = csr
        cache_peak = max(padded + occupation, padded + csr)
    elif method == 'two_pass':
        cache_resident = csr
        cache_peak = csr + staging + occupation
    elif method == 'spool':
        cache_resident = csr
        cache_peak = max(rowptr + 2 * staging + occupation, csr)
        disk = csr_records
    else:
        # The native synthetic fixture constructs CSR in place and retains
        # the two explicitly counted vectors while constructing it.
        cache_resident = cache_peak = csr
        occupation = 0
    if basis_method == 'retained' and basis_extra_bytes is None:
        basis_peak = None
    else:
        basis_peak = basis + count_table + (basis_extra_bytes or 0) + auxiliary_bytes
    cache_phase = basis + cache_peak + auxiliary_bytes
    solver_phase = basis + cache_resident + vector_bytes + solver_extra_bytes + auxiliary_bytes
    if method == 'synthetic_csr':
        cache_phase += vector_bytes
    peaks = {'basis': basis_peak, 'cache_build': cache_phase, 'solver': solver_phase}
    known_peak = max(value for value in peaks.values() if value is not None)
    usable = max(0, memory_bytes * fraction_percent // 100 - reserve_bytes)
    # An unallocated alternative (e.g. hypothetical full padded storage when
    # using spool) may exceed int64; that is not a rejection of the chosen path.
    int64_ok = known_peak <= INT64_MAX and disk <= INT64_MAX
    return {
        'schema': 'ed2-capacity-plan-v1',
        'dimension': dimension, 'dimension_limit': INT32_MAX,
        'records': records, 'row_width': width, 'cache_method': method,
        'basis_method': basis_method, 'complex_vectors': vectors,
        'csr_rowptr_extent': dimension + 1,
        'csr_terminal_offset': records + 1,
        'csr_offsets_cross_int32': records + 1 > INT32_MAX,
        'components_bytes': {
            'basis_rank_and_norm': basis, 'csr_rowptr': rowptr,
            'csr_targets_and_coefficients': csr_records, 'csr_total': csr,
            'padded_cache': padded, 'direct_one_batch': staging,
            'occupation_scratch_bound': occupation,
            'basis_partition_count_bound': count_table,
            'complex_vectors': vector_bytes, 'resident_auxiliary': auxiliary_bytes,
            'solver_extra': solver_extra_bytes, 'scratch_file': disk,
            'retained_cache': cache_resident,
        },
        'phase_array_payload_bytes': peaks,
        'known_peak_array_payload_bytes': known_peak,
        'all_phase_peaks_known': basis_peak is not None,
        'int64_byte_arithmetic_fits': int64_ok,
        'memory_budget_bytes': memory_bytes,
        'payload_fraction_percent': fraction_percent,
        'additional_reserve_bytes': reserve_bytes,
        'usable_payload_bytes': usable,
        'fits_payload_budget': int64_ok and known_peak <= usable,
        'estimated_all_phases_fit': (basis_peak is not None and int64_ok and known_peak <= usable),
        'qualification': 'array estimate only; auxiliary input must cover actual model and runtime workspace',
        'excluded': ['allocator overhead', 'runtime and shared-library mappings',
                     'OpenMP stacks unless supplied as auxiliary',
                     'operating-system scratch-file page cache',
                     'unlisted model or solver allocations'],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dimension', type=int, required=True)
    parser.add_argument('--records', type=int, required=True)
    parser.add_argument('--width', type=int, required=True)
    parser.add_argument('--method', default='spool',
        choices=('none', 'padded', 'padded_pack', 'two_pass', 'spool', 'synthetic_csr'))
    parser.add_argument('--vectors', type=int, default=4)
    parser.add_argument('--basis-method', choices=('resident', 'two_pass', 'retained'), default='two_pass')
    parser.add_argument('--basis-extra-bytes', type=int)
    parser.add_argument('--auxiliary-bytes', type=int, default=0)
    parser.add_argument('--solver-extra-bytes', type=int, default=0)
    parser.add_argument('--batch-rows', type=int, default=64)
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--memory-gib', type=int, default=64)
    parser.add_argument('--fraction-percent', type=int, default=75)
    parser.add_argument('--reserve-mib', type=int, default=1024)
    parser.add_argument('--no-occupations', action='store_true')
    args = parser.parse_args()
    try:
        result = plan(args.dimension, args.records, args.width, args.method,
            args.vectors, args.batch_rows, args.threads, args.auxiliary_bytes,
            args.basis_method, args.basis_extra_bytes, args.solver_extra_bytes,
            args.memory_gib * GIB, args.fraction_percent, args.reserve_mib * (1 << 20),
            not args.no_occupations)
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0 if result['estimated_all_phases_fit'] else 2


if __name__ == '__main__':
    raise SystemExit(main())
