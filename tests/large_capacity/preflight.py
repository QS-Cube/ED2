#!/usr/bin/env python3
"""Exact cubic Gamma-sector counts and analytical cache payload estimates.

This tool never enumerates a large many-body basis or allocates a Hamiltonian.
The model is periodic simple-cubic spin-1/2, isotropic nearest-neighbour J=1,
fixed spin-flip number, and either translations or translations times full Oh,
with the trivial character. Memory results are array payloads, not process RSS.
"""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
import json
from math import comb, gcd
from pathlib import Path
import time


INT32_MAX = (1 << 31) - 1
INT64_MAX = (1 << 63) - 1
IDENTITY = ((0, 1, 2), (1, 1, 1))
DEFAULT_CASES = [(4, 7), (8, 4), (10, 4), (12, 4), (16, 3)]


def orientations():
    """The 48 signed coordinate permutations, including inversion."""
    return product(permutations(range(3)), product((-1, 1), repeat=3))


def fixed_point_constraints(length, orientation, max_power):
    """Describe the solutions of g**k(x)=x for g(x)=R*x+t modulo L.

    For each cycle of the signed coordinate permutation R**k, substitution
    leaves one equation (1-sign_product)*x = linear_form(t) mod L.
    Its number of solutions is gcd(1-sign_product, L) when that gcd divides
    the right hand side, and zero otherwise. Different coordinate cycles
    are independent. This uses integer congruences, including even L.
    """
    perm, signs = orientation
    power_perm, power_signs = IDENTITY
    shift = [[0] * 3 for _ in range(3)]
    result = []
    for _ in range(max_power):
        power_perm = tuple(power_perm[perm[i]] for i in range(3))
        power_signs = tuple(signs[i] * power_signs[perm[i]] for i in range(3))
        shift = [[signs[i] * shift[perm[i]][j] + int(i == j)
                  for j in range(3)] for i in range(3)]
        seen = set()
        multiplicity = 1
        constraints = []
        for start in range(3):
            if start in seen:
                continue
            cursor, factor = start, 1
            coefficients = [0, 0, 0]
            while cursor not in seen:
                seen.add(cursor)
                for j in range(3):
                    coefficients[j] += factor * shift[cursor][j]
                factor *= power_signs[cursor]
                cursor = power_perm[cursor]
            modulus = gcd(1 - factor, length)
            multiplicity *= modulus
            coefficients = tuple(value % modulus for value in coefficients)
            if any(coefficients):
                constraints.append((modulus, *coefficients))
        result.append((multiplicity, tuple(constraints)))
    return result


def fixed_points(constraints, translation):
    multiplicity, equations = constraints
    tx, ty, tz = translation
    for modulus, a, b, c in equations:
        if (a * tx + b * ty + c * tz) % modulus:
            return 0
    return multiplicity


def short_cycles(fixed):
    """Recover counts of cycles of each length from fixed points of powers."""
    cycles = []
    for k, count in enumerate(fixed, 1):
        count -= sum(d * cycles[d - 1] for d in range(1, k) if k % d == 0)
        if count < 0 or count % k:
            raise AssertionError('invalid permutation-cycle multiplicity')
        cycles.append(count // k)
    return tuple(cycles)


@lru_cache(maxsize=4096)
def fixed_subsets(cycles, magnons):
    """Coefficient of z**m in product_k (1+z**k)**cycles[k-1]."""
    coefficients = [1] + [0] * magnons
    for k, count in enumerate(cycles, 1):
        if not count:
            continue
        updated = [0] * (magnons + 1)
        for occupied_cycles in range(min(count, magnons // k) + 1):
            shift = k * occupied_cycles
            factor = comb(count, occupied_cycles)
            for old_degree in range(magnons + 1 - shift):
                updated[old_degree + shift] += factor * coefficients[old_degree]
        coefficients = updated
    return coefficients[magnons]


def orbit_counts(length, magnons):
    """Exact Burnside averages over 48*L**3 affine operations."""
    nsites = length ** 3
    if not 0 <= magnons <= nsites:
        raise ValueError('spin-flip number must be between zero and L**3')
    # A subset and its complement have the same stabilizer.
    degree = min(magnons, nsites - magnons)
    full_sum = translation_sum = 0
    profiles = Counter()
    for orientation in orientations():
        constraints = fixed_point_constraints(length, orientation, degree)
        identity = orientation == IDENTITY
        for translation in product(range(length), repeat=3):
            cycles = short_cycles(tuple(fixed_points(item, translation)
                                        for item in constraints))
            invariant = fixed_subsets(cycles, degree)
            full_sum += invariant
            if identity:
                translation_sum += invariant
            profiles[cycles] += 1
    if translation_sum % nsites or full_sum % (48 * nsites):
        raise AssertionError('Burnside sum is not divisible by the group order')
    # Native get_ltd_rep_combination computes every population column through
    # NODmax, even for a fixed sector NODmin=NODmax. Complement duality in the
    # mathematical oracle does not change those native intermediate entries.
    largest_native_coefficient = comb(nsites, min(magnons, nsites // 2))
    return {
        'length': length,
        'sites': nsites,
        'spin_flips': magnons,
        'raw_dimension': comb(nsites, magnons),
        'native_fixed_sector_count_table_maximum': largest_native_coefficient,
        'native_fixed_sector_count_table_int64_fits': largest_native_coefficient <= INT64_MAX,
        'translation_dimension': translation_sum // nsites,
        'full_oh_dimension': full_sum // (48 * nsites),
        'translation_burnside_sum': translation_sum,
        'full_oh_burnside_sum': full_sum,
        'translation_group_order': nsites,
        'full_oh_group_order': 48 * nsites,
        'short_cycle_profile_count': len(profiles),
    }


def cache_bounds(length, magnons, dimension, vectors, mnte=None):
    """Bounds for retained records, with no merging of duplicate targets."""
    if length < 3:
        raise ValueError('six-distinct-neighbour cache bounds require L >= 3')
    nsites = length ** 3
    occupied = min(magnons, nsites - magnons)
    # For an occupied set S, the number of hops is the edge boundary
    # 6*|S|-2*e(S). Even-L cubic lattices are bipartite. Otherwise use
    # the general simple-graph bound. Both bounds can be non-sharp.
    internal_upper = min(3 * occupied,
                         occupied * occupied // 4 if length % 2 == 0
                         else occupied * (occupied - 1) // 2)
    records_per_row_lower = 1 + 6 * occupied - 2 * internal_upper
    records_per_row_upper = 1 + 6 * occupied
    entries_lower = dimension * records_per_row_lower
    entries_upper = dimension * records_per_row_upper
    rowptr_bytes = 8 * (dimension + 1)
    csr_lower = rowptr_bytes + 20 * entries_lower
    csr_upper = rowptr_bytes + 20 * entries_upper
    basis_bytes = 16 * dimension  # int64 representative and real64 norm
    vector_bytes = 16 * dimension * vectors
    coefficient_bound_width = 6 * nsites + 1
    if mnte is not None and mnte + 1 < records_per_row_upper:
        raise ValueError('MNTE is below the proved row-capacity bound')
    width = coefficient_bound_width if mnte is None else mnte + 1
    staging_bytes = 20 * width * min(64, dimension)
    return {
        'dimension': dimension,
        'reduced_index_int32_fits': dimension <= INT32_MAX,
        'csr_rowptr_extent_int32_fits': dimension + 1 <= INT32_MAX,
        'records_per_row_lower': records_per_row_lower,
        'records_per_row_upper': records_per_row_upper,
        'retained_records_lower': entries_lower,
        'retained_records_upper': entries_upper,
        'old_int32_terminal_pointer_definitely_exceeded': entries_lower >= INT32_MAX,
        'old_int32_terminal_pointer_provably_fits': entries_upper < INT32_MAX,
        'int64_terminal_pointer_provably_fits': entries_upper < INT64_MAX,
        'csr_payload_bytes_lower': csr_lower,
        'csr_payload_bytes_upper': csr_upper,
        'csr_payload_upper_int64_fits': csr_upper <= INT64_MAX,
        'rank_and_norm_payload_bytes': basis_bytes,
        'complex_vectors': vectors,
        'complex_vector_payload_bytes': vector_bytes,
        'staging_row_width': width,
        'staging_rows': min(64, dimension),
        'direct_staging_payload_bytes_upper': staging_bytes,
        'direct_cache_payload_upper_int64_fits': csr_upper + staging_bytes <= INT64_MAX,
        'direct_cache_plus_basis_and_vectors_bytes_lower': csr_lower + basis_bytes + vector_bytes,
        'direct_cache_plus_basis_and_vectors_bytes_upper':
            csr_upper + basis_bytes + vector_bytes + staging_bytes,
        'coefficient_bounded_full_padded_cache_bytes': 20 * coefficient_bound_width * dimension,
        'proved_safe_explicit_MNTE': records_per_row_upper - 1,
    }


def site_permutation(length, orientation, translation):
    """Deliberately explicit oracle used only in small self-tests."""
    perm, signs = orientation
    result = []
    for coordinates in product(range(length), repeat=3):
        image = [(signs[i] * coordinates[perm[i]] + translation[i]) % length
                 for i in range(3)]
        result.append((image[0] * length + image[1]) * length + image[2])
    return result


def explicit_cycle_counts(mapping, degree):
    seen = set()
    result = [0] * degree
    for start in range(len(mapping)):
        if start in seen:
            continue
        cursor, period = start, 0
        while cursor not in seen:
            seen.add(cursor)
            period += 1
            cursor = mapping[cursor]
        if period <= degree:
            result[period - 1] += 1
    return tuple(result)


def enumerated_orbits(length, magnons, full_oh):
    """Orbit search on explicit subsets under a small generating set."""
    generators = [site_permutation(length, IDENTITY, vector)
                  for vector in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    if full_oh:
        generators += [site_permutation(length, orientation, (0, 0, 0))
                       for orientation in (((1, 0, 2), (1, 1, 1)),
                                           ((0, 2, 1), (1, 1, 1)),
                                           ((0, 1, 2), (-1, 1, 1)))]
    unseen = set(combinations(range(length ** 3), magnons))
    count = 0
    while unseen:
        frontier = [unseen.pop()]
        count += 1
        while frontier:
            state = frontier.pop()
            for mapping in generators:
                image = tuple(sorted(mapping[site] for site in state))
                if image in unseen:
                    unseen.remove(image)
                    frontier.append(image)
    return count


def self_test():
    """Cross-check modular powers, explicit site cycles and subset orbits."""
    affine_checks = 0
    for length in (2, 3):
        degree = 7
        for orientation in orientations():
            constraints = fixed_point_constraints(length, orientation, degree)
            for translation in product(range(length), repeat=3):
                mapping = site_permutation(length, orientation, translation)
                actual = short_cycles(tuple(fixed_points(item, translation)
                                            for item in constraints))
                expected = explicit_cycle_counts(mapping, degree)
                if actual != expected:
                    raise AssertionError((length, orientation, translation, actual, expected))
                affine_checks += 1
    orbit_checks = []
    for length, limit in ((2, 4), (3, 3), (4, 2)):
        for magnons in range(limit + 1):
            counts = orbit_counts(length, magnons)
            for sector, full in (('translation', False), ('full_oh', True)):
                expected = enumerated_orbits(length, magnons, full)
                if counts[sector + '_dimension'] != expected:
                    raise AssertionError((length, magnons, sector, counts, expected))
                orbit_checks.append(dict(length=length, spin_flips=magnons,
                                         sector=sector, dimension=expected))
    return dict(status='pass', affine_permutation_checks=affine_checks,
                explicit_subset_orbit_checks=orbit_checks)


def parse_case(value):
    try:
        length, magnons = (int(part) for part in value.split(':'))
    except ValueError as error:
        raise argparse.ArgumentTypeError('use L:spin_flips, for example 12:4') from error
    if length < 3 or not 0 <= magnons <= length ** 3:
        raise argparse.ArgumentTypeError('need L >= 3 and 0 <= spin_flips <= L**3')
    if min(magnons, length ** 3 - magnons) > 16:
        raise argparse.ArgumentTypeError('this sparse-sector preflight supports at most 16 flips or holes')
    return length, magnons


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', type=parse_case, action='append', metavar='L:M',
                        help='repeat for multiple cases; default: 4:7, 8:4, 10:4, 12:4, 16:3')
    parser.add_argument('--vectors', type=int, default=4,
                        help='number of simultaneously resident complex128 vectors (default: 4)')
    parser.add_argument('--mnte', type=int,
                        help='explicit MNTE for every case; default uses coefficient-bound width 6N+1')
    parser.add_argument('--self-test', action='store_true',
                        help='run small-space oracles; omit default candidates unless --case is supplied')
    parser.add_argument('--out', '--output', type=Path, help='write JSON here instead of stdout')
    args = parser.parse_args()
    if args.vectors < 0 or (args.mnte is not None and args.mnte < 0):
        parser.error('--vectors and --mnte must be nonnegative')
    started = time.perf_counter()
    report = {
        'method': 'integer affine Burnside with signed-permutation fixed-point congruences',
        'model': 'periodic simple-cubic spin-1/2 nearest-neighbour isotropic J=1, Gamma/trivial character',
        'memory_scope': 'array payload bounds; excludes other arrays, allocator overhead, runtime, thread stacks and BLAS; not RSS',
        'timing_scope': 'preflight calculation only; no ED2 or PRESTO runtime measurement',
        'cases': [],
    }
    if args.self_test:
        report['self_test'] = self_test()
    cases = args.case if args.case is not None else ([] if args.self_test else DEFAULT_CASES)
    for length, magnons in cases:
        counts = orbit_counts(length, magnons)
        counts['raw_dimension_int64_fits'] = counts['raw_dimension'] <= INT64_MAX
        counts['sectors'] = {
            name: cache_bounds(length, magnons, counts[name + '_dimension'],
                               args.vectors, args.mnte)
            for name in ('translation', 'full_oh')
        }
        report['cases'].append(counts)
    report['preflight_elapsed_seconds'] = time.perf_counter() - started
    output = json.dumps(report, indent=2) + '\n'
    if args.out is None:
        print(output, end='')
    else:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(output)
        if args.self_test:
            print('ED2_CUBIC_CAPACITY_SELFTEST_PASS affine_permutations=1680 subset_orbits=24')
        print(f'ED2_CUBIC_CAPACITY_PASS cases={len(report["cases"])} out={args.out}')


if __name__ == '__main__':
    main()
