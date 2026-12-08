#!/usr/bin/env python3
"""Check raw int64 ranks against independent Python combinadic/Burnside oracles.

The normal gate uses tiny counting tables and selected ranks, including values
near INT64_MAX; it never allocates a raw Hilbert-space vector. --large adds a
cubic L=14, three-spin-flip, lex/full-Oh basis construction whose raw dimension
exceeds INT32_MAX. --large-length 16 also crosses that boundary in the retained
representative labels. Only the reduced basis is written. Python's standard library
is sufficient. GNU builds enable bounds checks and signed-overflow traps.
"""
import argparse
import hashlib
import importlib.util
from itertools import permutations, product
import json
import math
import os
from pathlib import Path
import random
import re
import shlex
import shutil
import struct
import subprocess
import time


INT32_MAX = (1 << 31) - 1
INT64_MAX = (1 << 63) - 1


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def combinadic_unrank(nsites, number, rank):
    """Unrank a fixed-population subset in colex order, with 1-based sites."""
    require(1 <= rank <= math.comb(nsites, number), 'Oracle rank outside its sector')
    rest = rank - 1
    upper = nsites
    state = [0] * number
    for k in range(number, 0, -1):
        low, high = k - 1, upper
        while high - low > 1:
            middle = (low + high) // 2
            if math.comb(middle, k) <= rest:
                low = middle
            else:
                high = middle
        state[k - 1] = low + 1
        rest -= math.comb(low, k)
        upper = low
    require(rest == 0, 'Oracle unranking left a remainder')
    return state


def combinadic_rank(state):
    return 1 + sum(math.comb(site - 1, k) for k, site in enumerate(state, 1))


def selected_ranks(dimension):
    # Deliberately unsorted and with repeated keys to exercise the rank sorter.
    selected = {1, dimension, max(1, dimension - 1), max(1, dimension // 2)}
    for boundary in [2, 1 << 31, 1 << 32, 1 << 53, 1 << 62]:
        selected.update(x for x in range(boundary - 2, boundary + 3) if 1 <= x <= dimension)
    if dimension <= 60:
        selected.update(range(1, dimension + 1))
    else:
        rng = random.Random(804213 + dimension)
        selected.update(rng.randrange(1, dimension + 1) for _ in range(24))
    selected = sorted(selected)
    rng = random.Random(230819)
    rng.shuffle(selected)
    selected += [1, dimension]
    return selected


def clean_env(threads=1, extra=None):
    env = {k: v for k, v in os.environ.items() if not k.startswith('ED2_')}
    env.update(OMP_NUM_THREADS=str(threads), OMP_THREAD_LIMIT=str(threads),
               OMP_DYNAMIC='FALSE', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    env.update(extra or {})
    return env


def run(exe, mode, text, path, threads=1, extra=None, timeout=120, reject=None):
    path.mkdir(parents=True, exist_ok=True)
    command = [str(exe), mode]
    env = clean_env(threads, extra)
    (path / 'input.txt').write_text(text)
    (path / 'command.json').write_text(json.dumps(dict(argv=command,
        environment={k: v for k, v in env.items() if k.startswith(('OMP_', 'ED2_', 'OPENBLAS_', 'MKL_'))}),
        indent=2, sort_keys=True) + '\n')
    start = time.monotonic()
    result = subprocess.run(command, input=text.encode(), cwd=str(path), env=env,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=timeout)
    elapsed = time.monotonic() - start
    (path / 'stdout.log').write_bytes(result.stdout)
    log = result.stdout.decode(errors='replace')
    record = dict(path=str(path), returncode=result.returncode, elapsed_seconds=elapsed)
    if reject is None:
        require(result.returncode == 0, 'Native run failed: ' + str(path / 'stdout.log'))
    else:
        require(result.returncode != 0, 'Expected a rejection: ' + str(path))
        require(reject in log, 'Missing intended guard {!r}: {}'.format(reject, path / 'stdout.log'))
        # A compiler trap alone is insufficient: the production guard must run.
        record['expected_diagnostic'] = reject
    return log, record


def values(log, label):
    return [list(map(int, line.split()[1:])) for line in log.splitlines() if line.startswith(label + ' ')]


def scalar(log, label):
    rows = values(log, label)
    require(len(rows) == 1 and len(rows[0]) == 1, 'Missing/duplicate native ' + label)
    return rows[0][0]


def check_ranks(exe, out, nsites, number):
    expected_count = math.comb(nsites, number)
    queries = selected_ranks(expected_count)
    missing = [0, expected_count + 1]
    missing += [x for x in range(1, min(expected_count, 100) + 1) if x not in queries][:3]
    text = '{} {} {} {}\n{}\n{}\n'.format(nsites, number, len(queries), len(missing),
        ' '.join(map(str, queries)), ' '.join(map(str, missing)))
    log, record = run(exe, 'ranks', text, out / 'rank_n{}_m{}'.format(nsites, number))
    require(scalar(log, 'RAW_COUNT') == expected_count, 'Raw dimension differs from math.comb')
    require(values(log, 'KIND_BITS') == [[64, 32, 32]], 'Unexpected raw/index/default integer widths')
    states = values(log, 'STATE')
    require(len(states) == len(queries), 'Wrong number of native rank queries')
    for query, row in zip(queries, states):
        rank, back, representative = row[:3]
        expected_state = combinadic_unrank(nsites, number, query)
        require(rank == back == representative == query, 'Rank/identity representative changed a raw label')
        require(row[3:] == expected_state, 'Native state differs from independent combinadic unranking')
        require(combinadic_rank(row[3:]) == query, 'Independent combinadic ranking differs')
    sorted_rows = values(log, 'SORT')
    require(len(sorted_rows) == len(queries), 'Wrong sorter output length')
    require([row[0] for row in sorted_rows] == list(range(1, len(queries) + 1)), 'Sort positions differ')
    sorted_keys = [row[1] for row in sorted_rows]
    require(sorted_keys == sorted(queries), 'int64 rank sort differs from Python')
    require(sorted(row[2] for row in sorted_rows) == list(range(1, len(queries) + 1)), 'Lost sort permutation')
    require(all(row[1] == queries[row[2] - 1] for row in sorted_rows), 'Rank/order association lost')
    found = values(log, 'FIND')
    require(len(found) == len(queries), 'Wrong lookup count')
    for query, (key, position) in zip(queries, found):
        require(key == query and 1 <= position <= len(queries), 'Existing raw rank not found')
        require(sorted_keys[position - 1] == query, 'Lookup returned a different raw rank')
    require(values(log, 'MISS') == [[key, -1] for key in missing], 'Absent raw rank lookup did not return -1')
    record.update(nsites=nsites, number=number, raw_dimension=expected_count,
        rank_queries=len(queries), missing_queries=len(missing), max_tested_rank=max(queries),
        oracle='Python math.comb and independent fixed-population combinadic rank/unrank')
    return record


def window_state(nsites, cap, high, offset, rank):
    """Independent mixed-radix oracle for all states except one endpoint.

    The colex order of padded sorted occupations equals increasing
    mixed-radix integer order for a uniform local cap.
    """
    code = rank - offset
    occupied = []
    for site in range(1, nsites + 1):
        code, digit = divmod(code, cap + 1)
        occupied.extend([site] * digit)
    require(code == 0 and len(occupied) <= high, 'Oracle state outside window')
    return [0] * (high - len(occupied)) + occupied


def window_rank(state, cap, offset):
    return offset + sum((cap + 1) ** (site - 1) for site in state if site)


def swap_word(state, word):
    return sorted((2 if x == 1 else 1 if x == 2 else x) if word[0] else x
                  for x in ((4 if y == 3 else 3 if y == 4 else y) if word[1] else y
                            for y in state))


def check_window(exe, out, nsites, cap, low, high, convention=None):
    dimension = (cap + 1) ** nsites - 1
    require(dimension == INT64_MAX, 'Window must exactly reach INT64_MAX')
    require((low, high) in [(0, nsites * cap - 1), (1, nsites * cap)],
            'Window must exclude precisely one endpoint')
    offset = 1 if low == 0 else 0
    queries = selected_ranks(dimension)
    queries.extend(range(dimension - 64, dimension + 1))
    queries.extend(range(1, 33))
    missing = [0, -1, INT64_MAX - 65]
    missing = [x for x in missing if x not in queries]
    text = '{} {} {} {} {} {}\n{}\n{}\n'.format(nsites, low, high, cap,
        len(queries), len(missing), ' '.join(map(str, queries)), ' '.join(map(str, missing)))
    label = 'window_n{}_cap{}_{}_{}_{}'.format(nsites, cap, low, high, convention or 'identity')
    extra = None if convention is None else {
        'ED2_REPRESENTATIVE': convention, 'ED2_BASIS_KERNEL': 'ordered'}
    log, record = run(exe, 'window-ranks' if convention is None else 'window-symmetry',
        text, out / label, extra=extra)
    require(scalar(log, 'RAW_COUNT') == INT64_MAX, 'Exact int64 limit was not accepted')
    require(values(log, 'KIND_BITS') == [[64, 32, 32]], 'Unexpected integer widths')
    states = values(log, 'STATE')
    weights = values(log, 'WEIGHT_WORD')
    canonicals = values(log, 'CANONICAL')
    require(len(states) == len(queries), 'Missing endpoint states')
    if convention is not None:
        require(len(weights) == len(canonicals) == len(queries), 'Missing symmetry results')
        if convention == 'colex':
            require('ED2_BASIS_ORDER samples=256' in log, 'Near-limit ordered sampling was not exercised')
    words = list(product(range(2), repeat=2))
    for i, (query, row) in enumerate(zip(queries, states)):
        expected = window_state(nsites, cap, high, offset, query)
        require(row[:2] == [query, query] and row[3:] == expected,
                'Near-limit rank/unrank differs from mixed-radix oracle')
        require(window_rank(row[3:], cap, offset) == query, 'Independent window rank differs')
        images = [swap_word(expected, word) for word in words] if convention else [expected]
        canonical = min(images, key=(lambda x: x) if convention == 'lex' else (lambda x: x[::-1]))
        rep = window_rank(canonical, cap, offset)
        require(row[2] == rep, 'Wrong near-limit representative rank')
        if convention:
            key, weight, *ell = weights[i]
            require(key == query and canonicals[i] == canonical, 'Wrong canonical occupation')
            require(swap_word(expected, [x % 2 for x in ell[:2]]) == canonical,
                    'Transporter word does not reproduce the canonical state')
            expected_weight = 4 * images.count(expected) if expected == canonical else 0
            require(weight == expected_weight, 'Wrong trivial-character normalization')
    sorted_rows = values(log, 'SORT')
    require(len(sorted_rows) == len(queries), 'Wrong sorter length')
    require([r[0] for r in sorted_rows] == list(range(1, len(queries) + 1)), 'Wrong sorted positions')
    sorted_keys = [r[1] for r in sorted_rows]
    require(sorted_keys == sorted(queries), 'Endpoint keys not sorted correctly')
    require(sorted(r[2] for r in sorted_rows) == list(range(1, len(queries) + 1)), 'Lost sort permutation')
    require(all(r[1] == queries[r[2] - 1] for r in sorted_rows), 'Rank/order association lost')
    found = values(log, 'FIND')
    require(len(found) == len(queries), 'Missing findstate results')
    for query, (key, position) in zip(queries, found):
        require(key == query and 1 <= position <= len(queries) and sorted_keys[position - 1] == query,
                'Endpoint rank lookup failed')
    require(values(log, 'MISS') == [[key, -1] for key in missing], 'Absent key found')
    if convention is None:
        # Direct polynomial convolution, rather than ED2's sliding recurrence.
        # Check all entries used for rank/unrank, not just the final raw count.
        rows = values(log, 'TABLE')
        require(len(rows) == (nsites + 1) * (high + 1), 'Missing counting-table entries')
        seen = set()
        poly = [1] + [0] * high
        expected_tables = [poly]
        for _ in range(nsites):
            poly = [sum(poly[max(0, k - cap):k + 1]) for k in range(high + 1)]
            expected_tables.append(poly)
        width = high - low
        for site, k, exact, cumulative in rows:
            require(0 <= site <= nsites and 0 <= k <= high and (site, k) not in seen,
                    'Invalid or duplicate count-table coordinates')
            seen.add((site, k))
            row = expected_tables[site]
            require(exact == row[k] and cumulative == sum(row[max(0, k - width):k + 1]),
                    'Count-table mismatch at prefix={}, occupation={}'.format(site, k))
        record['count_table_entries'] = len(rows)
    record.update(nsites=nsites, cap=cap, low=low, high=high,
        raw_dimension=dimension, rank_queries=len(queries), max_tested_rank=max(queries),
        convention=convention or 'identity', oracle='Python mixed-radix, polynomial convolution, explicit swaps')
    return record


def fixed_affine(perm, signs, translation, length):
    """Count solutions x = R*x+t on (Z/length Z)^3 by signed axis cycles."""
    seen = [False] * 3
    result = 1
    for start in range(3):
        if seen[start]:
            continue
        axis, coefficient, offset = start, 1, 0
        while not seen[axis]:
            seen[axis] = True
            offset += coefficient * translation[axis]
            coefficient *= signs[axis]
            axis = perm[axis]
        if coefficient == 1:
            choices = length if offset % length == 0 else 0
        else:
            divisor = math.gcd(2, length)
            choices = divisor if offset % divisor == 0 else 0
        result *= choices
    return result


def cubic_three_subset_dimension(length):
    """Independent Burnside sum over all translations and 48 signed axis maps.

    A fixed three-subset consists of three fixed sites, a fixed site plus a
    two-cycle, or one three-cycle. Counts of cycles of length <=3 follow from
    fixed-point counts of g, g^2 and g^3. No ED2 generator/group code is reused.
    """
    invariant_sum = 0
    for perm in permutations(range(3)):
        perm2 = tuple(perm[perm[i]] for i in range(3))
        perm3 = tuple(perm[perm2[i]] for i in range(3))
        for signs in product([-1, 1], repeat=3):
            signs2 = tuple(signs[i] * signs[perm[i]] for i in range(3))
            signs3 = tuple(signs2[i] * signs[perm2[i]] for i in range(3))
            for translation in product(range(length), repeat=3):
                translation2 = tuple(translation[i] + signs[i] * translation[perm[i]] for i in range(3))
                translation3 = tuple(translation2[i] + signs2[i] * translation[perm2[i]] for i in range(3))
                fixed1 = fixed_affine(perm, signs, translation, length)
                fixed2 = fixed_affine(perm2, signs2, translation2, length)
                fixed3 = fixed_affine(perm3, signs3, translation3, length)
                require((fixed2 - fixed1) % 2 == 0 and (fixed3 - fixed1) % 3 == 0,
                        'Affine cycle fixed-point identity failed')
                cycles2, cycles3 = (fixed2 - fixed1) // 2, (fixed3 - fixed1) // 3
                invariant_sum += math.comb(fixed1, 3) + fixed1 * cycles2 + cycles3
    order = 48 * length ** 3
    require(invariant_sum % order == 0, 'Nonintegral Burnside dimension')
    return invariant_sum // order


def check_affine_fixed_point_oracle():
    # L=3 distinguishes positive/negative signed maps, unlike L=2. Check the
    # closed-form cycle solver against direct coordinates before using it at L=14/16.
    length = 3
    coordinates = list(product(range(length), repeat=3))
    checked = 0
    for perm in permutations(range(3)):
        for signs in product([-1, 1], repeat=3):
            for translation in coordinates:
                direct = sum(all((signs[i] * point[perm[i]] + translation[i] - point[i]) % length == 0
                    for i in range(3)) for point in coordinates)
                require(fixed_affine(perm, signs, translation, length) == direct,
                        'Affine fixed-point oracle differs from direct site enumeration')
                checked += 1
    return checked


def fixture_tools():
    path = Path(__file__).resolve().parents[1] / 'lex_basis' / 'validate_v4.py'
    spec = importlib.util.spec_from_file_location('integer_gate_lex_fixture', str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check_basis(exe, out, length, convention, engine, threads, large=False, timeout=120):
    fixtures = fixture_tools()
    generators, periods = fixtures.cubic(length)
    fixture = fixtures.fixture('cubic{}_three'.format(length), [1] * length ** 3, 3, 3,
        generators, periods)
    label = 'basis_l{}_{}_{}_t{}'.format(length, convention, engine, threads)
    path = out / label
    log, record = run(exe, 'basis', fixtures.basis_input(fixture), path, threads=threads,
        extra={'ED2_REPRESENTATIVE': convention, 'ED2_BASIS_ENGINE': engine}, timeout=timeout)
    raw_count = scalar(log, 'RAW_COUNT')
    count = scalar(log, 'BASIS_COUNT')
    require(raw_count == math.comb(length ** 3, 3), 'Cubic raw count differs from binomial oracle')
    require(scalar(log, 'ACTUAL_TEAM') == threads, 'Actual OpenMP team differs from requested team')
    rows = [(int(parts[0]), struct.unpack('>d', bytes.fromhex(parts[1]))[0])
        for parts in (line.split() for line in (path / 'basis.dat').read_text().splitlines())]
    ranks = [row[0] for row in rows]
    require(len(rows) == count and ranks == sorted(set(ranks)), 'Reduced rank list is not sorted/unique')
    require(all(1 <= rank <= raw_count and math.isfinite(weight) and weight > 0 for rank, weight in rows),
            'Invalid representative rank/normalization')
    require(scalar(log, 'MAX_RANK') == max(ranks), 'Native maximum rank differs from rank file')
    expected_dimension = cubic_three_subset_dimension(length)
    require(count == expected_dimension, 'Reduced dimension differs from independent affine Burnside sum')
    if not large:
        states = fixtures.bounded_states(fixture)
        oracle = fixtures.WordOracle(fixture)
        expected = [(i + 1, math.sqrt(oracle.inspect(state, convention)['ro']))
            for i, state in enumerate(states) if oracle.inspect(state, convention)['ro']]
        require(len(expected) == expected_dimension, 'Small exhaustive oracle disagrees with affine Burnside')
        require(ranks == [rank for rank, _ in expected], 'Small reduced basis differs from exhaustive word oracle')
        require(all(abs(a[1] - b[1]) <= 2e-12 * max(1, b[1]) for a, b in zip(rows, expected)),
                'Small basis normalization differs from exhaustive word oracle')
    record.update(length=length, raw_dimension=raw_count, reduced_dimension=count,
        expected_dimension=expected_dimension, max_representative_rank=max(ranks),
        basis_sha256=sha(path / 'basis.dat'), actual_threads=threads,
        representative=convention, engine=engine,
        dimension_oracle='Burnside: all translations and 48 signed axis permutations; fixed one/two/three cycles')
    if large:
        require(raw_count > INT32_MAX, 'Large smoke did not cross the int32 raw dimension boundary')
        if length == 16:
            require(max(ranks) > INT32_MAX, 'L=16 smoke did not cross the int32 retained rank boundary')
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[2] / 'source')
    parser.add_argument('--output', '--out', dest='output', type=Path, required=True)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    parser.add_argument('--compiler-family', choices=['auto', 'gnu', 'intel'], default='auto')
    parser.add_argument('--fcflags', default=None, help='Override validation flags (recorded in audit.json)')
    parser.add_argument('--large', action='store_true', help='Also construct the cubic L=14 lex/full-Oh basis')
    parser.add_argument('--large-length', type=int, choices=[14, 16], default=14,
        help='L=14 crosses int32 raw dimension; L=16 also crosses int32 retained labels')
    parser.add_argument('--threads', type=int, default=2, help='OpenMP team for reduced-basis probes')
    parser.add_argument('--large-timeout', type=int, default=900)
    args = parser.parse_args()
    require(args.threads >= 1, '--threads must be positive')
    source = args.source.resolve()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    report = dict(status='running', ranks=[], guards=[], bases=[], exact_limit_windows=[])
    start = time.monotonic()
    try:
        compiler = shlex.split(args.fc)
        version = subprocess.check_output(compiler + ['--version'], stderr=subprocess.STDOUT).decode(errors='replace')
        family = args.compiler_family
        if family == 'auto':
            family = 'intel' if re.search(r'\b(ifx|ifort)\b|Intel\(R\)', version, re.I) else 'gnu'
        flags = ['-O1', '-fopenmp', '-fcheck=all', '-fbacktrace', '-ftrapv'] if family == 'gnu' else [
            '-O1', '-qopenmp', '-check', 'all', '-traceback']
        if args.fcflags is not None:
            flags = shlex.split(args.fcflags)
        snap = out / 'source_snapshot'
        snap.mkdir(exist_ok=True)
        names = ['ed2_kinds.f90', 'input_param.f90', 'lex_symmetry.f90', 'state_lists.f90']
        for name in names:
            shutil.copy2(source / name, snap / name)
        shutil.copy2(Path(__file__).with_name('rank_driver.f90'), snap / 'rank_driver.f90')
        build = out / 'build'
        build.mkdir(exist_ok=True)
        exe = build / 'rank_driver'
        command = compiler + flags + [str(snap / name) for name in names + ['rank_driver.f90']] + ['-o', str(exe)]
        (build / 'command.json').write_text(json.dumps(command, indent=2) + '\n')
        result = subprocess.run(command, cwd=str(build), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        (build / 'compile.log').write_bytes(result.stdout)
        report.update(compiler=version.splitlines()[0], compiler_family=family, compile_command=command,
            source_sha256={p.name: sha(p) for p in snap.glob('*.f90')},
            signed_overflow_traps=family == 'gnu' and '-ftrapv' in flags)
        require(result.returncode == 0, 'Compilation failed: ' + str(build / 'compile.log'))
        report['affine_fixed_point_checks'] = check_affine_fixed_point_oracle()
        for nsites, number in [(8, 0), (8, 3), (512, 4), (4096, 3), (1000, 4), (67, 29), (66, 33), (887, 8), (16175, 5)]:
            report['ranks'].append(check_ranks(exe, out, nsites, number))
        for nsites, cap in [(63, 1), (21, 7)]:
            for low, high in [(0, nsites * cap - 1), (1, nsites * cap)]:
                for convention in [None, 'colex', 'lex']:
                    report['exact_limit_windows'].append(
                        check_window(exe, out, nsites, cap, low, high, convention))
        for value in [0, INT32_MAX]:
            log, record = run(exe, 'narrow', str(value) + '\n', out / 'narrow_ok_{}'.format(value))
            require(scalar(log, 'NARROW') == value, 'Valid checked narrowing changed its value')
            record['value'] = value
            report['guards'].append(record)
        # rank_driver initializes the input spin/capacity and six identity
        # maps, but no phase table. For NOS=8,NODmax=3 their 312 bytes
        # plus two live 320-byte counting tables require exactly 952 bytes.
        # This count-only probe does not allocate a reduced basis or solver.
        count_budget = 12 * 8 + 6 * 4 * (8 + 1) + 2 * 8 * (8 + 2) * (3 + 1)
        log, record = run(exe, 'count', '8 3\n', out / 'count_budget_exact',
            extra={'ED2_MEMORY_LIMIT_BYTES': str(count_budget)})
        require(scalar(log, 'RAW_COUNT') == 56, 'Exact counting budget changed the raw count')
        report['guards'].append(record)
        _, record = run(exe, 'count', '8 3\n', out / 'count_budget_one_byte_short',
            extra={'ED2_MEMORY_LIMIT_BYTES': str(count_budget - 1)},
            reject='Basis initial counting table allocation: modeled array payload')
        report['guards'].append(record)
        failures = [
            ('count_overflow_16176_5', 'count', '16176 5\n',
             'Basis counting table exceeds the int64 range', None),
            ('window_overflow_binary', 'window-count', '63 0 63 1\n',
             'Basis counting table exceeds the int64 range', None),
            ('window_overflow_octal', 'window-count', '21 0 147 7\n',
             'Basis counting table exceeds the int64 range', None),
            ('limit_identity_lex', 'window-basis', '63 1 63 1\n',
             'Reduced identity basis dimension', {'ED2_REPRESENTATIVE': 'lex'}),
            ('limit_two_swaps_stream', 'window-symmetry-basis', '63 1 63 1\n',
             'Too many basis chunks', {'ED2_REPRESENTATIVE': 'colex', 'ED2_BASIS_ENGINE': 'stream'}),
            ('limit_two_swaps_lex', 'window-symmetry-basis', '63 1 63 1\n',
             'Too many lex chunks', {'ED2_REPRESENTATIVE': 'lex'}),
            ('count_overflow_67_30', 'count', '67 30\n', 'Basis counting table exceeds the int64 range', None),
            ('count_overflow_68_34', 'count', '68 34\n', 'Basis counting table exceeds the int64 range', None),
            ('index_overflow', 'narrow', str(INT32_MAX + 1) + '\n', 'outside the nonnegative 32-bit index range', None),
            ('negative_index', 'narrow', '-1\n', 'outside the nonnegative 32-bit index range', None),
            ('legacy_representative_overflow', 'legacy-representative', '512 4 {}\n'.format(INT32_MAX + 1),
             'representative_SQ: use an int64 rank output', None),
            ('identity_reduced_overflow', 'identity-basis', '512 4\n', 'Reduced identity basis dimension',
             {'ED2_REPRESENTATIVE': 'lex'}),
        ]
        for name, mode, text, diagnostic, env in failures:
            _, record = run(exe, mode, text, out / name, extra=env, reject=diagnostic)
            report['guards'].append(record)
        for convention, engine in [('colex', 'legacy'), ('colex', 'stream'), ('lex', 'stream')]:
            report['bases'].append(check_basis(exe, out, 2, convention, engine, args.threads))
        if args.large:
            report['bases'].append(check_basis(exe, out, args.large_length, 'lex', 'stream', args.threads,
                large=True, timeout=args.large_timeout))
        report['status'] = 'passed'
        print('PASS: {} raw-rank fixtures, {} rank queries, {} guard cases, {} reduced-basis cases'.format(
            len(report['ranks']), sum(row['rank_queries'] for row in report['ranks']),
            len(report['guards']), len(report['bases'])))
        print('INT64_EXACT_LIMIT_PASS windows={} queries={} table_entries={} raw={}'.format(
            len(report['exact_limit_windows']), sum(r['rank_queries'] for r in report['exact_limit_windows']),
            sum(r.get('count_table_entries', 0) for r in report['exact_limit_windows']), INT64_MAX))
        if args.large:
            row = report['bases'][-1]
            print('Cubic L={}: raw={}, reduced={}, maxrank={}, SHA256={}'.format(row['length'],
                row['raw_dimension'], row['reduced_dimension'], row['max_representative_rank'], row['basis_sha256']))
    except Exception as error:
        report.update(status='failed', error=str(error))
        raise
    finally:
        report['elapsed_seconds'] = time.monotonic() - start
        (out / 'audit.json').write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
