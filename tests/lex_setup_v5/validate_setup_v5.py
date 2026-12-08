#!/usr/bin/env python3
"""Exact v4/v5 lex setup comparison, with an independent full-word oracle.

Only Python 3.6+ and GNU Fortran/OpenMP are required.  The imported v4 oracle
enumerates complete input words; it does not use native probe hashes, Schreier
generators or point-stabilizer construction.
"""
from __future__ import print_function
import argparse
import importlib.util
import json
from pathlib import Path
import random
import re
import shutil
import subprocess
import time


def load_oracle(directory):
    spec = importlib.util.spec_from_file_location('lex_v4_oracle', str(directory / 'validate_v4.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def embed(permutation, sites, n):
    result = list(range(n + 1))
    for i, site in enumerate(sites, 1):
        result[site] = sites[permutation[i] - 1]
    return tuple(result)


def extra_cases(o):
    cases = []
    for n, k in [(7, 3), (11, 1), (11, 5), (11, 10)]:
        cases.append(o.fixture('extra_cycle{}_k{}'.format(n, k), [1] * n, 0, 3,
                               [o.cycle(n)], [n], [k]))
    cases.append(o.fixture('extra_nonminimal_cycle_period', [2] * 5, 0, 3,
                           [o.cycle(5)], [15], [6]))
    cases.append(o.fixture('extra_duplicate_inverse_words', [1] * 7, 0, 3,
                           [o.cycle(7), o.cycle(7, list(range(7, 0, -1)))],
                           [7, 14], [3, 8]))
    cases.append(o.fixture('extra_identity_1001_words', [0, 1, 2, 0, 1], 0, 3,
                           [tuple(range(6))] * 3, [7, 11, 13], [0, 0, 0]))
    for sign in [False, True]:
        gs = [o.cycle(5, list(range(1, k + 1))) for k in range(2, 6)]
        phases = [1, 0, 2, 0] if sign else [0] * 4
        cases.append(o.fixture('extra_S5' + ('_sign' if sign else ''), [2] * 5,
                               0, 4, gs, [2, 3, 4, 5], phases))
    # Faithful S5 action on five interior sites, with fixed zero-capacity sites.
    # This stresses probe collisions and reconstruction in many point orbits.
    # The active indices are far from both ends of a long permutation.
    for sites, label in [([17, 18, 19, 20, 21], 'interior'),
                         ([2, 19, 37, 51, 63], 'scattered')]:
        n = 64
        gs = [embed(o.cycle(5, list(range(1, k + 1))), sites, n) for k in range(2, 6)]
        caps = [0] * n
        for s in sites:
            caps[s - 1] = 2
        cases.append(o.fixture('extra_S5_fixed_tail_' + label, caps, 0, 3,
                               gs, [2, 3, 4, 5], [1, 0, 2, 0]))
    # Every one of the 120 permutations fixes all eight production probes.
    # Hashing these probes must therefore put all permutations in one bucket;
    # only an exact full equality check can distinguish them.  Both characters
    # test that phases are compared only after genuine permutation equality.
    n = 64
    sites = [17, 18, 20, 21, 22]
    gs = [embed(o.cycle(5, list(range(1, k + 1))), sites, n) for k in range(2, 6)]
    caps = [0] * n
    for s in sites:
        caps[s - 1] = 2
    for phases, label in [([0, 0, 0, 0], 'trivial'), ([1, 0, 2, 0], 'sign')]:
        cases.append(o.fixture('extra_S5_probe_blind_' + label, caps, 0, 3,
                               gs, [2, 3, 4, 5], phases))
    # Nonabelian diagonal action on two unequal-spin point orbits.
    n = 7
    gs = []
    for perm in [o.cycle(3, [1, 2]), o.cycle(3)]:
        a = list(range(n + 1))
        for offset in [0, 3]:
            for s in range(1, 4):
                a[s + offset] = perm[s] + offset
        gs.append(tuple(a))
    cases.append(o.fixture('extra_diagonal_S3_mixed_orbits', [1, 1, 1, 2, 2, 2, 0],
                           0, 4, gs, [2, 3], [1, 0]))
    # C5 x S3 on a Cartesian product: a transitive nonabelian action with a
    # complex fifth-root character. Coordinates are test input construction only.
    n = 15
    gs = []
    for k in range(3):
        p = [0]
        for s in range(n):
            a, b = s // 3, s % 3
            if k == 0:
                a = (a + 1) % 5
            elif k == 1:
                b = 1 - b if b < 2 else b
            else:
                b = (b + 1) % 3
            p.append(1 + 3 * a + b)
        gs.append(tuple(p))
    for k in [1, 4]:
        cases.append(o.fixture('extra_C5xS3_k{}'.format(k), [1] * n, 0, 2,
                               gs, [5, 2, 3], [k, 1, 0]))
    rng = random.Random(618052)
    # Relabel all new actions: a valid speedup must survive site-number changes.
    for c in list(cases):
        n = len(c['caps'])
        labels = list(range(1, n + 1))
        rng.shuffle(labels)
        labels = [0] + labels
        caps = [0] * n
        for s in range(1, n + 1):
            caps[labels[s] - 1] = c['caps'][s - 1]
        cases.append(o.fixture(c['name'] + '_relabelled', caps, c['nmin'], c['nmax'],
                               [o.conjugate(g, labels) for g in c['generators']],
                               c['periods'], c['momenta']))
    return cases


def invalid_cases(o):
    return [
        ('identity_phase', o.fixture('bad', [1] * 4, 0, 2,
          [tuple(range(5))], [2], [1]), {}),
        ('nonminimal_period_phase', o.fixture('bad', [1] * 4, 0, 2,
          [o.cycle(4)], [8], [1]), {}),
        ('inverse_character_conflict', o.fixture('bad', [1] * 5, 0, 2,
          [o.cycle(5), o.cycle(5, [5, 4, 3, 2, 1])], [5, 5], [1, 1]), {}),
        ('S5_nonabelian_character', o.fixture('bad', [1] * 5, 0, 2,
          [o.cycle(5, list(range(1, k + 1))) for k in range(2, 6)],
          [2, 3, 4, 5], [0, 1, 0, 0]), {}),
        ('S4_incomplete_factors', o.fixture('bad', [1] * 4, 0, 2,
          [o.cycle(4, pair) for pair in [[1, 2], [2, 3], [3, 4]]], [2, 2, 2]), {}),
        ('negative_capacity', o.fixture('bad', [-1, 1, 1, 1], 0, 2), {}),
        ('negative_period', o.fixture('bad', [1] * 4, 0, 2,
          [o.cycle(4)], [-4]), {}),
        ('negative_stabilizer_budget', o.fixture('bad', [1] * 4, 0, 2,
          [o.cycle(4)], [4]), {'max_stabilizer': -1}),
        ('overflow_stabilizer_budget', o.fixture('bad', [1] * 4, 0, 2,
          [o.cycle(4)], [4]), {'max_stabilizer': 2147483647}),
        ('zero_table_budget', o.fixture('bad', [1] * 4, 0, 2,
          [o.cycle(4)], [4]), {'max_table_bytes': 0}),
    ]


def probe_collision_coverage(o, cases):
    records = []
    for c in cases:
        if c['name'] not in ['extra_S5_probe_blind_trivial', 'extra_S5_probe_blind_sign']:
            continue
        oracle = o.WordOracle(c)
        n = len(c['caps'])
        count = min(8, n)
        probes = [1 + i * (n - 1) // max(1, count - 1) for i in range(count)]
        signatures = {tuple(p[s] for s in probes) for p, q in oracle.group}
        o.require(oracle.order == 120 and len(signatures) == 1,
                  'Adversarial probe-collision fixture stopped covering full collisions')
        records.append(dict(case=c['name'], probes=probes, distinct_permutations=oracle.order,
                            distinct_probe_signatures=len(signatures), status='PASS'))
    return records


def checked_team(o, stdout, expected, prefix):
    match = re.search(r'^' + re.escape(prefix) + r'(\d+)\s*$', stdout.decode(), re.M)
    o.require(match is not None and int(match.group(1)) == expected,
              'Requested thread test did not use the expected actual team of {}'.format(expected))
    return int(match.group(1))


def check_sequence(o, exe, cases, out):
    records = []
    selections = [cases[0], cases[-3], cases[-1], cases[2], cases[-5], cases[-8]]
    bad = invalid_cases(o)
    for k, c in enumerate(selections):
        records.append((True, c, {}))
        records.append((False, bad[k][1], bad[k][2]))
        records.append((True, c, {}))
    text = str(len(records)) + '\n'
    states_by_record = []
    for valid, c, limits in records:
        states = o.bounded_states(c)[:24] if valid else []
        states_by_record.append(states)
        packet = o.group_input(c, states, limits=limits).splitlines()
        header = packet[0].split()
        header[3] = '1' if valid else '0'
        text += ' '.join(header) + '\n' + '\n'.join(packet[1:]) + '\n'
    result = o.run(exe, text, out, threads=4, limit=2)
    o.require(result.returncode == 0 and b'SEQUENCE_COMPLETE' in result.stdout,
              'Cross-case preparation sequence failed: ' + str(out))
    checked = 0
    for i, ((valid, c, limits), states) in enumerate(zip(records, states_by_record), 1):
        if not valid:
            continue
        oracle = o.WordOracle(c)
        lines = (out / ('case_{}.dat'.format(i))).read_text().splitlines()
        o.require(len(lines) == len(states), 'Cross-case sequence query coverage')
        for line, state in zip(lines, states):
            parts = line.split()
            ro = float(parts[0])
            ell = tuple(map(int, parts[1:7]))
            image = tuple(map(int, parts[7:]))
            expected = oracle.inspect(state)
            o.require(image == expected['best'] and ro == expected['ro'],
                      'Cross-case recovery canonical/weight mismatch')
            oracle.check_ell(state, image, ell)
            checked += 1
    return dict(preparations=len(records), valid=sum(v for v, c, l in records),
                rejected=sum(not v for v, c, l in records), checked_queries=checked,
                status='PASS')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--v4-source', '--baseline-source', dest='v4_source', type=Path, required=True)
    ap.add_argument('--v5-source', '--source', dest='v5_source', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--fc', default='gfortran')
    ap.add_argument('--oracle-dir', type=Path)
    ap.add_argument('--only', default='')
    args = ap.parse_args()
    here = Path(__file__).resolve().parent
    oracle_dir = (args.oracle_dir or here.parent / 'lex_basis').resolve()
    o = load_oracle(oracle_dir)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    start = time.time()
    source_files = ['input_param.f90', 'lex_symmetry.f90', 'state_lists.f90', 'ham2vec.f90']
    sources, binaries = {}, {}
    for version, path in [('v4', args.v4_source), ('v5', args.v5_source)]:
        snapshot = out / ('source_' + version)
        snapshot.mkdir(exist_ok=True)
        version_files = (['ed2_kinds.f90'] if (path / 'ed2_kinds.f90').exists() else []) + source_files
        for name in version_files:
            shutil.copy2(str(path.resolve() / name), str(snapshot / name))
        sources[version] = {name: o.sha(snapshot / name) for name in version_files}
        binaries[version] = dict(
            group=o.compile_driver(snapshot, out / ('build_group_' + version), args.fc,
                                   oracle_dir / 'lex_driver.f90', True),
            basis=o.compile_driver(snapshot, out / ('build_basis_' + version), args.fc,
                                   oracle_dir / 'basis_driver.f90'))
    fixtures = o.cases() + extra_cases(o)
    fixtures = [c for c in fixtures if args.only in c['name']]
    (out / 'cases.json').write_text(json.dumps(fixtures, indent=2) + '\n')
    rows, failures, guards, sequence = [], [], [], []
    collisions = probe_collision_coverage(o, fixtures)
    for c in fixtures:
        try:
            states = o.bounded_states(c)
            oracle = o.WordOracle(c)
            has_basis = any(oracle.inspect(s)['ro'] > 0 for s in states)
            group_fingerprints, basis_fingerprints = [], []
            for version, threads, limit in [('v4', 1, 1), ('v5', 1, 1), ('v5', 4, 2)]:
                mode = '{}_t{}_limit{}'.format(version, threads, limit)
                path = out / 'group' / c['name'] / mode
                proc = o.run(binaries[version]['group'], o.group_input(c, states, repetitions=2),
                             path, threads=threads, limit=limit)
                o.require(proc.returncode == 0, 'Native group query failed: ' + str(path))
                info = o.check_group(path, c, states, oracle)
                info['actual_team'] = checked_team(o, proc.stdout, min(threads, limit), 'ACTUAL_TEAM=')
                group_fingerprints.append(info['data_sha256'])
                rows.append(dict(case=c['name'], kind='group', mode=mode, status='PASS', **info))
            o.require(len(set(group_fingerprints)) == 1,
                      'v4/v5 lex canonical/ell/weight data changed bit for bit')
            for version, threads in [('v4', 1), ('v5', 4)]:
                mode = '{}_t{}'.format(version, threads)
                path = out / 'basis' / c['name'] / mode
                proc = o.run(binaries[version]['basis'], o.basis_input(c), path, threads=threads,
                    extra={'ED2_REPRESENTATIVE': 'lex', 'ED2_BASIS_CHUNK': '17'})
                actual_team = checked_team(o, proc.stdout, threads, 'TEST_ACTUAL_TEAM=')
                if not has_basis:
                    o.require(proc.returncode != 0, 'Empty basis accepted: ' + str(path))
                    basis_fingerprints.append(None)
                    rows.append(dict(case=c['name'], kind='basis', mode=mode, status='PASS_EMPTY',
                                     raw_states=len(states), actual_team=actual_team, requested_chunk_limit=17))
                else:
                    o.require(proc.returncode == 0, 'Native basis failed: ' + str(path))
                    info = o.check_basis(path, c, states, oracle)
                    info['actual_team'] = actual_team
                    info['requested_chunk_limit'] = 17
                    basis_fingerprints.append(info['fingerprints'])
                    rows.append(dict(case=c['name'], kind='basis', mode=mode, status='PASS', **info))
            o.require(basis_fingerprints[0] == basis_fingerprints[1],
                      'v4/v5 lex basis/weight/representative data changed bit for bit')
            print('PASS', c['name'], len(states), 'raw states', flush=True)
        except Exception as exc:
            failures.append(dict(case=c['name'], error=str(exc)))
            print('FAIL', c['name'], str(exc), flush=True)
    if not args.only:
        for version in ['v4', 'v5']:
            try:
                old_guards = o.group_guards(binaries[version]['group'], out / 'guards' / version / 'existing')
                guards += [dict(version=version, **g) for g in old_guards]
                for name, c, limits in invalid_cases(o):
                    path = out / 'guards' / version / 'extra' / name
                    result = o.run(binaries[version]['group'], o.group_input(c, [], limits=limits), path)
                    o.require(result.returncode == 0 and b'REJECT ' in result.stdout,
                              'Expected setup rejection: ' + name)
                    guards.append(dict(version=version, case=name, status='PASS_REJECT',
                                       reason=result.stdout.decode().strip()))
                # The production parser names ED2_BASIS_CHUNK. An explicit
                # invalid-value test detects a misspelled or ignored option;
                # successful fixtures above request the positive limit 17.
                chunk_case = o.fixture('chunk_reader', [1] * 7, 2, 2, [o.cycle(7)], [7])
                result = o.run(binaries[version]['basis'], o.basis_input(chunk_case),
                    out / 'guards' / version / 'chunk_reader',
                    extra={'ED2_REPRESENTATIVE': 'lex', 'ED2_BASIS_CHUNK': '0'})
                o.require(result.returncode != 0 and
                          b'ED2_BASIS_CHUNK must be a positive integer' in result.stdout,
                          'Native chunk option was ignored or rejected for an unexpected reason')
                guards.append(dict(version=version, case='chunk_option_reader', status='PASS_REJECT',
                                   reason='ED2_BASIS_CHUNK must be a positive integer'))
                exe = o.compile_driver(out / ('source_' + version), out / ('build_sequence_' + version),
                                       args.fc, here / 'setup_sequence_driver.f90', True)
                sequence.append(dict(version=version,
                    **check_sequence(o, exe, extra_cases(o), out / 'sequence' / version)))
            except Exception as exc:
                failures.append(dict(case='guards_sequence_' + version, error=str(exc)))
    expected = len(fixtures) * 5
    if len(rows) != expected:
        failures.append(dict(case='coverage', error='Expected {}, found {}'.format(expected, len(rows))))
    audit = dict(schema='ed2_lex_setup_v5_differential_v1', status='PASS' if not failures else 'FAIL',
        fixtures=len(fixtures), expected_executions=expected, executions=len(rows),
        raw_state_contexts=sum(len(o.bounded_states(c)) for c in fixtures), rows=rows,
        guards=guards, sequence=sequence, probe_collisions=collisions, failures=failures,
        elapsed_seconds=time.time() - start,
        source_sha256=sources,
        harness_sha256={str(p.relative_to(here)): o.sha(p) for p in here.iterdir() if p.is_file()},
        oracle_sha256={p.name: o.sha(p) for p in oracle_dir.iterdir() if p.is_file()
                       and p.suffix in ['.py', '.f90']},
        compiler=subprocess.check_output(o.shlex.split(args.fc) + ['--version']).decode().splitlines()[0],
        flags=['-O2', '-fopenmp', '-fcheck=all', '-fbacktrace', '-finit-integer=-991'])
    (out / 'audit.json').write_text(json.dumps(audit, indent=2, sort_keys=True) + '\n')
    print(json.dumps({k: audit[k] for k in ['status', 'fixtures', 'expected_executions', 'executions',
        'raw_state_contexts', 'failures', 'elapsed_seconds']}, indent=2), flush=True)
    raise SystemExit(0 if not failures else 1)


if __name__ == '__main__':
    main()
