#!/usr/bin/env python3
"""Generic lex resource controls: exact outputs, limits and opt-in behavior.

Python 3.6+, no NumPy or BLAS. The independent oracle enumerates original
ordered words and raw occupations; it does not share production pruning.
Large-limit tests use small groups and duplicate words, never giant arrays.
"""
from __future__ import print_function
import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import time


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def load(path):
    spec = importlib.util.spec_from_file_location('lex_limits_oracle', str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def compile_driver(source, driver, build, fc, flags, group=False):
    build.mkdir(parents=True, exist_ok=True)
    modules = ['lex_symmetry'] if group else ['ed2_kinds', 'input_param', 'lex_symmetry', 'state_lists']
    exe = build / 'driver'
    command = shlex.split(fc) + shlex.split(flags) + ['-o', str(exe)]
    command += [str(source / (name + '.f90')) for name in modules] + [str(driver)]
    result = subprocess.run(command, cwd=str(build), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (build / 'build.log').write_bytes(result.stdout)
    (build / 'command.json').write_text(json.dumps(command, indent=2) + '\n')
    require(result.returncode == 0, 'Compile failed: ' + str(build / 'build.log'))
    return exe


def main():
    here = Path(__file__).resolve().parent
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, default=here.parent / 'source')
    p.add_argument('--baseline-source', type=Path)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--fc', default='gfortran')
    p.add_argument('--flags', default='-O2 -fopenmp -fcheck=all -ftrapv -fbacktrace')
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    source = out / 'source_snapshot'
    source.mkdir(exist_ok=True)
    files = ['ed2_kinds.f90', 'input_param.f90', 'lex_symmetry.f90', 'state_lists.f90']
    for name in files:
        (source / name).write_bytes((args.source.resolve() / name).read_bytes())
    started = time.monotonic()
    o = load(here / 'lex_basis' / 'validate_v4.py')
    basis = compile_driver(source, here / 'audit_basis_symmetry_driver.f90', out / 'build_basis', args.fc, args.flags)
    group = compile_driver(source, here / 'lex_basis' / 'lex_driver.f90', out / 'build_group', args.fc, args.flags, True)
    baseline = None
    if args.baseline_source:
        baseline = compile_driver(args.baseline_source.resolve(), here / 'audit_basis_symmetry_driver.f90',
                                  out / 'build_baseline', args.fc, args.flags)
    rows = []

    def run(name, case, env=None, expected=None, executable=basis, direct_limits=None,
            threads=1, repeat=False):
        path = out / 'cases' / name
        options = {'ED2_REPRESENTATIVE': 'lex'}
        options.update(env or {})
        text = (o.group_input(case, [], limits=direct_limits) if executable == group else o.basis_input(case))
        result = o.run(executable, text, path, threads=threads, extra=options,
                       args=['--repeat-setup'] if repeat else None, timeout=120)
        stdout = result.stdout.decode('utf-8', errors='replace')
        if expected:
            require(expected in stdout, name + ': missing expected rejection ' + expected + '\n' + stdout)
            require((result.returncode == 0) == (executable == group), name + ': unexpected exit code')
            require('PREPARED ' not in stdout if executable == group else 'basis_count=' not in stdout,
                    name + ': rejected request appears accepted')
        else:
            require(result.returncode == 0 and 'REJECT ' not in stdout, name + ': ' + stdout)
        rows.append(dict(case=name, status='PASS_REJECT' if expected else 'PASS',
                         expected_rejection=expected, environment=options, threads=threads))
        return path, stdout

    defaults = {'ED2_LEX_MAX_WORDS': '200000', 'ED2_LEX_MAX_STABILIZER': '4096',
                'ED2_LEX_MAX_TABLE_BYTES': '268435456'}
    raised = {'ED2_LEX_MAX_WORDS': '2000000', 'ED2_LEX_MAX_STABILIZER': '8192',
              'ED2_LEX_MAX_TABLE_BYTES': '1073741824'}
    names = ['cycle8_k1', 'mixed_nontransitive_fixed', 'unequal_orbits', 'S4',
             'identity', 'colex_anchor_counterexample']
    selected = [c for c in o.cases() if c['name'] in names or c['name'] in [n + '_relabelled' for n in names]]
    require(len(selected) >= 10, 'Missing independent generic fixture coverage')
    for case in selected:
        states = o.bounded_states(case)
        oracle = o.WordOracle(case)
        for convention in ['colex', 'lex']:
            modes = [('default', {}, 1, False),
                     ('explicit_defaults', defaults, 1, False),
                     ('raised', raised, 1, False),
                     ('raised_two_pass', dict(raised, ED2_BASIS_BUILD='two_pass'), 4, True)]
            if convention == 'colex':
                modes.append(('irrelevant_bad_lex_controls', {key: 'invalid' for key in defaults}, 1, False))
            fingerprints = None
            if baseline:
                path, _ = run(case['name'] + '/' + convention + '/frozen_main', case,
                              {'ED2_REPRESENTATIVE': convention}, executable=baseline)
                fingerprints = o.check_basis(path, case, states, oracle, convention)['fingerprints']
            for name, settings, threads, repeat in modes:
                options = dict(settings, ED2_REPRESENTATIVE=convention)
                path, stdout = run(case['name'] + '/' + convention + '/' + name, case, options,
                                   threads=threads, repeat=repeat)
                info = o.check_basis(path, case, states, oracle, convention)
                if fingerprints is None:
                    fingerprints = info['fingerprints']
                require(info['fingerprints'] == fingerprints, 'Bitwise convention/limit regression: ' + str(path))
                if convention == 'lex':
                    for key, value in (defaults if not settings else settings).items():
                        if key.startswith('ED2_LEX_'):
                            require(key + ' ' + value + '\n' in stdout, 'Missing effective setting: ' + key)
                    resident = int(re.search(r'^ED2_LEX_TABLE_BYTES (\d+)$', stdout, re.M).group(1))
                    peak = int(re.search(r'^ED2_LEX_PEAK_TABLE_BYTES (\d+)$', stdout, re.M).group(1))
                    require(0 < resident <= peak, 'Invalid resident/peak table accounting')
        print('PASS exact controls', case['name'], flush=True)

    small = o.fixture('small', [1] * 4, 1, 1, [o.cycle(4)], [4])
    for key in defaults:
        invalid = ['', '0', '-1', '+1', '1e3', '1,2', '1 2', '9223372036854775808', '9' * 65]
        if key == 'ED2_LEX_MAX_WORDS':
            invalid += ['2147483647']
        if key == 'ED2_LEX_MAX_STABILIZER':
            invalid += ['1048577']
        for i, value in enumerate(invalid):
            run('parse/' + key + '/' + str(i), small, {key: value}, expected=key)
    run('parse/valid_upper_bounds', small,
        {'ED2_LEX_MAX_WORDS': '2147483646', 'ED2_LEX_MAX_STABILIZER': '1048576',
         'ED2_LEX_MAX_TABLE_BYTES': '9223372036854775807'})
    run('parse/trimmed_decimal', small, {'ED2_LEX_MAX_WORDS': ' 000200000 '})
    run('limits/table_too_small', small, {'ED2_LEX_MAX_TABLE_BYTES': '1'}, expected='memory cap reached')
    run('limits/words_too_small', small, {'ED2_LEX_MAX_WORDS': '3'}, expected='ordered word limit exceeded')
    run('limits/process_budget', small, {'ED2_MEMORY_LIMIT_BYTES': '1000'}, expected='memory cap reached')

    # More original words without more distinct group elements. This crosses
    # the old fixed word ceiling with negligible array payload, and checks
    # the exact normalization of nonminimal generator periods.
    many_words = o.fixture('many_words', [1], 1, 1, [(0, 1)], [200001])
    run('limits/old_word_boundary', many_words, expected='ordered word limit exceeded')
    path, _ = run('limits/raised_word_boundary', many_words, {'ED2_LEX_MAX_WORDS': '200001'})
    records = o.read_basis(path)
    # The original projector is the sum of W identical unit kets: its norm
    # is W (squared norm W**2), not sqrt(W).
    require(len(records) == 1 and records[0][0] == 1 and records[0][1] == 200001.0,
            'Duplicate-word normalization changed')

    s4 = next(c for c in o.cases() if c['name'] == 'S4')
    run('limits/stabilizer_too_small', s4, {'ED2_LEX_MAX_STABILIZER': '5'},
        expected='stabilizer')
    run('limits/stabilizer_exact', s4, {'ED2_LEX_MAX_STABILIZER': '6'})
    for limits in [{'max_words': 2147483647}, {'max_stabilizer': 1048577}, {'max_table_bytes': 0}]:
        run('direct/invalid_' + next(iter(limits)), small, executable=group,
            direct_limits=limits, expected='invalid lex group resource limit')
    run('direct/valid_word_endpoint', small, executable=group,
        direct_limits={'max_words': 2147483646, 'max_table_bytes': (1 << 63) - 1})
    # All point orbits keep full-site maps. An action with many fixed sites
    # must be rejected before building just its largest orbit and proceeding.
    disconnected = o.fixture('disconnected', [1] * 64, 1, 1, [o.cycle(64, [1, 2, 3])], [3])
    run('direct/disconnected_aggregate', disconnected, executable=group,
        direct_limits={'max_table_bytes': 20000}, expected='all-orbit transversal memory cap reached')

    report = dict(schema='ed2-lex-limits-v1', status='PASS', executions=len(rows),
                  fixtures=len(selected), rows=rows, seconds=time.monotonic() - started,
                  source_sha256={name: hashlib.sha256((source / name).read_bytes()).hexdigest() for name in files},
                  compiler=subprocess.check_output(shlex.split(args.fc) + ['--version']).decode().splitlines()[0],
                  flags=shlex.split(args.flags),
                  scope='Small generic oracle and resource-boundary tests; no large-node capacity claim')
    (out / 'audit.json').write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print('ED2_LEX_LIMITS_PASS executions={}'.format(len(rows)), flush=True)


if __name__ == '__main__':
    main()
