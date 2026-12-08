#!/usr/bin/env python3
"""Qualify bounded-memory basis construction without giant allocations.

Both representative conventions use exhaustive, geometry-independent word and
occupation oracles already shipped with ED2.  The exact production lookup is
also exercised with a three-element array at logical indices INT32_MAX-2:MAX.
Python 3.6+ and GNU Fortran are sufficient; no NumPy or BLAS is required.
"""
from __future__ import print_function
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shlex
import subprocess
import time


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def require(test, message):
    if not test:
        raise AssertionError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def compile_driver(source, driver, build, fc, flags):
    build.mkdir(parents=True, exist_ok=True)
    exe = build / 'driver'
    command = shlex.split(fc) + shlex.split(flags) + ['-o', str(exe)]
    command += [str(source / f) for f in ['ed2_kinds.f90', 'input_param.f90',
                                        'lex_symmetry.f90', 'state_lists.f90']]
    command += [str(driver)]
    result = subprocess.run(command, cwd=str(build), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (build / 'build.log').write_bytes(result.stdout)
    (build / 'command.json').write_text(json.dumps(command, indent=2) + '\n', encoding='utf-8')
    require(result.returncode == 0, 'Compilation failed: ' + str(build / 'build.log'))
    return exe


def run(exe, text, out, extra=None, threads=1, limit=None, argv=None):
    out.mkdir(parents=True, exist_ok=True)
    env = {k: v for k, v in os.environ.items() if not k.startswith('ED2_')}
    env.update(OMP_NUM_THREADS=str(threads), OMP_THREAD_LIMIT=str(limit or threads), OMP_DYNAMIC='FALSE')
    env.update(extra or {})
    (out / 'input.txt').write_text(text, encoding='utf-8')
    (out / 'command.json').write_text(json.dumps(dict(argv=[str(exe)] + list(argv or []),
        environment={k: v for k, v in env.items() if k.startswith(('ED2_', 'OMP_'))}),
        indent=2, sort_keys=True) + '\n', encoding='utf-8')
    result = subprocess.run([str(exe)] + list(argv or []), input=text.encode('utf-8'),
                            cwd=str(out), env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=120)
    (out / 'stdout.log').write_bytes(result.stdout)
    return result


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=here.parent / 'source')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--baseline-source', type=Path)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    parser.add_argument('--flags', default='-O2 -fopenmp -fcheck=all -ftrapv -fbacktrace')
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    requested_source = args.source.resolve()
    source = out / 'source-snapshot'
    source.mkdir(parents=True, exist_ok=True)
    for filename in ['ed2_kinds.f90', 'input_param.f90', 'lex_symmetry.f90', 'state_lists.f90']:
        (source / filename).write_bytes((requested_source / filename).read_bytes())
    oracle = load('capacity_basis_oracle', here / 'lex_basis' / 'validate_v4.py')
    started = time.monotonic()
    exe = compile_driver(source, here / 'audit_basis_symmetry_driver.f90', out / 'build', args.fc, args.flags)
    boundary = compile_driver(source, here / 'capacity_basis_boundary_driver.f90', out / 'build_boundary',
                              args.fc, args.flags)
    baseline = None
    if args.baseline_source:
        baseline = compile_driver(args.baseline_source.resolve(), here / 'audit_basis_symmetry_driver.f90',
                                  out / 'build_baseline', args.fc, args.flags)
    result = run(boundary, '', out / 'boundary')
    require(result.returncode == 0 and b'CAPACITY_BASIS_BOUNDARY_PASS' in result.stdout,
            'Boundary production-kernel test failed')
    partitions = []
    for line in result.stdout.decode('utf-8').splitlines():
        if not line.startswith('PARTITION '):
            continue
        total, nparts, part, first, last = map(int, line.split()[1:])
        width, extra = divmod(total, nparts)
        expected_first = (part - 1) * width + min(part - 1, extra) + 1
        expected_last = expected_first - 1 + width + int(part <= extra)
        require((first, last) == (expected_first, expected_last), 'Native partition differs from Python bigint oracle')
        partitions.append([total, nparts, part, first, last])
    require(any(row[0] == (1 << 63) - 1 for row in partitions), 'INT64_MAX partition coverage absent')
    guards = []
    for mode, diagnostic in [('insertion_overflow', 'Binary-search insertion position'),
                             ('count_insertion_overflow', 'Count-search insertion position')]:
        result = run(boundary, '', out / mode, argv=[mode])
        require(result.returncode != 0 and diagnostic.encode() in result.stdout,
                'Missing explicit search range diagnostic: ' + mode)
        guards.append(mode)
    result = run(boundary, '', out / 'identity_above_int32',
                 extra={'ED2_REPRESENTATIVE': 'lex', 'ED2_BASIS_BUILD': 'two_pass'},
                 argv=['identity_above_int32'])
    require(result.returncode != 0 and b'Reduced identity basis dimension: 2147483648' in result.stdout,
            '2^31 identity dimension was not rejected before final allocation')
    guards.append('identity_above_int32')
    rows = []
    modes = [('retained_t1', 1, 1, {'ED2_BASIS_BUILD': 'retained'}, []),
             ('two_pass_t1', 1, 1, {'ED2_BASIS_BUILD': 'two_pass'}, []),
             ('two_pass_t4', 4, 4, {'ED2_BASIS_BUILD': 'two_pass'}, []),
             ('two_pass_limited_reinit', 4, 2, {'ED2_BASIS_BUILD': 'two_pass'}, ['--repeat-setup'])]
    for case in oracle.cases():
        states = oracle.bounded_states(case)
        word_oracle = oracle.WordOracle(case)
        text = oracle.basis_input(case)
        for convention in ['colex', 'lex']:
            exists = any(word_oracle.inspect(n, convention)['ro'] for n in states)
            reference = None
            choices = list(modes)
            if baseline:
                choices = [('frozen_baseline', 1, 1, {}, [])] + choices
            for mode, threads, limit, options, argv in choices:
                path = out / 'cases' / case['name'] / convention / mode
                options = dict(options, ED2_REPRESENTATIVE=convention)
                result = run(baseline if mode == 'frozen_baseline' else exe, text, path, options,
                             threads, limit, argv)
                if not exists:
                    require(result.returncode != 0 and
                            (b'empty' in result.stdout.lower() or b'nonempty' in result.stdout.lower()),
                            'Missing empty-sector rejection: ' + str(path))
                    rows.append(dict(case=case['name'], convention=convention, mode=mode, status='PASS_EMPTY'))
                    continue
                require(result.returncode == 0, 'Native basis failed: ' + str(path / 'stdout.log'))
                if options.get('ED2_BASIS_BUILD') == 'two_pass':
                    require(b'ED2_BASIS_BUILD two_pass' in result.stdout, 'Requested two_pass build was not selected')
                    marker = (b'ED2_LEX_BASIS_STRATEGY identity' if convention == 'lex' and word_oracle.order == 1
                              else b'ED2_BASIS_ENGINE mode=two_pass')
                    require(marker in result.stdout, 'Requested bounded-memory builder did not run')
                info = oracle.check_basis(path, case, states, word_oracle, convention)
                current = tuple((path / name).read_bytes() for name in ['basis.dat', 'raw.dat', 'representative.dat'])
                if reference is None:
                    reference = current
                require(current == reference, 'Bitwise basis/norm/representative change: ' + str(path))
                require('TEST_ACTUAL_TEAM={}\n'.format(limit).encode() in result.stdout,
                        'Unexpected actual team: ' + str(path))
                rows.append(dict(case=case['name'], convention=convention, mode=mode, status='PASS',
                                 basis_count=info['basis_dimension'], raw_states=len(states)))
        print('PASS', case['name'], len(states), 'raw states', flush=True)
    case = next(c for c in oracle.cases() if c['name'] == 'cycle8_k0')
    for name, options, diagnostic in [
            ('invalid_build', {'ED2_BASIS_BUILD': 'invalid'}, 'ED2_BASIS_BUILD must be'),
            ('memory_guard', {'ED2_BASIS_BUILD': 'two_pass', 'ED2_MEMORY_LIMIT_BYTES': '1'}, 'memory'),
            ('lex_memory_guard', {'ED2_BASIS_BUILD': 'two_pass', 'ED2_REPRESENTATIVE': 'lex',
                                  'ED2_MEMORY_LIMIT_BYTES': '1'}, 'memory'),
            ('lex_candidate_preallocation_guard', {'ED2_BASIS_BUILD': 'retained', 'ED2_REPRESENTATIVE': 'lex',
                                  'ED2_MEMORY_LIMIT_BYTES': '800000'}, 'Lex candidate table allocation')]:
        guard_case = case
        if name == 'lex_candidate_preallocation_guard':
            # Leave room for certified symmetry setup, then exercise the
            # separate DP-table guard. A one-byte cap now correctly fails
            # earlier while reserving the setup generator/input payload.
            guard_case = oracle.fixture('candidate_budget', [1]*8, 0, 4096, [oracle.cycle(8)], [8])
        result = run(exe, oracle.basis_input(guard_case), out / 'guards' / name, options)
        require(result.returncode != 0 and diagnostic.lower().encode() in result.stdout.lower(),
                'Missing expected guard: ' + name)
        guards.append(name)
    report = dict(schema='ed2_capacity_basis_v1', status='PASS', executions=len(rows),
                  partition_checks=len(partitions), logical_lookup_max=(1 << 31) - 1,
                  allocated_lookup_elements=3, guards=guards, rows=rows,
                  real_int32_dimension_allocation=False, elapsed_seconds=time.monotonic() - started,
                  flags=shlex.split(args.flags),
                  compiler=subprocess.check_output(shlex.split(args.fc) + ['--version']).decode().splitlines()[0],
                  source_sha256={f: sha(source / f) for f in ['ed2_kinds.f90', 'input_param.f90',
                                                            'lex_symmetry.f90', 'state_lists.f90']})
    (out / 'audit.json').write_text(json.dumps(report, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    print(json.dumps({k: report[k] for k in ['status', 'executions', 'partition_checks', 'guards',
                                           'elapsed_seconds']}, indent=2), flush=True)


if __name__ == '__main__':
    main()
