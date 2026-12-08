#!/usr/bin/env python3
"""Qualify live lex-table accounting through setup, caches, solvers and I/O.

Python 3.6+, Linux/POSIX native driver. Each phase uses a small real certified
symmetry table, accepts its exact modeled peak, and rejects both one byte
below that peak and a limit that would fit if the lex table were omitted.
"""
from __future__ import print_function
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[1] / 'source')
    parser.add_argument('--fc', default='gfortran')
    parser.add_argument('--flags', default='-O0 -g -fopenmp -fcheck=all -ftrapv')
    parser.add_argument('--libs', default='-llapack -lblas')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    source, root = args.source.resolve(), args.out.resolve()
    build = root / 'build'
    build.mkdir(parents=True, exist_ok=True)
    executable = build / 'lex_resource_memory'
    modules = ['ed2_kinds', 'blas_lapack_interfaces', 'input_param', 'lex_symmetry',
               'state_lists', 'ham2vec', 'lanczos']
    files = [source / (name + '.f90') for name in modules]
    driver = Path(__file__).with_name('lex_resource_memory_driver.f90').resolve()
    command = (shlex.split(args.fc) + shlex.split(args.flags) + ['-o', str(executable)] +
               [str(path) for path in files] + [str(driver)] + shlex.split(args.libs))
    result = subprocess.run(command, cwd=str(build), stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, universal_newlines=True)
    (build / 'build.log').write_text(result.stdout, encoding='utf-8')
    if result.returncode:
        raise RuntimeError(result.stdout)
    env = {key: value for key, value in os.environ.items() if not key.startswith('ED2_')}
    env.update(ED2_REPRESENTATIVE='lex', ED2_BASIS_BUILD='two_pass',
               ED2_CSR_COMPLEX_CACHE='0', ED2_CSR_DIRECT_BUILD='0', ED2_CACHE_OCCUPATIONS='0',
               ED2_CHECKPOINT_FORMAT='v3', OMP_NUM_THREADS='1', OMP_THREAD_LIMIT='1',
               OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    cases = []

    def run(name, mode, boundary='', stdin='', additions=None, diagnostic=None, files=None):
        work = root / name
        work.mkdir(exist_ok=True)
        for filename, text in (files or {}).items():
            (work / filename).write_text(text, encoding='utf-8')
        child_env = dict(env)
        if additions:
            child_env.update(additions)
        result = subprocess.run([str(executable), mode, boundary], cwd=str(work),
            env=child_env, input=stdin, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            universal_newlines=True, timeout=60)
        (work / 'stdout.log').write_text(result.stdout, encoding='utf-8')
        record = dict(case=name, mode=mode, boundary=boundary, returncode=result.returncode)
        if diagnostic:
            if not result.returncode or diagnostic not in result.stdout:
                raise AssertionError(name + ': missing expected rejection\n' + result.stdout)
            record['expected_rejection'] = diagnostic
        elif result.returncode or 'LEX_RESOURCE_' + mode.upper() + '_PASS' not in result.stdout:
            raise AssertionError(name + ': native verification failed\n' + result.stdout)
        for key in ('TABLE', 'BASE', 'REQUIRED', 'LIMIT'):
            match = re.search(r'^LEX_RESOURCE_' + key + r'_BYTES (\d+)$', result.stdout, re.MULTILINE)
            if match:
                record[key.lower() + '_bytes'] = int(match.group(1))
        record['status'] = 'PASS'
        cases.append(record)
        return record, result.stdout

    run('reset-and-reinitialize', 'reset')
    lanczos = '&input_lancz maxitr=4,minitr=1,itrint=1,lnc_ene_conv=1d-12 /\n'
    for mode in ('cache', 'solver', 'checkpoint', 'restart'):
        exact, _ = run(mode + '-exact', mode, 'exact', lanczos if mode == 'solver' else '')
        for boundary in ('below', 'omit-lex'):
            failed, _ = run(mode + '-' + boundary, mode, boundary,
                lanczos if mode == 'solver' else '', diagnostic='exceeds ED2_MEMORY_LIMIT_BYTES')
            if failed['required_bytes'] != exact['required_bytes']:
                raise AssertionError('Nondeterministic resource model for ' + mode)
            expected = exact['required_bytes'] - (1 if boundary == 'below' else exact['table_bytes'])
            if failed['limit_bytes'] != expected:
                raise AssertionError('Wrong resource boundary for ' + mode)
        if exact['limit_bytes'] != exact['required_bytes']:
            raise AssertionError('Exact modeled peak not tested for ' + mode)

    # 16 phase + 28 one-body + 80 two-body + 24 spin/capacity +
    # 72 generator + 12 correlation bytes on the supported LP64 compilers.
    input_deck = ('&input_parameters NOS=2,NODmax=1,NODmin=0,NO_one=1,NO_two=1,'
        "ALG=1,cal_cf=1,cal_lm=0,NO_two_cf=1,FILE_xyz_dm_gamma='bonds.dat',"
        "FILE_hvec='field.dat',FILE_spin='spin.dat',FILE_NODmax='caps.dat',"
        "FILE_two_cf='pairs.dat' /\n")
    input_files = {'bonds.dat': '1 2 1 1 1 0 0 0 0 0 0\n',
                   'field.dat': '1 0 0 1\n', 'spin.dat': '0.5\n0.5\n',
                   'caps.dat': '1\n1\n', 'pairs.dat': '1 2\n'}
    run('input-exact', 'input', stdin=input_deck, additions={'ED2_MEMORY_LIMIT_BYTES': '232'},
        files=input_files)
    _, output = run('input-below', 'input', stdin=input_deck,
        additions={'ED2_MEMORY_LIMIT_BYTES': '231'}, files=input_files,
        diagnostic='Input arrays including symmetry phases: modeled array payload')
    if '### Allocation arrays.' in output:
        raise AssertionError('Input exact-boundary rejection occurred after allocation')

    deck = ('&input_parameters NOS=1,NODmax=0,NODmin=0,NO_one=0,NO_two=0,'
            'ALG=1,cal_cf=0,cal_lm=0,{} /\n')
    for name, parameters, diagnostic in (
            ('phase-budget', 'L1=2147483647', 'Input arrays including symmetry phases: modeled array payload'),
            ('phase-entry-overflow', 'L1=2147483647,L2=2147483647,L3=2147483647',
             'Input phase table entries: 64-bit offset multiplication overflow'),
            ('phase-byte-overflow', 'L1=2147483647,L2=2147483647',
             'Input phase table payload: 64-bit offset multiplication overflow'),
            ('correlation-budget', 'L1=1,cal_cf=1,NO_two_cf=100000',
             'Input arrays including symmetry phases: modeled array payload')):
        _, output = run(name, 'input', stdin=deck.format(parameters),
                        additions={'ED2_MEMORY_LIMIT_BYTES': '1000'}, diagnostic=diagnostic)
        if '### Allocation arrays.' in output:
            raise AssertionError(name + ': rejection occurred after input allocation')

    report = dict(status='PASS', executions=len(cases), cases=cases,
        compile_command=command,
        source_sha256={path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in files + [driver]},
        scope='Small actual certified lex tables; process-wide modeled payload guards, not an RSS or large-model performance test.')
    (root / 'audit.json').write_text(json.dumps(report, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    print('ED2_LEX_RESOURCE_MEMORY_PASS executions={}'.format(len(cases)), flush=True)


if __name__ == '__main__':
    main()
