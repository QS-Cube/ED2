#!/usr/bin/env python3
"""Reject overflowing cache dimensions before allocation; preserve H*x paths."""
import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[2] / 'source')
    parser.add_argument('--fc', default='gfortran')
    parser.add_argument('--flags', default='-O0 -g -fopenmp -fcheck=all -fbacktrace -ftrapv')
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    temporary = tempfile.TemporaryDirectory(prefix='ed2-cache-capacity-') if args.out is None else None
    root = Path(temporary.name) if temporary is not None else args.out.resolve()
    root.mkdir(parents=True, exist_ok=True)
    source = args.source.resolve()
    executable = root / 'cache_capacity'
    files = ['ed2_kinds.f90', 'input_param.f90', 'lex_symmetry.f90', 'state_lists.f90', 'ham2vec.f90']
    command = shlex.split(args.fc) + shlex.split(args.flags) + [
        str(source / file) for file in files] + [
        str(Path(__file__).with_name('cache_capacity_driver.f90').resolve()), '-o', str(executable)]
    result = subprocess.run(command, cwd=root, text=True, capture_output=True)
    (root / 'compile.log').write_text(result.stdout + result.stderr)
    if result.returncode:
        raise AssertionError(result.stdout + result.stderr)
    base_environment = {key: value for key, value in os.environ.items() if not key.startswith('ED2_')}
    base_environment.update(OMP_NUM_THREADS='2', OMP_DYNAMIC='FALSE')
    packed = {'ED2_CSR_COMPLEX_CACHE': '1'}
    released = dict(packed, ED2_CSR_RELEASE_PADDED_CACHE='1')
    direct = dict(released, ED2_CSR_DIRECT_BUILD='1')
    rows = []

    def run(name, test, flags, succeeds, diagnostic):
        work = root / name
        work.mkdir(exist_ok=True)
        result = subprocess.run([str(executable), test], cwd=work, text=True, capture_output=True,
                                env=dict(base_environment, **flags), timeout=30)
        log = result.stdout + result.stderr
        (work / 'stdout.log').write_text(log)
        if (result.returncode == 0) != succeeds or diagnostic not in log:
            raise AssertionError(f'{name}: unexpected status {result.returncode}\n{log}')
        rows.append(dict(case=name, accepted=succeeds, diagnostic=diagnostic))

    for test in ('mnte-overflow', 'one-body-width-overflow', 'two-body-width-overflow'):
        run(test, test, {}, False, 'Hamiltonian cache row width')
    run('packed-rowptr-overflow', 'packed-rowptr-overflow', packed, False, 'CSR row-pointer extent')
    run('direct-rowptr-overflow', 'direct-rowptr-overflow', direct, False, 'CSR row-pointer extent')
    run('invalid-dimension', 'invalid-dimension', {}, False, 'positive reduced dimension')
    for name, flags in [('padded', {}), ('coefficient-bound', {'ED2_CACHE_COEFF_BOUND': '1'}),
                        ('packed', packed), ('released', released), ('direct', direct)]:
        run(name, 'valid', flags, True, 'ED2_CACHE_CAPACITY_PASS')

    audit = dict(status='pass', executions=len(rows), results=rows, compile_command=command)
    (root / 'audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    print(f'ED2_CACHE_BOUNDS_PASS executions={len(rows)}')
    if temporary is not None:
        temporary.cleanup()


if __name__ == '__main__':
    main()
