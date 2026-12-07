#!/usr/bin/env python3
"""Check cache limits and real H*x above int32 offsets without large allocations."""
import argparse
import json
import os
from pathlib import Path
import re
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

    def run(name, test, flags, succeeds, diagnostic, operands=()):
        work = root / name
        work.mkdir(exist_ok=True)
        result = subprocess.run([str(executable), test, *(str(value) for value in operands)],
                                cwd=work, text=True, capture_output=True,
                                env=dict(base_environment, **flags), timeout=30)
        log = result.stdout + result.stderr
        (work / 'stdout.log').write_text(log)
        if (result.returncode == 0) != succeeds or diagnostic not in log:
            raise AssertionError(f'{name}: unexpected status {result.returncode}\n{log}')
        row = dict(case=name, accepted=succeeds, diagnostic=diagnostic)
        rows.append(row)
        return log, row

    for test in ('mnte-overflow', 'one-body-width-overflow', 'two-body-width-overflow'):
        run(test, test, {}, False, 'Hamiltonian cache row width')
    run('padded-bytes-overflow', 'padded-bytes-overflow', {}, False, 'Hamiltonian cache payload bytes')
    run('maximum-width-budget', 'maximum-width-budget', {'ED2_MEMORY_LIMIT_BYTES': '1048576'},
        False, 'Padded cache construction peak')
    # Exercise the production extent calculation without allocating D+1
    # pointers: D=INT32_MAX is now supported and needs an int64 extent.
    for dimension in (1, (1 << 31) - 2, (1 << 31) - 1):
        log, row = run('rowptr-extent-{}'.format(dimension), 'rowptr-extent', {},
                       True, 'ED2_ROWPTR_EXTENT={}'.format(dimension + 1), (dimension,))
        row.update(reduced_dimension=dimension, rowptr_extent=dimension + 1,
                   allocated_records=0)
    # These invoke the real allocation paths with a small explicit budget.
    # Both must reject before allocating the 16 GiB row-pointer array.
    run('packed-rowptr-budget', 'packed-rowptr-budget',
        dict(packed, ED2_MEMORY_LIMIT_BYTES='1048576'), False, 'ED2_MEMORY_LIMIT_BYTES')
    run('direct-rowptr-budget', 'direct-rowptr-budget',
        dict(direct, ED2_MEMORY_LIMIT_BYTES='1048576'), False, 'ED2_MEMORY_LIMIT_BYTES')
    run('invalid-dimension', 'invalid-dimension', {}, False, 'positive reduced dimension')
    for name, flags in [('padded', {}), ('coefficient-bound', {'ED2_CACHE_COEFF_BOUND': '1'}),
                        ('packed', packed), ('released', released), ('direct', direct)]:
        run(name, 'valid', flags, True, 'ED2_CACHE_CAPACITY_PASS')

    maximum = (1 << 63) - 1
    # Python arbitrary-precision arithmetic is independent of the native
    # checked operations, including cases whose mathematical result is too big.
    operands_by_operation = {
        'offset-add': [
            (0, 0), (0, maximum), (maximum, 0), ((1 << 31) - 1, 1),
            ((1 << 32) - 1, 1), (maximum - 6, 6), (maximum - 20, 20),
            (maximum - 20, 21), (maximum, 1), (maximum, maximum),
            (-1, 0), (0, -1), (-1, maximum),
        ],
        'offset-product': [
            (0, maximum), (maximum, 0), (maximum, 1), (1, maximum),
            (1 << 31, 2), (1 << 31, (1 << 32) - 1),
            (maximum // 20, 20), (20, maximum // 20),
            (maximum // 20 + 1, 20), (20, maximum // 20 + 1),
            (3037000499, 3037000499), (3037000500, 3037000500),
            (-1, 0), (0, -1), (-1, -1),
        ],
    }
    for operation, operands_list in operands_by_operation.items():
        for number, (left, right) in enumerate(operands_list):
            expected = left + right if operation == 'offset-add' else left * right
            succeeds = min(left, right) >= 0 and expected <= maximum
            diagnostic = ('ED2_OFFSET_RESULT=' if succeeds else
                          'CSR offset addition test' if operation == 'offset-add' else
                          'CSR byte multiplication test')
            log, row = run(f'{operation}-{number:02}', operation, {}, succeeds,
                           diagnostic, (left, right))
            if succeeds:
                match = re.search(r'^ED2_OFFSET_RESULT=(\d+)$', log, re.MULTILINE)
                if match is None or int(match[1]) != expected:
                    raise AssertionError(f'{operation}: expected {expected}\n{log}')
            row.update(left=str(left), right=str(right), mathematical_result=str(expected))

    # Non-unit lower bounds exercise the production CSR loop, not just helper
    # arithmetic. Six physically allocated records suffice even when the
    # terminal pointer equals INT64_MAX. Empty rows must remain harmless.
    for first in (1, (1 << 31) - 2, (1 << 31) + 3, (1 << 32) + 3, maximum - 6):
        log, row = run(f'shifted-matvec-{first}', 'shifted-matvec', {}, True,
                       f'ED2_SHIFTED_CSR_PASS first={first}, terminal={first + 6}', (first,))
        row.update(first_offset=str(first), terminal_offset=str(first + 6), allocated_records=6)

    audit = dict(status='pass', executions=len(rows), results=rows, compile_command=command)
    (root / 'audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    print(f'ED2_CACHE_BOUNDS_PASS executions={len(rows)}')
    if temporary is not None:
        temporary.cleanup()


if __name__ == '__main__':
    main()
