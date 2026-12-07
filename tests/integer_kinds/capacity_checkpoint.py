#!/usr/bin/env python3
"""Production V3 roundtrips and independent corruption rejection; Python 3.6."""
import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import struct
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from native_checkpoint import checkpoint_layout, checkpoint_payload
from checkpoint_roundtrip import unpack_records, pack_records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[2] / 'source')
    p.add_argument('--fc', default='gfortran')
    p.add_argument('--flags', default='-O0 -g -fcheck=all -ftrapv')
    p.add_argument('--out', required=True, type=Path)
    args = p.parse_args()
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=True)
    source = args.source.resolve()
    exe = root / 'checkpoint'
    command = shlex.split(args.fc) + shlex.split(args.flags) + ['-o', str(exe),
        str(source / 'ed2_kinds.f90'), str(source / 'input_param.f90'),
        str(Path(__file__).with_name('capacity_checkpoint_driver.f90').resolve())]
    r = subprocess.run(command, cwd=str(root), stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, universal_newlines=True)
    (root / 'build.log').write_text(r.stdout)
    if r.returncode:
        raise AssertionError(r.stdout)
    cases = []
    def run(directory, action, dim, convention, env=None, diagnostic=None):
        e = os.environ.copy()
        e.pop('ED2_MEMORY_LIMIT_BYTES', None)
        e['ED2_CHECKPOINT_FORMAT'] = 'auto'
        e.update(env or {})
        r = subprocess.run([str(exe), action, str(dim), convention], cwd=str(directory), env=e,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        (directory / (action + '.log')).write_text(r.stdout)
        if diagnostic is None:
            if r.returncode or 'ED2_CAPACITY_CHECKPOINT_PASS' not in r.stdout:
                raise AssertionError(r.stdout)
        elif not r.returncode or diagnostic not in r.stdout:
            raise AssertionError('Expected rejection: ' + diagnostic + '\n' + r.stdout)
        cases.append(dict(case=directory.name, action=action, expected_rejection=diagnostic))
    snapshots = {}
    for convention in ('colex-v1', 'lex-v1'):
        for dim, mode in ((2, 'v3'), (65536, 'auto'), (65537, 'auto'), (131075, 'auto')):
            d = root / '{}-{}-{}'.format(convention, dim, mode)
            d.mkdir(exist_ok=True)
            run(d, 'write', dim, convention, {'ED2_CHECKPOINT_FORMAT': mode})
            data = (d / 'wf1.bin').read_bytes()
            layout = checkpoint_layout(data, dim)
            expected = 'basis-v3' if mode == 'v3' or dim > 65536 else 'basis-v2'
            if layout['format'] != expected:
                raise AssertionError('Incorrect automatic checkpoint format')
            payload = checkpoint_payload(data, dim)
            oracle = b''.join(struct.pack('=dd', (i % 257) / 256.0, -((i % 131) / 128.0))
                              for i in range(1, dim + 1))
            if payload != oracle:
                raise AssertionError('Independent coefficient oracle mismatch')
            records = unpack_records(data)
            if expected == 'basis-v3' and max(map(len, records)) > 16 + 16 * 65536:
                raise AssertionError('Chunk exceeds bounded record size')
            if checkpoint_payload(pack_records(records, 'q'), dim) != oracle:
                raise AssertionError('Eight-byte native record markers failed')
            run(d, 'read', dim, convention)
            snapshots[convention, dim] = (d, records)
    origin, original = snapshots['colex-v1', 65537]
    mutations = []
    def add(name, index, replacement, diagnostic):
        rec = list(original)
        rec[index] = replacement
        mutations.append((name, rec, diagnostic))
    add('zero-chunk', 5, struct.pack('=i', 0), 'Invalid wavefunction chunk size')
    add('oversized-chunk', 5, struct.pack('=i', 65537), 'Invalid wavefunction chunk size')
    add('wrong-version', 0, original[0][:-4] + struct.pack('=i', 4), 'tag and record version disagree')
    add('reordered-basis', 6, struct.pack('=q', 2) + original[6][8:], 'chunk order does not match')
    add('changed-rank', 6, original[6][:16] + struct.pack('=q', 42) + original[6][24:],
        'representative coordinates do not match')
    pos = 16 + 8 * 65536
    add('nonfinite-norm', 6, original[6][:pos] + struct.pack('=d', float('nan')) + original[6][pos + 8:],
        'normalization is nonfinite')
    add('wrong-vector-order', 8, struct.pack('=q', 2) + original[8][8:], 'chunk order does not match')
    add('truncated-vector', 9, original[9][:-1], 'Cannot read a complete wavefunction coefficient chunk')
    add('nonfinite-vector', 8, original[8][:16] + struct.pack('=d', float('inf')) + original[8][24:],
        'nonfinite coefficient')
    add('wrong-end-marker', 10, b'BAD'.ljust(32), 'Invalid wavefunction completion marker')
    for index in range(len(original)):
        add('record-surplus-{}'.format(index), index, original[index] + b'x',
            'unexpected trailing bytes in checkpoint record')
    mutations.append(('missing-end-marker', original[:-1], 'Missing wavefunction completion marker'))
    mutations.append(('extra-record', original + [b'x'], 'unexpected trailing records'))
    for name, records, diagnostic in mutations:
        d = root / name
        d.mkdir(exist_ok=True)
        for f in origin.glob('*.dat'):
            shutil.copy2(str(f), str(d / f.name))
        (d / 'wf1.bin').write_bytes(pack_records(records))
        run(d, 'read', 65537, 'colex-v1', diagnostic=diagnostic)
    d = root / 'budget-refusal'
    d.mkdir(exist_ok=True)
    run(d, 'read', 65537, 'colex-v1', {'ED2_MEMORY_LIMIT_BYTES': '1000000'},
        diagnostic='exceeds ED2_MEMORY_LIMIT_BYTES')
    report = dict(status='PASS', executions=len(cases), cases=cases,
                  largest_fixture_dimension=131075, maximum_v3_representative_buffer_bytes=1048576,
                  scope='Native bounded-record IO fixtures; not physical giant-dimension ED')
    (root / 'audit.json').write_text(json.dumps(report, indent=2) + '\n')
    print('ED2_CAPACITY_CHECKPOINT_PASS executions={}'.format(len(cases)))


if __name__ == '__main__':
    main()
