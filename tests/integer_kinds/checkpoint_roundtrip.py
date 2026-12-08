#!/usr/bin/env python3
"""Exercise V2 rank widths and backward-compatible native checkpoint reads.

The fixture retains only two coordinates; its largest rank is C(67,29).
No large basis is enumerated or allocated. Python constructs the V1 records
independently from the recorded V2 payload, including a rank that would match
only after an erroneous int64-to-int32 truncation.
"""
import argparse
import json
from pathlib import Path
import shlex
import shutil
import struct
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from native_checkpoint import checkpoint_layout, checkpoint_payload


def unpack_records(data):
    records, position = [], 0
    while position < len(data):
        size, = struct.unpack_from('=i', data, position)
        if size < 0:
            raise AssertionError('This tiny fixture must not have split records')
        start, end = position + 4, position + 4 + size
        if struct.unpack_from('=i', data, end)[0] != size:
            raise AssertionError('Record marker mismatch')
        records.append(data[start:end])
        position = end + 4
    return records


def pack_records(records, marker='i'):
    return b''.join(struct.pack('=' + marker, len(record)) + record +
                    struct.pack('=' + marker, len(record)) for record in records)


def v1_records(v2):
    records = list(v2)
    records[0] = b'ED2_WAVEFUNCTION_BASIS_V1'.ljust(32) + records[0][32:48] + struct.pack('=i', 1)
    ranks = struct.unpack('=2q', records[5][:16])
    records[5] = struct.pack('=2i', *ranks) + records[5][16:]
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[2] / 'source')
    parser.add_argument('--fc', default='gfortran')
    parser.add_argument('--flags', default='-O0 -g -fcheck=all -fbacktrace -ftrapv')
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    temporary = tempfile.TemporaryDirectory(prefix='ed2-integer-checkpoint-') if args.out is None else None
    root = Path(temporary.name) if temporary is not None else args.out.resolve()
    root.mkdir(parents=True, exist_ok=True)
    source = args.source.resolve()
    executable = root / 'checkpoint_integer'
    compile_command = shlex.split(args.fc) + shlex.split(args.flags) + [
        '-o', str(executable), str(source / 'ed2_kinds.f90'), str(source / 'input_param.f90'),
        str(Path(__file__).with_name('checkpoint_driver.f90').resolve())]
    result = subprocess.run(compile_command, cwd=root, text=True, capture_output=True)
    (root / 'compile.log').write_text(result.stdout + result.stderr)
    if result.returncode:
        raise AssertionError(result.stdout + result.stderr)
    results = []

    def run(directory, command, convention, coordinates, succeeds=True, diagnostic=None):
        result = subprocess.run([str(executable), command, convention, coordinates], cwd=directory,
                                text=True, capture_output=True)
        (directory / f'{command}.log').write_text(result.stdout + result.stderr)
        if (result.returncode == 0) != succeeds:
            raise AssertionError(f'{directory.name}: unexpected status {result.returncode}\n' +
                                 result.stdout + result.stderr)
        if succeeds and 'CHECKPOINT_INTEGER_PASS' not in result.stdout:
            raise AssertionError(f'{directory.name}: pass marker absent')
        if diagnostic and diagnostic not in result.stdout + result.stderr:
            raise AssertionError(f'{directory.name}: expected diagnostic {diagnostic!r}\n' +
                                 result.stdout + result.stderr)
        results.append(dict(case=directory.name, command=command, accepted=succeeds))

    snapshots = {}
    for convention in ('colex-v1', 'lex-v1'):
        for coordinates in ('low', 'high', 'wide'):
            directory = root / f'v2-{convention}-{coordinates}'
            directory.mkdir(exist_ok=True)
            run(directory, 'write', convention, coordinates)
            data = (directory / 'wf1.bin').read_bytes()
            records = unpack_records(data)
            if len(records[0]) != 52 or len(records[5]) != 32:
                raise AssertionError('V2 header/rank width changed')
            if checkpoint_layout(data, 2)['format'] != 'basis-v2':
                raise AssertionError('Audit reader failed to recognize V2')
            if checkpoint_payload(data, 2) != records[-1]:
                raise AssertionError('Audit reader selected the wrong coefficient payload')
            # The independent reader also supports eight-byte native markers.
            if checkpoint_layout(pack_records(records, 'q'), 2)['marker_size'] != 8:
                raise AssertionError('Eight-byte markers not recognized')
            run(directory, 'read', convention, coordinates)
            snapshots[convention, coordinates] = (directory, records)

    def case(name, convention, coordinates, records, succeeds, diagnostic=None, audit_accepts=None):
        origin, _ = snapshots[convention, 'low']
        directory = root / name
        directory.mkdir(exist_ok=True)
        # Preserve the production writer's native energy filename.
        for file in origin.iterdir():
            if file.suffix == '.dat':
                shutil.copy2(file, directory / file.name)
        data = pack_records(records)
        (directory / 'wf1.bin').write_bytes(data)
        if audit_accepts is None:
            audit_accepts = succeeds
        try:
            layout = checkpoint_layout(data, 2)
        except AssertionError:
            if audit_accepts:
                raise
        else:
            if not audit_accepts:
                raise AssertionError(f'{name}: audit reader accepted malformed metadata')
            if layout['payload_size'] != 32:
                raise AssertionError(f'{name}: incorrect payload size')
        run(directory, 'read', convention, coordinates, succeeds, diagnostic)

    for convention in ('colex-v1', 'lex-v1'):
        _, records = snapshots[convention, 'low']
        old = v1_records(records)
        case(f'v1-compatible-{convention}', convention, 'low', old, True)
        # A structural reader cannot know the current basis: this rejection
        # specifically tests the production comparison without truncation.
        case(f'v1-high-mismatch-{convention}', convention, 'high', old, False,
             'representative coordinates do not match', audit_accepts=True)
        case(f'legacy-{convention}', convention, 'low', [records[-1]], convention == 'colex-v1',
             None if convention == 'colex-v1' else 'requires basis metadata', audit_accepts=True)

    _, records = snapshots['colex-v1', 'high']
    for name, tag, version, diagnostic in (
            ('tag-v2-version1', b'ED2_WAVEFUNCTION_BASIS_V2', 1, 'tag and record version disagree'),
            ('tag-v1-version2', b'ED2_WAVEFUNCTION_BASIS_V1', 2, 'tag and record version disagree'),
            ('unknown-version', b'ED2_WAVEFUNCTION_BASIS_V4', 4, 'Unknown wavefunction basis'),
            ('damaged-tag', b'XD2_WAVEFUNCTION_BASIS_V2', 2, 'unexpected trailing bytes')):
        changed = list(records)
        changed[0] = tag.ljust(32) + records[0][32:48] + struct.pack('=i', version)
        case(name, 'colex-v1', 'high', changed, False, diagnostic)
    changed = list(records)
    changed[5] = struct.pack('=2q', 1, 4294967299) + records[5][16:]
    case('changed-rank', 'colex-v1', 'high', changed, False,
         'representative coordinates do not match', audit_accepts=True)
    changed = list(records)
    changed[5] = records[5][:-1]
    case('truncated-rank-record', 'colex-v1', 'high', changed, False,
         'Invalid wavefunction basis metadata representatives')

    audit = dict(status='pass', executions=len(results), results=results,
                 compile_command=compile_command)
    (root / 'audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    print(f'ED2_INTEGER_CHECKPOINT_PASS executions={len(results)}')
    if temporary is not None:
        temporary.cleanup()


if __name__ == '__main__':
    main()
