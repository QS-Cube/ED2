#!/usr/bin/env python3
"""Capture configured native build metadata without guessing a compiler.

Python >=3.6; the configured source/Makefile must contain unambiguous literal
FC, FCFLAGS, LIBS and LDFLAGS assignments.  This is a receipt of the configured
build and inspected executable, not proof independent of the CI build chain.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def configured_values(path):
    text = path.read_text()
    result = {}
    for name in ('FC', 'FCFLAGS', 'LIBS', 'LDFLAGS'):
        matches = re.findall(r'^' + name + r'[ \t]*=[ \t]*(.*)$', text, re.M)
        if len(matches) != 1:
            raise ValueError('{} must have exactly one assignment in {}'.format(name, path))
        value = matches[0].strip()
        # Do not run make or a shell to evaluate arbitrary recipe expressions.
        if value.endswith('\\') or '$' in value:
            raise ValueError('Unresolved or continued {} in {}'.format(name, path))
        result[name] = value
    if not result['FC']:
        raise ValueError('Configured FC is empty')
    return result


def inspect(command):
    completed = subprocess.run(command, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, universal_newlines=True,
                               timeout=30, check=False)
    return dict(command=command, returncode=completed.returncode, output=completed.stdout)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-root', type=Path, required=True)
    parser.add_argument('--build-root', type=Path, help='Defaults to source root; specify for out-of-tree builds')
    parser.add_argument('--exe', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True, help='Fresh JSON filename')
    args = parser.parse_args(argv)
    source = args.source_root.resolve()
    build = (args.build_root or source).resolve()
    executable = args.exe.resolve()
    output = args.out.resolve()
    if output.exists():
        parser.error('--out exists; preserve it and choose a new filename')
    makefile = build / 'source' / 'Makefile'
    if not makefile.is_file():
        parser.error('Configured source/Makefile is missing')
    if not executable.is_file() or executable.parent != makefile.parent:
        parser.error('--exe must be a file in the configured build source directory')
    try:
        source_paths = sorted((source / 'source').glob('*.f90'))
        required_sources = {'ed2_kinds.f90', 'blas_lapack_interfaces.f90', 'input_param.f90',
                            'lex_symmetry.f90', 'state_lists.f90', 'ham2vec.f90',
                            'lanczos.f90', 'eigen_solver.f90', 'get_expectation_values.f90', 'main.f90'}
        if not required_sources <= {path.name for path in source_paths}:
            raise ValueError('Source root lacks one or more mainline production modules')
        values = configured_values(makefile)
        compiler = shlex.split(values['FC'])
        if not compiler:
            raise ValueError('Configured compiler command is empty')
        compiler_path = shutil.which(compiler[0])
        if compiler_path is None:
            raise ValueError('Configured compiler is not executable: ' + compiler[0])
        version = inspect(compiler + ['--version'])
        if version['returncode']:
            raise ValueError('Configured compiler --version failed: ' + version['output'])
        ldd = shutil.which('ldd')
        dependencies = inspect([ldd, str(executable)]) if ldd else dict(status='NOT_AVAILABLE')
        record = dict(schema='ed2-native-build-v1',
                      captured_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                      source_root=str(source), build_root=str(build),
                      configured_values=values,
                      compiler_executable=str(Path(compiler_path).resolve()),
                      compiler_version=version, linked_libraries=dependencies,
                      executable=str(executable), executable_sha256=sha256(executable),
                      build_config_sha256={str(path.relative_to(build)): sha256(path)
                                           for path in (makefile, build / 'config.status', build / 'config.log')
                                           if path.is_file()},
                      source_sha256={str(path.relative_to(source)): sha256(path)
                                     for path in source_paths},
                      limitations='Build/executable correspondence relies on the recorded CI build chain; '
                                  'ldd records resolved paths, not library binary hashes.')
        output.parent.mkdir(parents=True, exist_ok=True)
        temporary = output.with_name(output.name + '.tmp')
        temporary.write_text(json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + '\n')
        os.replace(str(temporary), str(output))
    except (ValueError, OSError, subprocess.TimeoutExpired) as exc:
        print('ED2_BUILD_CAPTURE_FAIL: {}'.format(exc), file=sys.stderr)
        return 1
    print('ED2_BUILD_CAPTURE_PASS ' + str(output))
    return 0


if __name__ == '__main__':
    sys.exit(main())
