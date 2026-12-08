#!/usr/bin/env python3
"""Reproduce the small scientific-application recipes with a built QS3ED2.

Python >=3.6 and NumPy; no ED2 implementation/oracle is imported.  Reference
matrices use explicit local ladder elements in a product-state occupation
basis.  ALG=3 compares the entire selected spectrum, plus response local
magnetizations.  These are finite-model checks, not performance measurements.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import time

# Set these before importing NumPy, including for the independent reference.
for _key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
             'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[_key] = '1'
import numpy as np


ENERGY_TOL = 2.e-11
MAGNETIZATION_TOL = 2.e-11
DELTAS = (1.e-3, 5.e-4)
WINDOWS = ((0, 1), (1, 2), (0, 2), (0, 3), (0, 4))
SPECTRAL_CHI = (1., 19. / 14., 33. / 14., 33. / 14., 33. / 14.)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True,
                                    allow_nan=False) + '\n')
    os.replace(str(temporary), str(path))


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def doc_fixtures(source_root):
    """Fail if the checked-in exact recipes drift from their published blocks."""
    fixtures = Path(__file__).resolve().parent / 'fixtures'
    records = []
    for name, document in (('plateau4', 'mixed_spin_plateau.md'),
                           ('response4', 'symmetry_breaking_response.md')):
        doc_path = source_root / 'docs' / 'vp' / document
        text = doc_path.read_text()
        blocks = re.findall(r'```fortran\n(.*?)```', text, re.S)
        require(len(blocks) == 1, 'Expected one complete native recipe in ' + document)
        expected = {'input.dat': blocks[0], 'list_ij_cf.dat': ''}
        expected.update(re.findall(
            r'`(list_[A-Za-z0-9_]+\.dat)`:\n\n```text\n(.*?)```', text, re.S))
        if name == 'plateau4':
            expected['list_hvec.dat'] = ''
        actual_files = set(p.name for p in (fixtures / name).iterdir() if p.is_file())
        require(actual_files == set(expected), 'Fixture file set drift: ' + name)
        for filename, content in sorted(expected.items()):
            path = fixtures / name / filename
            require(path.read_text() == content,
                    'Published recipe differs from fixture: ' + str(path))
        records.append({'fixture': name, 'document': 'docs/vp/' + document,
                        'document_sha256': sha256(doc_path),
                        'files': {n: sha256(fixtures / name / n) for n in sorted(expected)}})
    return records


def state_space(caps, window):
    return [a for a in itertools.product(*(range(c + 1) for c in caps))
            if window[0] <= sum(a) <= window[1]]


def matrix(case, window=None):
    """Explicit exchange/field operator, independent of ED2 ranks and Hx."""
    caps = case['caps']
    states = state_space(caps, window if window is not None else case['window'])
    index = {a: k for k, a in enumerate(states)}
    h = np.zeros((len(states), len(states)))
    local_x = [np.zeros_like(h) for _ in caps]
    local_z = [np.zeros(len(states)) for _ in caps]
    for k, a in enumerate(states):
        for i, cap in enumerate(caps):
            z = cap / 2. - a[i]
            local_z[i][k] = z
            h[k, k] += case['hz'][i] * z
            for change in (-1, 1):
                b = list(a)
                b[i] += change
                target = index.get(tuple(b))
                if target is not None:
                    amp = .5 * math.sqrt(a[i] * (cap - a[i] + 1)
                                          if change == -1 else
                                          (a[i] + 1) * (cap - a[i]))
                    local_x[i][target, k] += amp
                    h[target, k] += case['hx'][i] * amp
        for i in range(len(caps)):
            j = (i + 1) % len(caps)
            h[k, k] += (caps[i] / 2. - a[i]) * (caps[j] / 2. - a[j])
            for u, v in ((i, j), (j, i)):
                if a[u] and a[v] < caps[v]:
                    b = list(a)
                    b[u] -= 1
                    b[v] += 1
                    target = index.get(tuple(b))
                    if target is not None:
                        h[target, k] += .5 * math.sqrt(
                            a[u] * (caps[u] - a[u] + 1) *
                            (a[v] + 1) * (caps[v] - a[v]))
    require(np.max(np.abs(h - h.T)) < 1.e-13, 'Reference is not symmetric')
    return h, states, local_x, local_z


def trivial_basis(states, permutations):
    """Independent orbit BFS; no representative-order assumption."""
    lookup = {a: k for k, a in enumerate(states)}
    remaining = set(range(len(states)))
    columns = []
    while remaining:
        start = min(remaining)
        orbit, frontier = {start}, [start]
        while frontier:
            current = frontier.pop()
            for permutation in permutations:
                moved = [0] * len(permutation)
                for i, value in enumerate(states[current]):
                    moved[permutation[i]] = value
                target = lookup[tuple(moved)]
                if target not in orbit:
                    orbit.add(target)
                    frontier.append(target)
        remaining.difference_update(orbit)
        column = np.zeros(len(states))
        column[sorted(orbit)] = 1. / math.sqrt(len(orbit))
        columns.append(column)
    return np.column_stack(columns)


def reference(case):
    h, states, local_x, local_z = matrix(case)
    basis = None
    if case.get('symmetry') == 'dihedral':
        n = len(case['caps'])
        basis = trivial_basis(states, [tuple((i + 2) % n for i in range(n)),
                                      tuple((-i) % n for i in range(n))])
        projected = basis.T.dot(h).dot(basis)
    else:
        projected = h
    values, vectors = np.linalg.eigh(projected)
    ground = vectors[:, 0] if basis is None else basis.dot(vectors[:, 0])
    residual = float(np.linalg.norm(h.dot(ground) - values[0] * ground))
    require(residual < 2.e-12, 'Independent ground-state residual too large')
    magnetization = [[float(ground.dot(x).dot(ground)), 0.,
                      float(np.sum(ground ** 2 * z))]
                     for x, z in zip(local_x, local_z)]
    result = {'energies': [float(x) for x in values],
              'ground_energy': float(values[0]), 'raw_dimension': len(states),
              'reduced_dimension': len(values), 'local_magnetization': magnetization,
              'reference_retained_residual': residual}
    if case['family'] == 'response':
        weights = [1.] * 4 if case['source'] == 'uniform' else [1., -1., 1., -1.]
        result['source_magnetization'] = float(sum(
            w * row[0] for w, row in zip(weights, magnetization)) / 4.)
        full_h, full_states, _, _ = matrix(case, (0, 4))
        lookup = {a: k for k, a in enumerate(full_states)}
        embedded = np.zeros(len(full_states))
        embedded[[lookup[a] for a in states]] = ground
        outside = np.ones(len(full_states), dtype=bool)
        outside[[lookup[a] for a in states]] = False
        result['reference_leakage'] = float(np.linalg.norm(
            (full_h.dot(embedded) - values[0] * embedded)[outside]))
    return result


def plateau_case(length, twice_spin, occupation, symmetry='identity',
                 representative='colex', fixture=None):
    n = 2 * length
    return dict(name='plateau-L{}-s{}-n{}-{}-{}'.format(
        length, twice_spin, occupation, symmetry, representative),
        family='plateau', length=length, twice_spin=twice_spin,
        occupation=occupation, caps=[twice_spin, 1] * length,
        window=(occupation, occupation), hx=[0.] * n, hz=[0.] * n,
        symmetry=symmetry, representative=representative, fixture=fixture,
        local_magnetization=False)


def response_case(window, source, delta, representative='colex', fixture=None):
    weights = [1.] * 4 if source == 'uniform' else [1., -1., 1., -1.]
    return dict(name='response-{}-{}-{}-d{}-{}'.format(
        window[0], window[1], source, format(delta, '.1e'), representative),
        family='response', source=source, delta=delta, caps=[1] * 4,
        window=window, hx=[-delta * w for w in weights], hz=[-1.5] * 4,
        symmetry='identity', representative=representative, fixture=fixture,
        local_magnetization=True)


def campaign():
    cases = []
    for length in (2, 3, 4):
        for spin in (1, 2, 3):
            for occupation in range(length + 1):
                cases.append(plateau_case(length, spin, occupation))
    # Complete the analytic four-site table, and execute the published deck.
    cases.append(plateau_case(2, 2, 3))
    for representative in ('colex', 'lex'):
        cases.append(plateau_case(2, 2, 2, 'dihedral', representative, 'plateau4'))
        # L=3 additionally exercises a noncommuting T/I group action.
        cases.append(plateau_case(3, 2, 3, 'dihedral', representative))
    for window in WINDOWS:
        fixture = 'response4' if window == (0, 2) else None
        cases.append(response_case(window, 'staggered', .1, fixture=fixture))
        for delta in (0., DELTAS[0], -DELTAS[0], DELTAS[1], -DELTAS[1]):
            cases.append(response_case(window, 'staggered', delta))
    cases.append(response_case((0, 2), 'staggered', .1, 'lex', 'response4'))
    for delta in (0., .1, -.1, DELTAS[0], -DELTAS[0]):
        cases.append(response_case((0, 4), 'uniform', delta))
    require(len({c['name'] for c in cases}) == len(cases), 'Duplicate case names')
    return cases


def write_deck(work, case):
    work.mkdir(parents=True, exist_ok=False)
    if case.get('fixture'):
        fixture = Path(__file__).resolve().parent / 'fixtures' / case['fixture']
        for path in fixture.iterdir():
            shutil.copyfile(str(path), str(work / path.name))
    else:
        caps, window = case['caps'], case['window']
        n = len(caps)
        (work / 'list_spin.dat').write_text(''.join('{}\n'.format(c / 2.) for c in caps))
        (work / 'list_NODmax.dat').write_text(''.join(
            '{}\n'.format(min(c, window[1])) for c in caps))
        (work / 'list_xyz_dm_gamma.dat').write_text(''.join(
            '{} {} 1 1 1 0 0 0 0 0 0\n'.format(i + 1, (i + 1) % n + 1)
            for i in range(n)))
        (work / 'list_hvec.dat').write_text(''.join(
            '{} {:.17g} 0 {:.17g}\n'.format(i + 1, x, z)
            for i, (x, z) in enumerate(zip(case['hx'], case['hz']))
            if x or z))
        (work / 'list_ij_cf.dat').write_text('')
        length = case['length'] if case['symmetry'] == 'dihedral' else 1
        inversion = 2 if case['symmetry'] == 'dihedral' else 1
        if case['symmetry'] == 'dihedral':
            (work / 'list_p1.dat').write_text(''.join(
                '{}\n'.format((i + 2) % n + 1) for i in range(n)))
            (work / 'list_p2.dat').write_text(''.join(
                '{}\n'.format((-i) % n + 1) for i in range(n)))
        fields = sum(bool(x or z) for x, z in zip(case['hx'], case['hz']))
        (work / 'input.dat').write_text('''&input_parameters
 NOS={n}, NODmin={lo}, NODmax={hi},
 L1={length}, L2={inversion}, L3=1, L4=1, L5=1, L6=1,
 M1=0, M2=0, M3=0, M4=0, M5=0, M6=0,
 NO_one={fields}, NO_two={n}, wk_dim=-1, MNTE=-1, ALG=3,
 wr_wf=0, re_wf=0, cal_lm={local}, cal_cf=0, NO_two_cf=0,
 FILE_spin="list_spin.dat", FILE_NODmax="list_NODmax.dat",
 FILE_S1="list_p1.dat", FILE_S2="list_p2.dat",
 FILE_xyz_dm_gamma="list_xyz_dm_gamma.dat",
 FILE_hvec="list_hvec.dat", FILE_two_cf="list_ij_cf.dat",
 FILE_wf="./", OUTDIR="./"
/
'''.format(n=n, lo=window[0], hi=window[1], length=length,
           inversion=inversion, fields=fields, local=int(case['local_magnetization'])))
    return {p.name: sha256(p) for p in sorted(work.iterdir()) if p.is_file()}


def execute(exe, work, case, expected, timeout):
    result = {'name': case['name'], 'family': case['family'],
              'status': 'INCOMPLETE', 'representative': case['representative'],
              'reference': expected, 'case': case,
              'native_residual_status': 'NOT_RECORDED; exact recipe has wr_wf=0'}
    result['input_sha256'] = write_deck(work, case)
    env = {k: v for k, v in os.environ.items() if not k.startswith('ED2_')}
    env.update(OMP_NUM_THREADS='1', OMP_DYNAMIC='FALSE', OPENBLAS_NUM_THREADS='1',
               MKL_NUM_THREADS='1', ED2_REPRESENTATIVE=case['representative'])
    result['environment'] = {k: env[k] for k in (
        'OMP_NUM_THREADS', 'OMP_DYNAMIC', 'OPENBLAS_NUM_THREADS',
        'MKL_NUM_THREADS', 'ED2_REPRESENTATIVE')}
    result['command'] = [str(exe)]
    start = time.monotonic()
    try:
        # File stdout preserves output even on a timeout; no text=True (Py3.6).
        with (work / 'input.dat').open('rb') as inp, (work / 'stdout.log').open('wb') as out:
            process = subprocess.run([str(exe)], cwd=str(work), env=env,
                                     stdin=inp, stdout=out, stderr=subprocess.STDOUT,
                                     timeout=timeout, check=False)
        result['returncode'] = process.returncode
        require(process.returncode == 0, 'Native return code {}'.format(process.returncode))
        stdout = (work / 'stdout.log').read_text(errors='replace')
        raw = re.findall(r'\bTHS\s*=\s*([0-9]+)', stdout)
        reduced = re.findall(r'\bTHS\(k\)\s*=\s*([0-9]+)', stdout)
        require(len(raw) == len(reduced) == 1, 'Missing or ambiguous basis dimensions')
        result['raw_dimension'], result['reduced_dimension'] = int(raw[0]), int(reduced[0])
        require(result['raw_dimension'] == expected['raw_dimension'], 'Raw dimension mismatch')
        require(result['reduced_dimension'] == expected['reduced_dimension'], 'Reduced dimension mismatch')
        energy_table = np.loadtxt(str(work / 'eigenvalues.dat'), ndmin=2)
        require(energy_table.shape == (expected['reduced_dimension'], 2), 'Spectrum shape mismatch')
        require(np.array_equal(energy_table[:, 0], np.arange(1, len(energy_table) + 1)),
                'Eigenvalue indices are not consecutive from 1')
        energies = energy_table[:, 1]
        require(np.all(np.isfinite(energies)), 'Nonfinite native spectrum')
        error = float(np.max(np.abs(energies - expected['energies'])))
        result.update(ground_energy=float(energies[0]), max_spectrum_error=error)
        require(error <= ENERGY_TOL, 'Spectrum error {}'.format(error))
        if case['local_magnetization']:
            table = np.loadtxt(str(work / 'local_mag.dat'), ndmin=2)
            require(table.shape == (len(case['caps']), 4), 'Local magnetization shape mismatch')
            require(np.array_equal(table[:, 0], np.arange(1, len(table) + 1)),
                    'Unexpected site ordering')
            require(np.all(np.isfinite(table)), 'Nonfinite native magnetization')
            error = float(np.max(np.abs(table[:, 1:4] - expected['local_magnetization'])))
            result['max_magnetization_error'] = error
            result['local_magnetization'] = table[:, 1:4].tolist()
            weights = np.ones(4) if case['source'] == 'uniform' else np.array([1., -1., 1., -1.])
            result['source_magnetization'] = float(weights.dot(table[:, 1]) / 4.)
            require(error <= MAGNETIZATION_TOL, 'Magnetization error {}'.format(error))
        result['status'] = 'PASS'
    except subprocess.TimeoutExpired as exc:
        result.update(status='TIMEOUT', error=str(exc))
    except (AssertionError, OSError, ValueError) as exc:
        result.update(status='FAIL', error=str(exc))
    result['wall_seconds'] = time.monotonic() - start
    result['output_sha256'] = {p.name: sha256(p) for p in sorted(work.iterdir())
                               if p.is_file() and p.name not in result['input_sha256']}
    write_json(work / 'comparison.json', result)
    return result


def derive(results, reference_only=False):
    """Physical claims use complete finite-model case families only."""
    values = {}
    for result in results:
        require(result['status'] == ('REFERENCE_ONLY' if reference_only else 'PASS'),
                'Cannot derive application results from failed/incomplete cases')
        values[result['name']] = result['reference'] if reference_only else result
    plateau = []
    for length in (2, 3, 4):
        for spin in (1, 2, 3):
            energies = [values[plateau_case(length, spin, n)['name']]['ground_energy']
                        for n in range(length + 1)]
            crossings = [(energies[n] - energies[length]) / (length - n)
                         for n in range(length)]
            hc = min(crossings)
            require(abs(hc - crossings[-1]) < 1.e-9, 'Adjacent crossing is not first')
            if length == 2:
                require(abs(hc - spin) < 1.e-11, 'Analytic four-site upper field mismatch')
            plateau.append(dict(length=length, spin=spin / 2., energies=energies,
                                upper_field=hc, adjacent_field=crossings[-1],
                                competing_crossings=crossings))
    four_site = []
    for occupation, exact_energy, raw_dim in zip(range(4), (2., -1., -3., -3.), (1, 4, 8, 10)):
        observed = values[plateau_case(2, 2, occupation)['name']]
        require(abs(observed['ground_energy'] - exact_energy) < ENERGY_TOL,
                'Analytic four-site energy mismatch')
        require(observed['raw_dimension'] == raw_dim, 'Analytic four-site dimension mismatch')
        four_site.append(dict(occupation=occupation, ground_energy=observed['ground_energy'],
                              exact_energy=exact_energy, raw_dimension=raw_dim))
    symmetry = []
    for length in (2, 3):
        identity = values[plateau_case(length, 2, length)['name']]['ground_energy']
        for rep in ('colex', 'lex'):
            projected = values[plateau_case(length, 2, length, 'dihedral', rep)['name']]['ground_energy']
            error = abs(identity - projected)
            require(error < ENERGY_TOL, 'Identity / dihedral ground energies disagree')
            symmetry.append(dict(length=length, representative=rep, ground_energy_error=error))
    response = []
    for window, exact_chi in zip(WINDOWS, SPECTRAL_CHI):
        e0 = values[response_case(window, 'staggered', 0.)['name']]['ground_energy']
        require(abs(e0 + 2.5) < ENERGY_TOL, 'Wrong zero-source ground energy')
        estimates = []
        for delta in DELTAS:
            plus = values[response_case(window, 'staggered', delta)['name']]
            minus = values[response_case(window, 'staggered', -delta)['name']]
            chi_m = (plus['source_magnetization'] - minus['source_magnetization']) / (2. * delta)
            chi_e = -(plus['ground_energy'] + minus['ground_energy'] - 2. * e0) / (4. * delta ** 2)
            even = abs(plus['ground_energy'] - minus['ground_energy'])
            odd = abs(plus['source_magnetization'] + minus['source_magnetization'])
            require(even < ENERGY_TOL and odd < MAGNETIZATION_TOL,
                    'Source sign symmetry failed')
            estimates.append(dict(delta=delta, chi_magnetization=chi_m, chi_energy=chi_e,
                                  energy_evenness_error=even, magnetization_oddness_error=odd))
        rich_m = (4. * estimates[1]['chi_magnetization'] - estimates[0]['chi_magnetization']) / 3.
        rich_e = (4. * estimates[1]['chi_energy'] - estimates[0]['chi_energy']) / 3.
        require(abs(rich_m - exact_chi) < 5.e-7, 'Extrapolated magnetization response mismatch')
        require(abs(rich_e - exact_chi) < 5.e-6, 'Extrapolated energy response mismatch')
        finite = values[response_case(window, 'staggered', .1)['name']]
        response.append(dict(window=list(window), exact_chi=exact_chi, estimates=estimates,
                             chi_magnetization_extrapolated=rich_m,
                             chi_energy_extrapolated=rich_e,
                             finite_source_energy=finite['ground_energy'],
                             finite_source_magnetization=finite['source_magnetization']))
    uniform = []
    for delta in (0., .1, -.1, DELTAS[0], -DELTAS[0]):
        observed = values[response_case((0, 4), 'uniform', delta)['name']]
        field = math.hypot(1.5, delta)
        energy_error = abs(observed['ground_energy'] + 1. + field)
        magnetization_error = abs(observed['source_magnetization'] - delta / (4. * field))
        require(energy_error < ENERGY_TOL and magnetization_error < MAGNETIZATION_TOL,
                'Uniform-field rotation identity failed')
        uniform.append(dict(delta=delta, energy_error=energy_error,
                            magnetization_error=magnetization_error))
    return dict(status='REFERENCE_ONLY' if reference_only else 'PASS',
                scope='Finite rings and projected windows; no thermodynamic or timing claim',
                plateau=plateau, analytic_four_site=four_site,
                symmetry=symmetry, response=response, uniform=uniform)


def provenance(root, exe, build_info):
    source_paths = sorted((root / 'source').glob('*.f90'))
    required_sources = {'ed2_kinds.f90', 'blas_lapack_interfaces.f90', 'input_param.f90',
                        'lex_symmetry.f90', 'state_lists.f90', 'ham2vec.f90',
                        'lanczos.f90', 'eigen_solver.f90', 'get_expectation_values.f90', 'main.f90'}
    require(required_sources <= {p.name for p in source_paths},
            'Source root lacks one or more mainline production modules')
    record = dict(python=sys.version, numpy=np.__version__, platform=platform.platform(),
                  runner_sha256=sha256(__file__), source_root=str(root),
                  source_sha256={str(p.relative_to(root)): sha256(p)
                                 for p in source_paths})
    for label, command in (('git_commit', ['git', 'rev-parse', 'HEAD']),
                           ('git_status', ['git', 'status', '--short'])):
        try:
            record[label] = subprocess.check_output(command, cwd=str(root),
                                                     universal_newlines=True).strip()
        except (OSError, subprocess.CalledProcessError):
            record[label] = None
    record['executable'] = str(exe) if exe is not None else None
    record['executable_sha256'] = sha256(exe) if exe is not None else None
    record['build_information'] = json.loads(build_info.read_text()) if build_info else None
    if build_info:
        supplied = record['build_information']
        require(supplied.get('schema') == 'ed2-native-build-v1',
                'Build information must be produced by capture_build.py')
        require(exe is not None and supplied.get('executable_sha256') == record['executable_sha256'],
                'Build receipt does not match the inspected executable')
        require(supplied.get('source_sha256') == record['source_sha256'],
                'Build receipt does not match the current Fortran source files')
    record['build_information_status'] = 'provided' if build_info else 'not provided; compiler not inferred from binary'
    return record


def write_csv(path, results):
    keys = ['name', 'family', 'status', 'representative', 'raw_dimension',
            'reduced_dimension', 'ground_energy', 'max_spectrum_error',
            'max_magnetization_error', 'source_magnetization', 'wall_seconds']
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=keys, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(results)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exe', type=Path, help='Built QS3ED2 executable')
    parser.add_argument('--out', type=Path, required=True, help='Fresh output directory (must not exist)')
    parser.add_argument('--source-root', type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument('--build-info', type=Path, help='Optional externally captured compiler/build JSON')
    parser.add_argument('--timeout', type=float, default=60., help='Seconds per tiny native case')
    parser.add_argument('--reference-only', action='store_true', help='Validate reference/decks; never report native PASS')
    args = parser.parse_args(argv)
    root, out = args.source_root.resolve(), args.out.resolve()
    if out.exists():
        parser.error('--out already exists; choose a fresh directory')
    exe = args.exe.resolve() if args.exe is not None else None
    if not args.reference_only and (exe is None or not exe.is_file() or not os.access(str(exe), os.X_OK)):
        parser.error('--exe must name an executable unless --reference-only is set')
    if not math.isfinite(args.timeout) or args.timeout <= 0:
        parser.error('--timeout must be finite and positive')
    out.mkdir(parents=True)
    cases, results = campaign(), []
    audit = dict(status='INCOMPLETE', planned=len(cases), completed=0, passed=0,
                 reference_only=args.reference_only, started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                 tolerances=dict(spectrum=ENERGY_TOL, local_magnetization=MAGNETIZATION_TOL),
                 native_cases_executed=0, failure=None)
    start = time.monotonic()
    write_json(out / 'audit.json', audit)
    exitcode = 1
    try:
        write_json(out / 'provenance.json', provenance(root, exe, args.build_info))
        write_json(out / 'document-fixtures.json', doc_fixtures(root))
        for number, case in enumerate(cases, 1):
            print('START {} ({}/{})'.format(case['name'], number, len(cases)), flush=True)
            expected = reference(case)
            if args.reference_only:
                result = dict(name=case['name'], family=case['family'], status='REFERENCE_ONLY',
                              representative=case['representative'], case=case, reference=expected)
                work = out / 'cases' / case['name']
                result['input_sha256'] = write_deck(work, case)
                write_json(work / 'comparison.json', result)
            else:
                result = execute(exe, out / 'cases' / case['name'], case, expected, args.timeout)
                audit['native_cases_executed'] += 1
            results.append(result)
            audit.update(completed=len(results),
                         passed=sum(r['status'] == 'PASS' for r in results))
            write_json(out / 'audit.json', audit)
            print('{} {}'.format(result['status'], case['name']), flush=True)
        derived = derive(results, args.reference_only)
        write_json(out / 'derived.json', derived)
        audit['status'] = 'REFERENCE_ONLY' if args.reference_only else 'PASS'
        exitcode = 0
    except KeyboardInterrupt:
        audit.update(status='INCOMPLETE', failure='interrupted')
        exitcode = 130
    except Exception as exc:
        audit.update(status='FAIL', failure='{}: {}'.format(type(exc).__name__, exc))
    finally:
        audit.update(ended_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                     wall_seconds=time.monotonic() - start,
                     failed=sum(r['status'] in ('FAIL', 'TIMEOUT') for r in results),
                     not_run=len(cases) - len(results))
        write_json(out / 'audit.json', audit)
        write_csv(out / 'trials.csv', results)
    print('ED2_SCIENTIFIC_APPLICATIONS_{} completed={}/{}'.format(
        audit['status'], audit['completed'], audit['planned']), flush=True)
    return exitcode


if __name__ == '__main__':
    sys.exit(main())
