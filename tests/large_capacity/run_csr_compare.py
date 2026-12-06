#!/usr/bin/env python3
"""Standalone matched cubic CSR comparison; Python 3.6 and standard library.

One executable compares two-pass direct, one-pass scratch spool, and padded
then pack/release. The source snapshot, compiler, library contract, affinity,
full native-array hashes, timing blocks, and failure records are retained.
This measures cache construction and repeated H*x, not a complete solver.
"""
from __future__ import print_function
import argparse
import csv
import datetime
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import signal
import socket
import statistics
import subprocess
import sys
import tarfile
import tempfile
import time

LANES = ('two_pass', 'spool', 'padded_pack')


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + '\n')
    os.replace(str(temporary), str(path))


def measure_child(rss_path, command):
    """Per-child RSS, including a possible Python pre-exec startup floor."""
    process = subprocess.Popen(command)
    while True:
        try:
            _, status, usage = os.wait4(process.pid, 0)
            break
        except InterruptedError:
            continue
    if os.WIFEXITED(status):
        code = os.WEXITSTATUS(status)
    elif os.WIFSIGNALED(status):
        code = 128 + os.WTERMSIG(status)
    else:
        code = 1
    process.returncode = code
    Path(rss_path).write_text(str(int(usage.ru_maxrss)) + '\n')
    return code


def comb(n, k):
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    value = 1
    for j in range(1, k + 1):
        value = value * (n - k + j) // j
    return value


def load_preflight(source):
    # The imported preflight module keeps its local comb binding. Restore
    # the Python standard library after compatibility import on Python 3.6.
    missing = not hasattr(math, 'comb')
    if missing:
        math.comb = comb
    try:
        spec = importlib.util.spec_from_file_location('ed2_compare_preflight',
            str(source / 'tests/large_capacity/preflight.py'))
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        if missing:
            del math.comb


def input_text(length, flips, blocks, reps):
    # Same ordered cubic generators as tests/lex_basis/validate_v4.py.
    n = length ** 3
    def site(x, y, z):
        return 1 + x % length + length * (y % length + length * (z % length))
    xyz = [((s - 1) % length, ((s - 1) // length) % length,
            (s - 1) // (length * length)) for s in range(1, n + 1)]
    operations = (lambda x,y,z: (x+1,y,z), lambda x,y,z: (x,y+1,z),
                  lambda x,y,z: (x,y,z+1), lambda x,y,z: (-y,x,z),
                  lambda x,y,z: (x,-y,-z), lambda x,y,z: (-y,-z,-x))
    lines = ['{} {} {} {}'.format(length, flips, blocks, reps)]
    lines.extend(' '.join(map(str, [0] + [site(*op(*p)) for p in xyz]))
                 for op in operations)
    return '\n'.join(lines) + '\n'


def capture(command, env=None, cwd=None):
    try:
        result = subprocess.run(command, cwd=str(cwd) if cwd else None, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
        return dict(command=command, returncode=result.returncode,
                    output=result.stdout.decode('utf-8', errors='replace'))
    except (OSError, subprocess.TimeoutExpired) as error:
        return dict(command=command, error=str(error))


def run_logged(command, work, log, env, deadline, stdin=None, label='command'):
    require(time.monotonic() < deadline, 'Total run budget exhausted before ' + label)
    with log.open('wb') as output:
        proc = subprocess.Popen(command, cwd=str(work), env=env, stdin=stdin,
            stdout=output, stderr=subprocess.STDOUT, start_new_session=True)
        started = time.monotonic()
        next_heartbeat = started + 30
        try:
            while proc.poll() is None:
                now = time.monotonic()
                if now >= deadline:
                    raise RuntimeError('Total run budget exhausted during ' + label)
                if now >= next_heartbeat:
                    print('RUNNING {} {:.0f}s'.format(label, now - started), flush=True)
                    next_heartbeat = now + 30
                time.sleep(min(0.25, max(0.001, deadline - now)))
            require(proc.returncode == 0, '{} failed with code {}; see {}'.format(label, proc.returncode, log))
        except BaseException:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            if proc.poll() is None:
                try:
                    proc.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    pass
            # The measurement wrapper may exit before a descendant. Kill
            # the complete original group even if its leader has exited.
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait()
            raise
    return time.monotonic() - started


def build(source, out, env, deadline):
    build_dir = out / 'build'
    build_dir.mkdir()
    snap = build_dir / 'source'
    snap.mkdir()
    names = ['ed2_kinds', 'blas_lapack_interfaces', 'input_param', 'lex_symmetry',
             'state_lists', 'ham2vec', 'lanczos', 'eigen_solver']
    paths = []
    for name in names:
        target = snap / (name + '.f90')
        shutil.copyfile(str(source / 'source' / target.name), str(target))
        paths.append(target)
    for name, origin in [('csr_compare_driver.f90', source / 'tests/large_capacity/csr_compare_driver.f90'),
                         ('blas_contract.f90', source / 'tests/cpc_blas_lapack_contract_driver.f90')]:
        shutil.copyfile(str(origin), str(snap / name))
    fc = shlex.split(os.environ.get('ED2_FC', os.environ.get('FC', 'gfortran')))
    flags = shlex.split(os.environ.get('ED2_FCFLAGS', '-O2 -fopenmp'))
    ldflags = shlex.split(os.environ.get('ED2_LDFLAGS', ''))
    libs = shlex.split(os.environ.get('ED2_LIBS', '-llapack -lblas'))
    require(fc, 'Empty compiler command')
    blasdir = os.environ.get('BLASDIR')
    if blasdir:
        directory = str(Path(blasdir).resolve(strict=True))
        ldflags = ['-L' + directory, '-Wl,-rpath,' + directory] + ldflags
        env['LD_LIBRARY_PATH'] = directory + (':' + env['LD_LIBRARY_PATH'] if env.get('LD_LIBRARY_PATH') else '')
    commands = [fc + flags + ['-c'] + [str(p) for p in paths]]
    objects = [str(build_dir / (name + '.o')) for name in names]
    driver = build_dir / 'csr_compare_driver'
    contract = build_dir / 'blas_contract'
    commands += [fc + flags + ['-I', str(build_dir), '-o', str(driver)] + objects +
                 [str(snap / 'csr_compare_driver.f90')] + ldflags + libs,
                 fc + flags + ['-I', str(build_dir), '-o', str(contract)] + objects +
                 [str(snap / 'blas_contract.f90')] + ldflags + libs]
    record = dict(compiler=capture(fc + ['--version'], env=env), commands=commands,
                  source_sha256={p.name: sha(p) for p in snap.glob('*.f90')},
                  source_root=str(source))
    provenance_files = ['tests/large_capacity/run_csr_compare.py', 'tests/large_capacity/preflight.py',
                        'tests/large_capacity/pbs_csr_compare.py', 'SOURCE_MANIFEST.json']
    record['harness_sha256'] = {name:sha(source / name) for name in provenance_files if (source / name).is_file()}
    harness_snapshot = build_dir / 'harness'
    harness_snapshot.mkdir()
    for name in provenance_files:
        if (source / name).is_file():
            shutil.copyfile(str(source / name), str(harness_snapshot / Path(name).name))
    record['executed_runner_sha256'] = sha(Path(__file__).resolve())
    if (source / '.git').exists():
        record['git_head'] = capture(['git', 'rev-parse', 'HEAD'], cwd=source)
        record['git_status'] = capture(['git', 'status', '--porcelain'], cwd=source)
    else:
        record['git_head'] = record['git_status'] = {'available': False, 'reason': 'Source archive without .git'}
    if (source / 'SOURCE_MANIFEST.json').is_file():
        record['source_manifest'] = json.loads((source / 'SOURCE_MANIFEST.json').read_text())
    write_json(out / 'build.json', record)
    for i, command in enumerate(commands):
        run_logged(command, build_dir, out / ('build-{}.log'.format(i + 1)), env,
                   deadline, label='build {}'.format(i + 1))
    run_logged([str(contract)], build_dir, out / 'blas-contract.log', env, deadline,
               label='BLAS/LAPACK contract')
    require('BLAS_LAPACK_TYPED_INTERFACE_REGRESSION_PASS' in (out / 'blas-contract.log').read_text(),
            'Typed BLAS/LAPACK contract marker missing')
    record.update(status='PASS', binary_sha256=sha(driver), ldd=capture(['ldd', str(driver)], env=env))
    write_json(out / 'build.json', record)
    return driver


def scalar(log, key, kind=int):
    values = re.findall(r'^' + re.escape(key) + r'\s+(\S+)\s*$', log, re.M)
    require(len(values) == 1, 'Missing/duplicate native field ' + key)
    value = kind(values[0])
    require(not isinstance(value, float) or math.isfinite(value), 'Nonfinite native field ' + key)
    return value


def summarize(rows):
    result = []
    baseline = {(r['threads'], r['trial']): r for r in rows if r['lane'] == 'two_pass'}
    for threads, lane in sorted(set((r['threads'], r['lane']) for r in rows)):
        group = [r for r in rows if r['threads'] == threads and r['lane'] == lane]
        ratios = [baseline[threads, r['trial']]['cache_s'] / r['cache_s']
                  for r in group if (threads, r['trial']) in baseline]
        result.append(dict(threads=threads, lane=lane, n=len(group), paired_n=len(ratios),
            cache_median_s=statistics.median(r['cache_s'] for r in group),
            cache_min_s=min(r['cache_s'] for r in group), cache_max_s=max(r['cache_s'] for r in group),
            paired_cache_speedup=statistics.median(ratios) if ratios else None,
            paired_speedup_min=min(ratios) if ratios else None,
            paired_speedup_max=max(ratios) if ratios else None,
            hx_median_s=statistics.median(r['hx_s'] for r in group),
            hx_all_blocks_ge_0p2s=all(min(r['hx_blocks_s']) >= 0.2 for r in group),
            peak_rss_kib=max(r['peak_rss_kib'] for r in group),
            peak_cache_payload_bytes=max(r['peak_cache_payload_bytes'] for r in group)))
    return result


def write_tables(out, rows, audit):
    audit.update(completed=len(rows), passed=len(rows), summary=summarize(rows))
    write_json(out / 'audit.json', audit)
    for name, records in [('trials.csv', rows), ('summary.csv', audit['summary'])]:
        if records:
            with (out / name).open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=sorted(set().union(*(r.keys() for r in records))))
                writer.writeheader()
                writer.writerows(records)


def trial(driver, out, length, flips, threads, repetition, lane, args, env, expected, bounds, deadline):
    label = 'L{}-m{}-t{}-r{}-{}'.format(length, flips, threads, repetition, lane)
    work = out / label
    work.mkdir()
    print('START ' + label, flush=True)
    text = input_text(length, flips, args.blocks, args.reps)
    (work / 'input.txt').write_text(text)
    scratch_parent = Path(args.scratch or os.environ.get('ED2_CSR_SCRATCH_DIR') or
                          os.environ.get('TMPDIR') or '/tmp').resolve(strict=True)
    require(scratch_parent.is_dir(), 'Scratch parent is not a directory')
    free = shutil.disk_usage(str(scratch_parent)).free
    spool_upper = 20 * bounds['retained_records_upper']
    require(free >= spool_upper + 64 * 1024 * 1024, 'Insufficient scratch capacity for this model')
    # Each native invocation receives one new owned scratch directory.
    scratch = Path(tempfile.mkdtemp(prefix='ed2-csr-', dir=str(scratch_parent)))
    native_env = dict(env)
    for key in list(native_env):
        if key.startswith('ED2_'):
            native_env.pop(key)
    native_env.update(ED2_REPRESENTATIVE='lex', ED2_BASIS_ENGINE='stream',
        ED2_CACHE_COEFF_BOUND='1', ED2_CSR_COMPLEX_CACHE='1', ED2_CSR_RELEASE_PADDED_CACHE='1',
        ED2_CSR_DIRECT_BUILD='0' if lane == 'padded_pack' else '1',
        ED2_CSR_DIRECT_METHOD='spool' if lane == 'spool' else 'two_pass',
        ED2_CSR_DIRECT_BATCH_ROWS=str(args.batch_rows), OMP_NUM_THREADS=str(threads),
        OMP_THREAD_LIMIT=str(threads), OMP_DYNAMIC='FALSE', OMP_PLACES=args.omp_places,
        OMP_PROC_BIND='spread', OMP_WAIT_POLICY='PASSIVE', OPENBLAS_NUM_THREADS='1',
        MKL_NUM_THREADS='1', TMPDIR=str(scratch), FORT_TMPDIR=str(scratch))
    if Path('/usr/bin/time').is_file():
        command = ['/usr/bin/time', '-f', '%M', '-o', str(work / 'rss_kib.txt'), str(driver)]
        rss_method = 'GNU time %M, native child peak RSS in KiB'
    else:
        require(sys.platform.startswith('linux') and hasattr(os, 'wait4'),
                'Need /usr/bin/time or Linux os.wait4 for per-trial RSS')
        command = [sys.executable, str(Path(__file__).resolve()), '--measure-child',
                   str(work / 'rss_kib.txt'), str(driver)]
        rss_method = 'Linux wait4, child ru_maxrss KiB including possible Python pre-exec startup floor'
    record = dict(length=length, spin_flips=flips, sector='full_oh', threads=threads,
                  trial=repetition, lane=lane, host=socket.gethostname(), batch_rows=args.batch_rows,
                  rss_method=rss_method,
                  scratch_parent=str(scratch_parent), scratch_available_bytes=free,
                  scratch_filesystem=capture(['df', '-T', str(scratch_parent)]))
    write_json(work / 'command.json', dict(argv=command,
        environment={k:v for k,v in native_env.items() if k.startswith(('ED2_', 'OMP_', 'MKL_', 'OPENBLAS_')) or
                     k in ('TMPDIR', 'FORT_TMPDIR', 'LD_LIBRARY_PATH')}))
    try:
        with (work / 'input.txt').open('rb') as inp:
            record['wall_s'] = run_logged(command, work, work / 'stdout.log', native_env,
                                         deadline, stdin=inp, label=label)
        log = (work / 'stdout.log').read_text(errors='replace')
        require('ED2_CSR_COMPARE_NATIVE_PASS' in log, 'Native completion marker missing')
        record.update(raw_dimension=scalar(log, 'BENCH_RAW_DIMENSION'),
            dim=scalar(log, 'BENCH_DIMENSION'), records=scalar(log, 'BENCH_RECORDS'),
            max_raw_rank=scalar(log, 'BENCH_MAX_RAW_RANK'),
            actual_threads=scalar(log, 'BENCH_ACTUAL_THREADS'),
            basis_s=scalar(log, 'BENCH_BASIS_SECONDS', float),
            cache_s=scalar(log, 'BENCH_CACHE_SECONDS', float),
            analytic_error=scalar(log, 'BENCH_ANALYTIC_ERROR', float),
            hx_checksum=scalar(log, 'BENCH_HX_CHECKSUM', float),
            peak_rss_kib=int((work / 'rss_kib.txt').read_text().strip()))
        require(record['raw_dimension'] == expected['raw_dimension'] and
                record['dim'] == expected['full_oh_dimension'], 'Native dimension differs from exact Burnside count')
        require(record['actual_threads'] == threads, 'Actual OpenMP team differs from requested team')
        require(record['cache_s'] > 0 and record['basis_s'] >= 0, 'Invalid native construction timing')
        places = re.findall(r'^BENCH_THREAD_PLACES\s+([0-9 -]+)\s*$', log, re.M)
        require(len(places) == 1, 'Missing/duplicate OpenMP thread places')
        record['thread_places'] = [int(value) for value in places[0].split()]
        record['num_places'] = scalar(log, 'BENCH_NUM_PLACES')
        require(len(record['thread_places']) == threads and
                all(0 <= place < record['num_places'] for place in record['thread_places']),
                'Native OpenMP thread placement unavailable or invalid')
        if threads <= record['num_places']:
            require(len(set(record['thread_places'])) == threads, 'OpenMP spread placed threads on duplicate cores')
        require(1 <= record['max_raw_rank'] <= expected['raw_dimension'], 'Native representative rank out of range')
        if args.profile == 'ab':
            require(record['max_raw_rank'] > 2**31 - 1, 'AB did not exercise int64 retained raw ranks')
        require(bounds['retained_records_lower'] <= record['records'] <= bounds['retained_records_upper'],
                'Retained records outside proved model bounds')
        dim, entries = record['dim'], record['records']
        sizes = {'basis.bin': 16 * dim, 'csr.bin': 8 * (dim + 1) + 20 * entries, 'hx.bin': 32 * dim}
        for name, size in sizes.items():
            path = work / name
            require(path.stat().st_size == size, 'Native proof byte count differs: ' + name)
            record[name.split('.')[0] + '_sha256'] = sha(path)
        hx = re.findall(r'^BENCH_HX_BLOCK\s+(\d+)\s+(\S+)\s*$', log, re.M)
        require([int(i) for i,_ in hx] == list(range(1, args.blocks + 1)), 'Incomplete H*x blocks')
        record['hx_blocks_s'] = [float(value) for _,value in hx]
        require(all(math.isfinite(v) and v > 0 for v in record['hx_blocks_s']), 'Invalid H*x block timing')
        record['hx_s'] = statistics.median(record['hx_blocks_s']) / args.reps
        stage = 20 * (6 * flips + 1) * min(dim, args.batch_rows)
        csr_bytes = sizes['csr.bin']
        if lane == 'padded_pack':
            record['peak_cache_payload_bytes'] = csr_bytes + 20 * (6 * flips + 1) * dim
            require('csr-direct-build passes=' not in log, 'Padded comparator unexpectedly used direct construction')
        else:
            marker = re.search(r'csr-direct-build passes=(\d+), max_staging_bytes=(\d+), '
                               r'peak_cache_payload_upper_bytes=(\d+)', log)
            require(marker is not None, 'Missing native construction provenance')
            passes, native_stage, peak = map(int, marker.groups())
            require(passes == (1 if lane == 'spool' else 2) and native_stage == stage,
                    'Wrong construction method or staging bound')
            expected_peak = max(8 * (dim + 1) + 2 * stage, csr_bytes) if lane == 'spool' else csr_bytes + stage
            require(peak == expected_peak, 'Native cache payload differs from independently computed bound')
            require(scalar(log, 'ED2_CSR_DIRECT_ROWS_GENERATED') == dim * passes,
                    'Native physical row-generation count differs')
            require(scalar(log, 'ED2_CSR_DIRECT_SPOOL_BYTES') == (20 * entries if lane == 'spool' else 0),
                    'Native scratch byte count differs')
            record['peak_cache_payload_bytes'] = peak
            record['physical_passes'] = passes
            record['physical_rows_generated'] = dim * passes
        require(not list(scratch.iterdir()), 'Native scratch file remained after successful construction')
        record.update(status='PASS', spool_bytes=20 * entries if lane == 'spool' else 0)
        for name in sizes:
            (work / name).unlink()
        return record
    except BaseException as error:
        record.update(status='FAIL', error=str(error))
        raise
    finally:
        record['scratch_leftovers'] = sorted(p.name for p in scratch.iterdir())
        write_json(work / 'result.json', record)
        # Only the private directory created by this invocation is removed.
        shutil.rmtree(str(scratch))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=('smoke', 'ab'), default='smoke')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--source-root', type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument('--threads')
    parser.add_argument('--trials', type=int)
    parser.add_argument('--blocks', type=int, default=3)
    parser.add_argument('--reps', type=int)
    parser.add_argument('--batch-rows', type=int, default=4096)
    parser.add_argument('--omp-places', default='cores', help='OpenMP places (default cores); explicit lists help isolated test hosts')
    parser.add_argument('--scratch')
    parser.add_argument('--memory-gib', type=float)
    parser.add_argument('--cpu-limit', type=int)
    parser.add_argument('--budget-seconds', type=int)
    args = parser.parse_args()
    length, flips = (4, 3) if args.profile == 'smoke' else (8, 4)
    args.reps = args.reps if args.reps is not None else (20 if args.profile == 'smoke' else 400)
    args.trials = args.trials if args.trials is not None else (1 if args.profile == 'smoke' else 3)
    args.memory_gib = args.memory_gib if args.memory_gib is not None else (8 if args.profile == 'smoke' else 64)
    args.cpu_limit = args.cpu_limit if args.cpu_limit is not None else (4 if args.profile == 'smoke' else 96)
    args.budget_seconds = args.budget_seconds if args.budget_seconds is not None else (2400 if args.profile == 'smoke' else 39600)
    threads = [int(t) for t in (args.threads or ('1,4' if args.profile == 'smoke' else '1,8,32,96')).split(',')]
    require(threads and len(set(threads)) == len(threads) and all(1 <= t <= args.cpu_limit for t in threads),
            'Threads must be distinct positive values within --cpu-limit')
    require(args.reps > 0 and args.blocks > 0 and args.trials > 0 and args.budget_seconds > 0 and
            math.isfinite(args.memory_gib) and args.memory_gib > 0 and 1 <= args.batch_rows <= 65536,
            'Invalid benchmark limits')
    source = args.source_root.resolve(strict=True)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    deadline = start + args.budget_seconds
    audit = dict(status='RUNNING', planned=len(threads) * args.trials * len(LANES),
        completed=0, passed=0, summary=[], comparison='same executable and node; matched case/thread/trial',
        cache_baseline='two_pass', failure=None)
    status = dict(status='RUNNING', jobid=os.environ.get('PBS_JOBID'), profile=args.profile,
        python_version=sys.version, python_executable=sys.executable,
        started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    rows = []
    code = 1
    env = dict(os.environ)
    env.update(OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1')
    write_json(out / 'job-status.json', status)
    write_tables(out, rows, audit)
    try:
        runtime = dict(host=socket.gethostname(), platform=platform.platform(), python=sys.version,
            cpu_count=os.cpu_count(), affinity=sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else None,
            lscpu=capture(['lscpu']), profile=args.profile, threads=threads, trials=args.trials,
            blocks=args.blocks, reps=args.reps, batch_rows=args.batch_rows,
            omp_places=args.omp_places,
            memory_gib=args.memory_gib, cpu_limit=args.cpu_limit, budget_seconds=args.budget_seconds,
            note='H*x repeats one fixed complex vector; no Lanczos/solver performance claim')
        write_json(out / 'runtime.json', runtime)
        if runtime['affinity'] is not None:
            require(max(threads) <= len(runtime['affinity']), 'Requested threads exceed the allowed CPU affinity')
        preflight = load_preflight(source)
        expected = preflight.orbit_counts(length, flips)
        bounds = preflight.cache_bounds(length, flips, expected['full_oh_dimension'], 2, mnte=6 * flips)
        require(expected['native_fixed_sector_count_table_int64_fits'] and bounds['csr_rowptr_extent_int32_fits']
                and bounds['int64_terminal_pointer_provably_fits'], 'Case exceeds checked integer capacities')
        dim = expected['full_oh_dimension']
        stage = 20 * (6 * flips + 1) * min(dim, args.batch_rows)
        worst = max(bounds['csr_payload_bytes_upper'] + 20 * (6 * flips + 1) * dim,
                    bounds['csr_payload_bytes_upper'] + stage, 8 * (dim + 1) + 2 * stage)
        worst += bounds['rank_and_norm_payload_bytes'] + bounds['complex_vector_payload_bytes']
        require(worst <= 0.8 * args.memory_gib * 2**30, 'Analytical arrays exceed 80% of declared memory')
        write_json(out / 'preflight.json', dict(counts=expected, bounds=bounds,
            conservative_comparator_arrays_bytes=worst, note='Array payload excludes runtime and filesystem cache'))
        driver = build(source, out, env, deadline)
        fingerprints = None
        for repetition in range(1, args.trials + 1):
            order_threads = threads if repetition % 2 else list(reversed(threads))
            for t in order_threads:
                shift = (repetition - 1 + threads.index(t)) % len(LANES)
                order = LANES[shift:] + LANES[:shift]
                for lane in order:
                    row = trial(driver, out, length, flips, t, repetition, lane, args, env, expected, bounds, deadline)
                    current = tuple(row[k] for k in ('basis_sha256', 'csr_sha256', 'hx_sha256'))
                    if fingerprints is None:
                        fingerprints = current
                    if current != fingerprints:
                        row.update(status='FAIL', error='Full basis/CSR/H*x fingerprints differ across modes or threads',
                                   expected_fingerprints=list(fingerprints))
                        label = 'L{}-m{}-t{}-r{}-{}'.format(length, flips, t, repetition, lane)
                        write_json(out / label / 'result.json', row)
                        raise RuntimeError(row['error'])
                    rows.append(row)
                    write_tables(out, rows, audit)
                    print('PASS {} t={} trial={} cache_s={:.9g} ({}/{})'.format(lane, t, repetition,
                        row['cache_s'], len(rows), audit['planned']), flush=True)
        require(len(rows) == audit['planned'], 'Incomplete comparison matrix')
        audit['status'] = status['status'] = 'PASS'
        code = 0
        print('ED2_CSR_COMPARE_PASS {}'.format(len(rows)), flush=True)
    except BaseException as error:
        audit.update(status='FAIL', failure=str(error))
        status.update(status='FAIL', error=str(error))
        print('ED2_CSR_COMPARE_FAIL: ' + str(error), file=sys.stderr, flush=True)
    finally:
        status.update(runner_returncode=code, audit_status=audit['status'], wall_seconds=time.monotonic() - start,
            ended_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
        write_tables(out, rows, audit)
        write_json(out / 'job-status.json', status)
        archive = Path(str(out) + '.tar.gz')
        with tarfile.open(str(archive), 'w:gz') as tar:
            for path in sorted(out.rglob('*')):
                relative = path.relative_to(out)
                retained_source = relative.parts[:2] in (('build', 'source'), ('build', 'harness'))
                if path.is_file() and ('build' not in relative.parts or retained_source) and path.suffix != '.bin':
                    tar.add(str(path), arcname=str(Path(out.name) / path.relative_to(out)), recursive=False)
        print('EVIDENCE ' + str(archive), flush=True)
    return code


if __name__ == '__main__':
    if len(sys.argv) >= 4 and sys.argv[1] == '--measure-child':
        sys.exit(measure_child(sys.argv[2], sys.argv[3:]))
    sys.exit(main())
