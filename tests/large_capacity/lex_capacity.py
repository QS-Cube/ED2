#!/usr/bin/env python3
"""Generic lex-capacity qualification plus cubic test fixtures (Python 3.6+).

Required contract: independent small generic gates and every requested cubic
basis. Optional cache/Hx extensions are measured separately; no eigensolver is
run. Production code contains no particle-count or cubic special case.
"""
from __future__ import print_function
import argparse
import csv
import hashlib
import importlib.util
import itertools
import json
import math
import os
from pathlib import Path
import platform
import re
import resource
import shlex
import shutil
import signal
import socket
import statistics
import subprocess
import sys
import time

from capacity_run import (archive, cgroup_memory, dump, memory_available, sha,
                          stop_group, text_command, utc)
from run_csr_compare import comb, load_preflight

ROOT = Path(__file__).resolve().parents[2]
GIB = 1 << 30
PROFILES = {'smoke': (3, 4), 'node384': (16, 18, 20, 24, 28, 32)}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(command, work, log, env, deadline, label, memory_bytes=None, stdin=None):
    """One serial child, group deadline, exact Linux child RSS, live phase log."""
    started = time.monotonic()
    if started>=deadline:raise TimeoutError('No time remains before '+label)
    next_report = started + 30
    rss = 0
    position = 0
    def limit_child():
        if memory_bytes is not None:
            resource.setrlimit(resource.RLIMIT_AS, (memory_bytes, memory_bytes))
    print('START ' + label, flush=True)
    input_stream = stdin.open('rb') if stdin is not None else None
    timed_out = False
    with log.open('wb') as output:
        proc = subprocess.Popen(command, cwd=str(work), env=env, stdin=input_stream,
            stdout=output, stderr=subprocess.STDOUT, start_new_session=True,
            preexec_fn=limit_child if memory_bytes is not None else None)
        try:
            while True:
                try:
                    waited, status, usage = os.wait4(proc.pid, os.WNOHANG)
                except InterruptedError:
                    continue
                try:
                    with log.open('r', encoding='utf-8', errors='replace') as progress:
                        progress.seek(position)
                        for line in progress:
                            if line.startswith(('LEX_CAPACITY_PHASE ', 'LEX_CAPACITY_BASIS_PASS',
                                'LEX_CAPACITY_CACHE_PASS', 'LEX_CAPACITY_HX_BLOCK ', 'ED2_LEX_CERTIFICATE ',
                                'itr, ene, conv:', 'LEX_CAPACITY_SOLVER_PASS', 'LEX_CAPACITY_HX_PASS')):
                                print('PROGRESS {} {}'.format(label, line.rstrip()), flush=True)
                        position = progress.tell()
                except OSError:
                    pass
                if waited:
                    proc.returncode = os.WEXITSTATUS(status) if os.WIFEXITED(status) else -os.WTERMSIG(status)
                    rss = max(rss, int(usage.ru_maxrss))
                    break
                now = time.monotonic()
                if now >= deadline:
                    timed_out = True
                    stop_group(proc)
                    break
                try:
                    status_text = Path('/proc/{}/status'.format(proc.pid)).read_text()
                    for match in re.finditer(r'^Vm(?:HWM|RSS):\s+(\d+)\s+kB$', status_text, re.M):
                        rss = max(rss, int(match.group(1)))
                except OSError:
                    pass
                if now >= next_report:
                    print('RUNNING {} elapsed={:.0f}s remaining_budget={:.0f}s rss_kib={}'.format(
                        label, now-started, max(0, deadline-now), rss), flush=True)
                    next_report = now + 30
                time.sleep(min(0.05 if now-started < 1 else 0.25, max(0.001, deadline-now)))
        except BaseException:
            stop_group(proc)
            raise
        finally:
            if input_stream is not None:
                input_stream.close()
    record = dict(command=command, returncode=proc.returncode, wall_seconds=time.monotonic()-started,
                  peak_rss_kib=rss, timeout=timed_out,
                  rss_note='Linux child wait4 ru_maxrss; deadline-killed child uses sampled peak', log=log.name)
    log.with_suffix('.rss_kib.txt').write_text(str(rss)+'\n')
    return record


def build(out, env, deadline, scale=False):
    build_dir = out/'build'; build_dir.mkdir()
    snapshot = out/'source_snapshot'; snapshot.mkdir()
    modules = ['ed2_kinds', 'blas_lapack_interfaces', 'input_param', 'lex_symmetry',
               'state_lists', 'ham2vec', 'lanczos', 'eigen_solver']
    paths = ['source/'+name+'.f90' for name in modules]
    paths += ['tests/large_capacity/'+name for name in [
        'lex_capacity_driver.f90', 'lex_capacity.py', 'lex_capacity_pbs.py',
        'lex_capacity.pbs', 'lex_capacity_submit.sh', 'lex_capacity_status.sh',
        'lex_capacity_test.py', 'capacity_run.py', 'capacity_plan.py', 'preflight.py',
        'run_csr_compare.py', 'capacity_pbs.py']]
    # Keep the historical scaleup metadata scoped to that frozen experiment.
    # Snapshot names match the PRESTO 31702 runner; repository paths identify
    # where those unchanged historical bytes are stored now.
    origins = {}
    if scale:
        origins = {
            'SOURCE_MANIFEST.json': 'tests/large_capacity/lex_scale_data/SOURCE_MANIFEST.json',
            'validation/presto-31700-reference.json': 'tests/large_capacity/lex_scale_data/presto-31700-reference.json',
            'validation/planned-capacity.json': 'tests/large_capacity/lex_scale_data/planned-capacity.json',
        }
        # Retain both names so the snapshot remains independently runnable
        # with this helper, as well as readable by the historical runner.
        paths += list(origins) + list(origins.values())
        paths += ['tests/large_capacity/lex_scale.py',
                  'tests/large_capacity/lex_scale_driver.f90',
                  'tests/large_capacity/lex_scale_test.py']
    paths += ['tests/lex_basis/basis_driver.f90', 'tests/lex_basis/validate_v4.py',
              'tests/cpc_blas_lapack_contract_driver.f90']
    hashes = {}
    for name in paths:
        target = snapshot/name; target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(str(ROOT/origins.get(name, name)), str(target)); hashes[name] = sha(target)
    fc = shlex.split(os.environ.get('ED2_FC', 'gfortran'))
    flags = shlex.split(os.environ.get('ED2_FCFLAGS', '-O2 -fopenmp'))
    ldflags = shlex.split(os.environ.get('ED2_LDFLAGS', ''))
    libs = shlex.split(os.environ.get('ED2_LIBS', '-llapack -lblas'))
    if os.environ.get('BLASDIR'):
        directory = str(Path(os.environ['BLASDIR']).resolve(strict=True))
        ldflags = ['-L'+directory, '-Wl,-rpath,'+directory] + ldflags
        env['LD_LIBRARY_PATH'] = directory + (':'+env['LD_LIBRARY_PATH'] if env.get('LD_LIBRARY_PATH') else '')
    require(fc, 'Empty compiler command')
    objects = [str(build_dir/(name+'.o')) for name in modules]
    commands = [fc+flags+['-c']+[str(snapshot/('source/'+name+'.f90')) for name in modules]]
    binaries = {}
    for name, source in [('large', 'tests/large_capacity/lex_scale_driver.f90' if scale else 'tests/large_capacity/lex_capacity_driver.f90'),
                         ('small', 'tests/lex_basis/basis_driver.f90'),
                         ('blas', 'tests/cpc_blas_lapack_contract_driver.f90')]:
        binaries[name] = build_dir/('lex_'+name)
        commands.append(fc+flags+['-I', str(build_dir), '-o', str(binaries[name])]+objects+
                        [str(snapshot/source)]+ldflags+libs)
    record = dict(source_sha256=hashes, compiler=text_command(fc+['--version']), commands=commands,
                  git_head=text_command(['git','rev-parse','HEAD'],ROOT),
                  git_status=text_command(['git','status','--porcelain'],ROOT))
    if scale:
        record['source_origin_paths'] = origins
    dump(out/'build.json',record)
    for number, command in enumerate(commands):
        result = run(command, build_dir, out/('build-{}.log'.format(number)), env, deadline,
                     'build-{}'.format(number))
        if result['timeout']:raise TimeoutError('Build deadline expired: '+result['log'])
        require(result['returncode']==0, 'Build failed: '+result['log'])
    record['binary_sha256']={name:sha(path) for name,path in binaries.items()}
    record['ldd']=text_command(['ldd',str(binaries['large'])])
    dump(out/'build.json',record)
    binaries['snapshot']=snapshot
    return binaries


def generic_gates(binaries, out, env, deadline, cap):
    env=dict(env,OMP_NUM_THREADS=str(min(4,int(env['OMP_NUM_THREADS']))),
             OMP_THREAD_LIMIT=str(min(4,int(env['OMP_THREAD_LIMIT']))))
    oracle = load_module('lex_capacity_generic_oracle',binaries['snapshot']/'tests/lex_basis/validate_v4.py')
    wanted = ['mixed_nontransitive_fixed', 'spin1_chain6', 'zero_capacity_phase',
              'unequal_orbits', 'S4_relabelled', 'colex_anchor_counterexample']
    fixtures = [case for case in oracle.cases() if case['name'] in wanted]
    require(len(fixtures)==len(wanted), 'Generic fixture selection changed')
    rows=[]
    for case in fixtures:
        states=oracle.bounded_states(case); proof=oracle.WordOracle(case)
        for convention in ('colex','lex'):
            default_fingerprints=None
            for limits in ('default','explicit'):
                label=case['name']+'-'+convention+'-'+limits
                work=out/'generic'/label; work.mkdir(parents=True)
                input_path=work/'input.txt'; input_path.write_text(oracle.basis_input(case))
                case_env=dict(env,ED2_REPRESENTATIVE=convention,ED2_BASIS_BUILD='two_pass',
                              ED2_MEMORY_LIMIT_BYTES=str(min(cap,512*(1<<20))))
                if limits=='explicit':
                    case_env.update(ED2_LEX_MAX_WORDS='400000',ED2_LEX_MAX_STABILIZER='8192',
                                    ED2_LEX_MAX_TABLE_BYTES=str(512*(1<<20)))
                record=run([str(binaries['small'])],work,work/'stdout.log',case_env,deadline,label,
                           memory_bytes=min(GIB,cap),stdin=input_path)
                if record['timeout']:raise TimeoutError('Generic gate deadline expired: '+label)
                require(record['returncode']==0, 'Generic gate failed: '+label)
                checked=oracle.check_basis(work,case,states,proof,convention)
                if default_fingerprints is None:default_fingerprints=checked['fingerprints']
                else:require(checked['fingerprints']==default_fingerprints,'Explicit limits changed exact basis/phase bytes')
                record.update(case=label,status='PASS',**checked); rows.append(record)
    # Full independent product-spin matrix for a mixed-spin, nontransitive
    # problem with a genuinely complex character. No cubic assumption here.
    case,one,two=next(item for item in oracle.physics_cases() if item[0]['name']=='mixed6_complex_cutoff')
    states=oracle.bounded_states(case); proof=oracle.WordOracle(case)
    dimension=sum(bool(proof.inspect(state,'lex')['ro']) for state in states)
    work=out/'generic'/'mixed-physical-matrix'; work.mkdir()
    input_path=work/'input.txt'
    input_path.write_text(oracle.basis_input(case,dict(one=one,two=two,dimension=dimension),'csr'))
    case_env=dict(env,ED2_REPRESENTATIVE='lex',ED2_BASIS_BUILD='two_pass',ED2_CSR_COMPLEX_CACHE='1',
                  ED2_CSR_RELEASE_PADDED_CACHE='1',ED2_LEX_MAX_WORDS='400000',
                  ED2_LEX_MAX_TABLE_BYTES=str(512*(1<<20)),ED2_MEMORY_LIMIT_BYTES=str(min(cap,512*(1<<20))))
    record=run([str(binaries['small'])],work,work/'stdout.log',case_env,deadline,'mixed-physical-matrix',min(GIB,cap),input_path)
    if record['timeout']:raise TimeoutError('Mixed physical matrix deadline expired')
    require(record['returncode']==0, 'Mixed physical matrix failed')
    checked=oracle.check_basis(work,case,states,proof,'lex')
    columns=oracle.projected_columns(proof,states,[rank for rank,weight in oracle.read_basis(work)])
    expected=oracle.project(oracle.raw_hamiltonian(case,states,one,two),columns)
    maximum=check_physical_matrix(work/'hamiltonian.dat',expected)
    require(maximum<3e-11,'Independent mixed physical matrix mismatch')
    record.update(case='mixed-physical-matrix',status='PASS',matrix_max_error=maximum,**checked)
    rows.append(record)
    dump(out/'generic-gates.json',dict(status='PASS',executions=len(rows),rows=rows))
    return dict(status='PASS',executions=len(rows),scope='Exhaustive ordered-word rank, weight, phase and mixed physical matrix oracle')



def check_physical_matrix(path, expected):
    dimension=len(expected);seen=set();maximum=0.0
    for line in path.read_text().splitlines():
        fields=line.split();require(len(fields)==6,'Physical matrix row must have six fields')
        i,j=map(int,fields[:2]);values=list(map(float,fields[2:]))
        require(1<=i<=dimension and 1<=j<=dimension,'Physical matrix index out of range')
        require((i,j) not in seen,'Duplicate physical matrix entry');seen.add((i,j))
        require(all(math.isfinite(value) for value in values),'Nonfinite physical matrix entry')
        maximum=max(maximum,abs(complex(*values[:2])-expected[i-1][j-1]),
                    abs(complex(*values[2:])-expected[i-1][j-1]))
    require(len(seen)==dimension*dimension,'Incomplete physical matrix evidence')
    return maximum

def cubic_count(length, preflight):
    """Burnside's formula for three-subsets; integer affine congruences only."""
    n=length**3; total=0
    for orientation in preflight.orientations():
        constraints=preflight.fixed_point_constraints(length,orientation,3)
        for translation in itertools.product(range(length),repeat=3):
            f1,f2,f3=[preflight.fixed_points(item,translation) for item in constraints]
            require((f2-f1)%2==0 and (f3-f1)%3==0,'Invalid cycle counts')
            total += comb(f1,3)+f1*((f2-f1)//2)+(f3-f1)//3
    require(total%(48*n)==0,'Burnside count not integral')
    return dict(length=length,sites=n,spin_flips=3,raw_dimension=comb(n,3),
                full_oh_dimension=total//(48*n),group_order=48*n,
                burnside_sum=total,oracle='Integer affine fixed-point congruences and three-subset cycle formula')


def unrank_three(rank, sites):
    left=rank-1; answer=[]; upper=sites-1
    for k in (3,2,1):
        lo=k-1; hi=upper
        while lo<hi:
            mid=(lo+hi+1)//2
            if comb(mid,k)<=left: lo=mid
            else: hi=mid-1
        answer.append(lo+1);left-=comb(lo,k);upper=lo-1
    require(left==0,'Invalid raw rank')
    return tuple(reversed(answer))


def sample_oracle(length, state):
    """Independent cubic test oracle. Full stabilizer counted by anchored translations.

    Any group image equal to a state containing site 1 sends an occupied site
    to site 1. Thus 48 signed orientations times the occupied anchors exhaust
    the candidates without forming N-by-N native permutation tables.
    """
    xyz=[((s-1)%length,((s-1)//length)%length,(s-1)//(length*length)) for s in state]
    best=None; stabilizer=0
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((-1,1),repeat=3):
            rotated=[tuple(signs[j]*p[perm[j]] for j in range(3)) for p in xyz]
            for anchor in rotated:
                image=tuple(sorted(1+(p[0]-anchor[0])%length+length*((p[1]-anchor[1])%length+
                    length*((p[2]-anchor[2])%length)) for p in rotated))
                if best is None or image<best: best=image
                if image==state: stabilizer+=1
    return best,stabilizer


def check_samples(work, count):
    rows=[]
    for line in (work/'samples.txt').read_text().splitlines():
        ordinal,rank,weight=line.split(); ordinal=int(ordinal);rank=int(rank);weight=float(weight)
        require(1<=ordinal<=count['full_oh_dimension'] and 1<=rank<=count['raw_dimension'],'Sample out of range')
        state=unrank_three(rank,count['sites']);best,stabilizer=sample_oracle(count['length'],state)
        require(state==best and stabilizer>0,'Independent sample is not lex representative')
        expected=math.sqrt(count['group_order']*stabilizer)
        require(abs(weight-expected)<=3e-12*max(1.0,expected),'Independent sample weight mismatch')
        rows.append(dict(ordinal=ordinal,rank=rank,state=state,stabilizer=stabilizer,weight=weight))
    require(len(rows)==33,'Missing samples')
    return rows


def cubic_input(length, oracle):
    generators,periods=oracle.cubic(length)
    return '\n'.join(['{} 3'.format(length)]+[' '.join(map(str,g)) for g in generators])+'\n'


def scalar(text,key,kind=int):
    found=re.findall(r'^'+re.escape(key)+r'\s+(\S+)\s*$',text,re.M)
    require(len(found)==1,'Missing/duplicate field '+key)
    answer=kind(found[0]);require(not isinstance(answer,float) or math.isfinite(answer),'Nonfinite '+key)
    return answer


def planning(count, payload):
    n=count['sites'];d=count['full_oh_dimension'];words=count['group_order']
    table_cap=max(268435456,16*n*(n+1)+64*(1<<20))
    # This is a conservative allowance, not an exact RSS/table prediction.
    # Includes the requested table cap, rank DP, generator arrays, basis,
    # phased cache overlap, model input, and benchmark vectors.
    extra=128*(1<<20)+512*n+16*words
    basis=table_cap+extra+16*d
    hx=table_cap+extra+16*d+20*19*d+(8*(d+1)+20*19*d)+32*d
    return dict(max_words=max(200000,words),max_stabilizer=4096,max_table_bytes=table_cap,
                basis_allowance_bytes=basis,hx_allowance_bytes=hx,payload_cap_bytes=payload,
                basis_fits=basis<=payload,hx_fits=hx<=payload,
                note='Conservative harness allowance; native guards account actual simultaneous modeled arrays')


def headroom_ok(required):
    available=memory_available();cgroup=cgroup_memory();head=cgroup['headroom_bytes']
    return (available is None or available>=required) and (head is None or head>=required),dict(
        memory_available_bytes=available,cgroup_headroom_bytes=head,required_bytes=required)


def completed_case(binaries,out,env,count,plan,stage,deadline,memory_bytes,threads,expected_basis_sha256=None):
    length=count['length'];label='L{}-m3-{}'.format(length,stage)
    work=out/label;work.mkdir()
    oracle=load_module('lex_capacity_fixture_input',binaries['snapshot']/'tests/lex_basis/validate_v4.py')
    input_path=work/'input.txt';input_path.write_text(cubic_input(length,oracle))
    case_env=dict(env,ED2_REPRESENTATIVE='lex',ED2_BASIS_BUILD='two_pass',
                  ED2_LEX_MAX_WORDS=str(plan['max_words']),ED2_LEX_MAX_STABILIZER=str(plan['max_stabilizer']),
                  ED2_LEX_MAX_TABLE_BYTES=str(plan['max_table_bytes']),
                  ED2_MEMORY_LIMIT_BYTES=str(plan['payload_cap_bytes']),
                  ED2_CSR_COMPLEX_CACHE='1',ED2_CSR_RELEASE_PADDED_CACHE='1',ED2_CSR_DIRECT_BUILD='0',
                  ED2_CACHE_COEFF_BOUND='0',ED2_CSR_PARALLEL_PACK='1')
    dump(work/'case.json',dict(case=count,plan=plan,stage=stage,environment={k:v for k,v in case_env.items() if k.startswith('ED2_')}))
    record=run([str(binaries['large']),stage],work,work/'stdout.log',case_env,deadline,label,memory_bytes,input_path)
    record.update(length=length,stage=stage,case=label,solver_status='NOT_RUN')
    try:
        text=(work/'stdout.log').read_text(encoding='utf-8',errors='replace')
        if record['timeout']:
            record.update(status='PARTIAL',reason='Per-case or total time allowance expired',
                native_basis_completed='LEX_CAPACITY_BASIS_PASS' in text,
                native_cache_completed='LEX_CAPACITY_CACHE_PASS' in text)
            # Keep small logs/samples after partial work; never archive bulk data.
            for name in ('basis.bin','hx.bin'):
                path=work/name
                if path.exists():path.unlink()
            dump(work/'result.json',record)
            return record
        require(record['returncode']==0 and 'ED2_LEX_CAPACITY_NATIVE_PASS' in text,'Native fixture failed: '+label)
        require(scalar(text,'LEX_CAPACITY_RAW_DIMENSION')==count['raw_dimension'],'Raw dimension mismatch')
        require(scalar(text,'LEX_CAPACITY_DIMENSION')==count['full_oh_dimension'],'Burnside reduced dimension mismatch')
        require(scalar(text,'LEX_CAPACITY_ACTUAL_THREADS')==threads,'Requested OpenMP team not realized')
        samples=check_samples(work,count)
        dump(work/'sample-oracle.json',dict(status='PASS',samples=samples))
        record.update(status='PASS',dimension=count['full_oh_dimension'],raw_dimension=count['raw_dimension'],
            table_bytes=scalar(text,'LEX_CAPACITY_TABLE_BYTES'),peak_table_bytes=scalar(text,'LEX_CAPACITY_PEAK_TABLE_BYTES'),
            setup_seconds=scalar(text,'LEX_CAPACITY_SETUP_SECONDS',float),
            basis_seconds=scalar(text,'LEX_CAPACITY_BASIS_SECONDS',float),
            driver_seconds=scalar(text,'LEX_CAPACITY_DRIVER_SECONDS',float),sample_checks=len(samples))
        record['basis_enumeration_seconds']=max(0.0,record['basis_seconds']-record['setup_seconds'])
        record['proof_sha256']={}
        for name,expected in [('basis.bin',16*count['full_oh_dimension']),('hx.bin',32*count['full_oh_dimension'])]:
            path=work/name
            if stage=='basis' and name=='hx.bin':continue
            require(path.stat().st_size==expected,'Native proof extent mismatch: '+name)
            record['proof_sha256'][name]=sha(path);path.unlink()
        if expected_basis_sha256 is not None:
            require(record['proof_sha256']['basis.bin']==expected_basis_sha256,'Repeated basis fingerprint differs')
        if stage=='hx':
            record['cache_seconds']=scalar(text,'LEX_CAPACITY_CACHE_SECONDS',float)
            record['records']=scalar(text,'LEX_CAPACITY_RECORDS')
            record['analytic_relative_residual']=scalar(text,'LEX_CAPACITY_ANALYTIC_REL_RESIDUAL',float)
            require(record['analytic_relative_residual']<=1e-11,'Uniform-state relative residual too large')
            blocks=re.findall(r'^LEX_CAPACITY_HX_BLOCK (\d+)\s+(\d+)\s+(\S+)$',text,re.M)
            require([int(row[0]) for row in blocks]==[1,2,3],'Incomplete Hx blocks')
            record['hx_blocks']=[dict(block=int(b),repetitions=int(r),seconds=float(s)) for b,r,s in blocks]
            require(all(row['repetitions']>0 and math.isfinite(row['seconds']) and row['seconds']>0 for row in record['hx_blocks']),
                    'Invalid Hx block time')
            record['hx_seconds']=statistics.median(row['seconds']/row['repetitions'] for row in record['hx_blocks'])
            record['hx_all_blocks_ge_0p2s']=all(row['seconds']>=0.2 for row in record['hx_blocks'])
        dump(work/'result.json',record)
        print('PASS {} dim={} setup_s={:.6g} basis_s={:.6g}'.format(label,record['dimension'],
              record['setup_seconds'],record['basis_seconds']),flush=True)
        return record
    except Exception as exc:
        record.update(status='FAIL',reason='{}: {}'.format(type(exc).__name__,exc))
        dump(work/'result.json',record)
        return record


def summary(out, rows):
    fields=['length','stage','status','dimension','raw_dimension','setup_seconds','basis_enumeration_seconds',
            'basis_seconds','cache_seconds','hx_seconds','driver_seconds','wall_seconds','peak_rss_kib',
            'table_bytes','peak_table_bytes','analytic_relative_residual','hx_all_blocks_ge_0p2s','reason','solver_status']
    with (out/'summary.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile',choices=tuple(PROFILES),default='smoke')
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--memory-gib',type=int,default=8)
    parser.add_argument('--cpu-limit',type=int,default=4)
    parser.add_argument('--budget-seconds',type=int,default=2400)
    args=parser.parse_args()
    if args.memory_gib<1 or args.cpu_limit<1 or args.budget_seconds<30:parser.error('Positive resources and >=30s required')
    out=args.out.resolve();out.mkdir(parents=True,exist_ok=False)
    started=time.monotonic();deadline=started+args.budget_seconds
    status=dict(status='RUNNING',profile=args.profile,started_utc=utc(),jobid=os.environ.get('PBS_JOBID'),runner_returncode=None)
    audit=dict(status='RUNNING',required_basis_lengths=list(PROFILES[args.profile]),generic_gates=None,
               rows=[],optional_hx_lengths=list(PROFILES[args.profile]),solver_status='NOT_RUN',
               contract='PASS requires small independent generic gates plus every required large basis; optional Hx has separate coverage')
    dump(out/'job-status.json',status);dump(out/'audit.json',audit)
    def interrupted(signum,frame):raise InterruptedError('Signal {}'.format(signum))
    signal.signal(signal.SIGTERM,interrupted);signal.signal(signal.SIGINT,interrupted)
    code=1
    try:
        declared=args.memory_gib*GIB;cgroup=cgroup_memory();effective=declared
        if cgroup['limit_bytes'] is not None:effective=min(effective,cgroup['limit_bytes'])
        usable=max(0,effective*75//100-min(GIB,effective//8))
        if cgroup['headroom_bytes'] is not None:usable=min(usable,max(0,cgroup['headroom_bytes']*75//100-min(GIB,effective//8)))
        affinity=sorted(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else None
        threads=min(args.cpu_limit,len(affinity)) if affinity is not None else args.cpu_limit
        env={k:v for k,v in os.environ.items() if not k.startswith('ED2_')}
        env.update(OMP_NUM_THREADS=str(threads),OMP_THREAD_LIMIT=str(threads),OMP_DYNAMIC='FALSE',
                   OMP_PLACES='cores',OMP_PROC_BIND='spread',OMP_STACKSIZE='2M',
                   OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',GFORTRAN_UNBUFFERED_ALL='y')
        dump(out/'runtime.json',dict(host=socket.gethostname(),platform=platform.platform(),python=sys.version,
            python_executable=sys.executable,affinity=affinity,threads=threads,declared_memory_bytes=declared,
            effective_memory_bytes=effective,payload_cap_bytes=usable,cgroup=cgroup,
            memory_available_bytes=memory_available(),lscpu=text_command(['lscpu']),environment=env_subset(env)))
        binaries=build(out,env,deadline)
        contract=run([str(binaries['blas'])],out,out/'blas-contract.log',env,deadline,'LP64-contract',min(GIB,effective))
        if contract['timeout']:raise TimeoutError('LP64 contract deadline expired')
        require(contract['returncode']==0,'LP64 contract failed')
        audit['blas_contract']='PASS'
        audit['generic_gates']=generic_gates(binaries,out,env,deadline,usable)
        dump(out/'audit.json',audit)
        preflight=load_preflight(binaries['snapshot'])
        counts=[]
        for length in PROFILES[args.profile]:
            if time.monotonic()>=deadline:raise InterruptedError('Budget exhausted during preflight')
            print('PREFLIGHT Burnside L={}'.format(length),flush=True)
            counts.append(cubic_count(length,preflight))
        plans=[planning(count,usable) for count in counts]
        dump(out/'preflight.json',dict(counts=counts,plans=plans,fixture_only=True))
        previous=None;blocked=None
        for count,plan in zip(counts,plans):
            remaining=deadline-time.monotonic()-60
            predicted=30.0 if previous is None else max(1,previous['basis_seconds'])*(count['sites']/float(previous['sites']))**2
            ok,head=headroom_ok(plan['basis_allowance_bytes']+min(GIB,effective//8))
            if blocked or not plan['basis_fits'] or not ok or remaining<max(60,2*predicted):
                reason=blocked or ('Memory allowance/headroom cannot accommodate this basis' if not plan['basis_fits'] or not ok
                                   else 'Measured basis scaling predicts insufficient remaining time')
                row=dict(length=count['length'],stage='basis',status='SKIPPED',reason=reason,headroom=head,solver_status='NOT_RUN')
                blocked=reason
            else:
                case_deadline=min(deadline-60,time.monotonic()+max(300,4*predicted+60))
                row=completed_case(binaries,out,env,count,plan,'basis',case_deadline,effective,threads)
                if row['status']=='PASS':previous=dict(row,sites=count['sites'])
                else:blocked=row.get('reason','Basis incomplete')
            audit['rows'].append(row);summary(out,audit['rows']);dump(out/'audit.json',audit)
            if row['status']=='FAIL':raise RuntimeError(row.get('reason','Native case failed'))
        passed_basis={r['length']:r for r in audit['rows'] if r['stage']=='basis' and r['status']=='PASS'}
        previous_hx=None;blocked=None
        for count,plan in zip(counts,plans):
            length=count['length'];remaining=deadline-time.monotonic()-60
            basis=passed_basis.get(length)
            predicted=(max(30,basis['basis_seconds']*8) if basis else 1e99)
            if previous_hx is not None:
                # Generic row construction still scans all 3*N model bonds.
                predicted=basis['basis_seconds']+max(1,previous_hx['cache_seconds'])*(
                    count['sites']*count['full_oh_dimension']/float(previous_hx['sites']*previous_hx['dimension']))+10 if basis else 1e99
            ok,head=headroom_ok(plan['hx_allowance_bytes']+min(GIB,effective//8))
            if blocked or basis is None or not plan['hx_fits'] or not ok or remaining<max(120,2*predicted):
                reason=blocked or ('Required basis was not completed' if basis is None else
                    'Memory allowance/headroom cannot accommodate cache/Hx' if not plan['hx_fits'] or not ok else
                    'Measured basis/cache scaling predicts insufficient remaining time')
                row=dict(length=length,stage='hx',status='SKIPPED',reason=reason,headroom=head,solver_status='NOT_RUN')
                blocked=reason
            else:
                case_deadline=min(deadline-60,time.monotonic()+max(300,4*predicted+60))
                row=completed_case(binaries,out,env,count,plan,'hx',case_deadline,effective,threads,
                    expected_basis_sha256=basis['proof_sha256']['basis.bin'])
                if row['status']=='PASS':
                    previous_hx=dict(row,sites=count['sites'])
                else:blocked=row.get('reason','Optional Hx incomplete')
            audit['rows'].append(row);summary(out,audit['rows']);dump(out/'audit.json',audit)
            if row['status']=='FAIL':raise RuntimeError(row.get('reason','Native case failed'))
        audit['basis_completed_lengths']=sorted(passed_basis)
        audit['hx_completed_lengths']=[r['length'] for r in audit['rows'] if r['stage']=='hx' and r['status']=='PASS']
        required_pass=len(passed_basis)==len(counts)
        audit['status']='PASS' if required_pass else 'PARTIAL';code=0 if required_pass else 2
        audit['qualification_tier']='generic_gates_and_requested_lex_bases' if required_pass else 'partial_requested_lex_bases'
    except (TimeoutError,InterruptedError) as exc:
        code=2;audit.update(status='INCOMPLETE',failure=str(exc))
    except Exception as exc:
        code=1
        audit.update(status='FAIL',failure='{}: {}'.format(type(exc).__name__,exc))
    finally:
        status.update(status=audit['status'],ended_utc=utc(),wall_seconds=time.monotonic()-started,
                      runner_returncode=code,audit_status=audit['status'])
        dump(out/'audit.json',audit);dump(out/'job-status.json',status);summary(out,audit['rows'])
        # Bulk proofs may remain after an unexpected failure. Hash complete files
        # only on success; delete the temporary bulk files to keep failure evidence bounded.
        for path in out.glob('L*-m3-*/*.bin'):path.unlink()
        try:
            evidence=archive(out);print('EVIDENCE '+str(evidence),flush=True)
        except Exception as exc:
            code=1;status.update(status='FAIL',audit_status='FAIL',runner_returncode=1,archive_error=str(exc));audit.update(status='FAIL',archive_error=str(exc))
            dump(out/'audit.json',audit);dump(out/'job-status.json',status)
        print('ED2_LEX_CAPACITY_{}'.format(audit['status']),flush=True)
    return code


def env_subset(env):
    return {k:v for k,v in env.items() if k.startswith(('ED2_','OMP_','OPENBLAS_','MKL_','GFORTRAN_'))}


if __name__=='__main__':
    sys.exit(main())
