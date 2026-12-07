#!/usr/bin/env python3
"""Bounded PRESTO capacity qualification, serial children / OpenMP kernels.

Python 3.6 and standard library. No PBS submission occurs here. Small native
boundary checks and physical synthetic CSR ladders are deliberately separate.
"""
from __future__ import print_function
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import resource
import shlex
import shutil
import signal
import socket
import subprocess
import sys
import tarfile
import time

from capacity_plan import GIB, INT32_MAX, INT64_MAX, plan

ROOT = Path(__file__).resolve().parents[2]


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def dump(path, value):
    pending = path.with_name(path.name + '.tmp')
    pending.write_text(json.dumps(value, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    os.replace(str(pending), str(path))


def sha(path):
    value = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            value.update(block)
    return value.hexdigest()


def text_command(command, cwd=None):
    try:
        result = subprocess.run(command, cwd=str(cwd) if cwd else None,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            universal_newlines=True)
        return dict(command=command, returncode=result.returncode, output=result.stdout)
    except (OSError, subprocess.TimeoutExpired) as exc:
        return dict(command=command, error=str(exc))


def memory_available():
    try:
        text = Path('/proc/meminfo').read_text()
        found = re.search(r'^MemAvailable:\s+(\d+)\s+kB$', text, re.MULTILINE)
        return int(found.group(1)) * 1024 if found else None
    except OSError:
        return None


def cgroup_records(cgroups, mounts, read_text):
    """Inspect this process's memory hierarchy through each mounted ancestor.

    Both the cgroup path and the mount's root are significant in a container
    or a PBS subtree. A parent's currently used memory can be shared with
    sibling processes, so available headroom is the minimum over ancestors.
    The callback makes v1/v2 and mount-root handling testable without root.
    """
    groups=[]
    for line in cgroups.splitlines():
        fields=line.split(':',2)
        if len(fields)!=3:
            continue
        if fields[0]=='0' and fields[1]=='':
            groups.append(('cgroup2',fields[2]))
        elif 'memory' in fields[1].split(','):
            groups.append(('cgroup',fields[2]))
    records=[]
    seen=set()
    def unescape(value):
        return re.sub(r'\\([0-7]{3})',lambda match:chr(int(match.group(1),8)),value)
    for line in mounts.splitlines():
        halves=line.split(' - ',1)
        if len(halves)!=2:
            continue
        left,right=halves[0].split(),halves[1].split()
        if len(left)<5 or len(right)<3:
            continue
        filesystem=right[0]
        if filesystem not in ('cgroup','cgroup2'):
            continue
        if filesystem=='cgroup' and 'memory' not in right[2].split(','):
            continue
        mount_root=Path(unescape(left[3]))
        mountpoint=Path(unescape(left[4]))
        for kind,group in groups:
            if kind!=filesystem:
                continue
            if '..' in Path(group).parts:
                continue
            try:
                relative=Path(group).relative_to(mount_root)
            except ValueError:
                # The process namespace may report a path relative to the
                # mounted cgroup root. It is not an escape from the mount.
                if '..' in Path(group).parts:
                    continue
                relative=Path(group.lstrip('/'))
            path=mountpoint/relative
            limit_name='memory.max' if kind=='cgroup2' else 'memory.limit_in_bytes'
            current_name='memory.current' if kind=='cgroup2' else 'memory.usage_in_bytes'
            while True:
                key=(str(path),kind)
                if key not in seen:
                    seen.add(key)
                    try:
                        value=read_text(path/limit_name).strip()
                        limit=int(value) if value!='max' else None
                        if limit is not None and not 0<=limit<(1<<60):
                            limit=None
                        try:
                            current=int(read_text(path/current_name).strip())
                            if current<0:
                                current=None
                        except (OSError,ValueError):
                            current=None
                        records.append({'path':str(path),'version':2 if kind=='cgroup2' else 1,
                            'limit_bytes':limit,'current_bytes':current,
                            'headroom_bytes':max(0,limit-current) if limit is not None and current is not None else None})
                    except (OSError,ValueError):
                        pass
                if path==mountpoint:
                    break
                if mountpoint not in path.parents:
                    break
                path=path.parent
    return records


def cgroup_memory():
    try:
        records=cgroup_records(Path('/proc/self/cgroup').read_text(),
            Path('/proc/self/mountinfo').read_text(),lambda path:path.read_text())
    except OSError:
        records=[]
    limits=[record['limit_bytes'] for record in records if record['limit_bytes'] is not None]
    headrooms=[record['headroom_bytes'] for record in records if record['headroom_bytes'] is not None]
    return {'limit_bytes':min(limits) if limits else None,
            'headroom_bytes':min(headrooms) if headrooms else None,'hierarchy':records}


def stop_group(proc):
    try:
        os.killpg(proc.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    try:
        proc.wait(timeout=5)
    except subprocess.TimeoutExpired:
        pass
    try:
        os.killpg(proc.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    proc.wait()


def run(command, work, log, env, deadline, label, memory_bytes=None, stdin=None):
    if time.monotonic() >= deadline:
        raise TimeoutError('Budget exhausted before ' + label)
    started = time.monotonic()
    next_report = started + 30
    rss_path = log.with_suffix('.rss_kib.txt')
    rss = 0
    final_rss = None
    def limit_child():
        if memory_bytes is not None:
            resource.setrlimit(resource.RLIMIT_AS, (memory_bytes, memory_bytes))
    print('START ' + label, flush=True)
    input_stream=stdin.open('rb') if stdin is not None else None
    with log.open('wb') as stream:
        proc = subprocess.Popen(command, cwd=str(work), env=env,
            stdout=stream, stderr=subprocess.STDOUT, stdin=input_stream, start_new_session=True,
            preexec_fn=limit_child if memory_bytes is not None else None)
        try:
            while True:
                try:
                    waited,waitstatus,usage=os.wait4(proc.pid,os.WNOHANG)
                except InterruptedError:
                    continue
                if waited:
                    if os.WIFEXITED(waitstatus):
                        proc.returncode=os.WEXITSTATUS(waitstatus)
                    elif os.WIFSIGNALED(waitstatus):
                        proc.returncode=-os.WTERMSIG(waitstatus)
                    else:
                        proc.returncode=1
                    final_rss=int(usage.ru_maxrss)
                    break
                now = time.monotonic()
                if now >= deadline:
                    raise TimeoutError('Budget exhausted during ' + label)
                try:
                    status = Path('/proc/{}/status'.format(proc.pid)).read_text()
                    for pattern in (r'^VmHWM:\s+(\d+)\s+kB$', r'^VmRSS:\s+(\d+)\s+kB$'):
                        found = re.search(pattern, status, re.MULTILINE)
                        if found:
                            rss = max(rss, int(found.group(1)))
                except OSError:
                    pass
                if now >= next_report:
                    print('RUNNING {} elapsed={:.0f}s remaining={:.0f}s rss_sample_kib={}'.format(
                        label, now-started, max(0,deadline-now), rss), flush=True)
                    next_report = now + 30
                time.sleep(min(0.25, max(0.001, deadline-now)))
        except BaseException:
            stop_group(proc)
            raise
        finally:
            if input_stream is not None:
                input_stream.close()
    rss_path.write_text(str(final_rss) + '\n')
    return {'command': command, 'returncode': proc.returncode,
            'wall_seconds': time.monotonic()-started, 'peak_rss_kib':final_rss,
            'sampled_peak_rss_kib': rss,
            'rss_note': 'Linux wait4 ru_maxrss for this child; not a simultaneous process-tree RSS sum',
            'log': log.name}


def build(out, env, deadline):
    work = out / 'build'
    work.mkdir()
    snapshot = out / 'source_snapshot'
    snapshot.mkdir()
    modules=('ed2_kinds','blas_lapack_interfaces','input_param','lex_symmetry','state_lists',
             'ham2vec','lanczos','eigen_solver','get_expectation_values')
    paths = ['source/' + name + '.f90' for name in modules]
    paths += ['tests/large_capacity/capacity_csr_driver.f90',
              'tests/large_capacity/capacity_boundaries.f90',
              'tests/integer_kinds/cache_capacity_driver.f90',
              'tests/cpc_csr_matvec_driver.f90',
              'tests/cpc_blas_lapack_contract_driver.f90',
              'source/main.f90',
              'tests/large_capacity/capacity_run.py',
              'tests/large_capacity/capacity_plan.py',
              'tests/large_capacity/capacity_physics.py',
              'tests/cpc_cache_hotpath_regression.py',
              'tests/cpc_coeff_cache_bound_regression.py',
              'tests/cpc_csr_main_regression.py',
              'tests/integer_kinds/capacity_checkpoint.py',
              'tests/integer_kinds/capacity_checkpoint_driver.f90',
              'tests/integer_kinds/checkpoint_roundtrip.py',
              'tests/native_checkpoint.py']
    hashes = {}
    for name in paths:
        destination = snapshot / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(str(ROOT / name), str(destination))
        hashes[name] = sha(destination)
    fc = shlex.split(os.environ.get('ED2_FC', 'gfortran'))
    flags = shlex.split(os.environ.get('ED2_FCFLAGS', '-O2 -fopenmp'))
    ldflags = shlex.split(os.environ.get('ED2_LDFLAGS',''))
    libs = shlex.split(os.environ.get('ED2_LIBS','-llapack -lblas'))
    if os.environ.get('BLASDIR'):
        blasdir=str(Path(os.environ['BLASDIR']).resolve(strict=True))
        ldflags=['-L'+blasdir,'-Wl,-rpath,'+blasdir]+ldflags
        env['LD_LIBRARY_PATH']=blasdir+(':'+env['LD_LIBRARY_PATH'] if env.get('LD_LIBRARY_PATH') else '')
    if not fc:
        raise ValueError('Empty compiler command')
    sources = [str(snapshot / name) for name in paths[:len(modules)]]
    objects = [str(work / (Path(name).stem + '.o')) for name in paths[:len(modules)]]
    commands = [fc + flags + ['-c'] + sources]
    drivers = {}
    for name in ('capacity_csr_driver', 'capacity_boundaries', 'cache_capacity_driver',
                 'cpc_csr_matvec_driver','cpc_blas_lapack_contract_driver','main'):
        src = next(snapshot / path for path in paths if path.endswith('/'+name+'.f90'))
        executable='QS3ED2' if name=='main' else name
        drivers[executable] = work / executable
        commands.append(fc + flags + ['-I', str(work), '-o', str(drivers[executable])] + objects + [str(src)]+ldflags+libs)
    record = {'compiler': text_command(fc + ['--version']), 'commands': commands,
              'source_sha256': hashes, 'git_head': text_command(['git','rev-parse','HEAD'], ROOT),
              'git_status': text_command(['git','status','--porcelain'], ROOT)}
    dump(out / 'build.json', record)
    for number, command in enumerate(commands):
        result = run(command, work, out / ('build-{}.log'.format(number)), env, deadline,
                     'build-{}'.format(number))
        if result['returncode']:
            raise RuntimeError('Compilation failed; see ' + result['log'])
    drivers['snapshot']=snapshot
    return drivers


def boundary_cases(executables, out, env, deadline):
    cases = []
    for value in (1, INT32_MAX-1, INT32_MAX):
        cases.append(('extent-{}'.format(value), ['extent',str(value)], value+1))
    for value in (-1, INT32_MAX+1, INT64_MAX):
        cases.append(('reject-index-{}'.format(value), ['index',str(value)], None))
    for left,right in ((INT32_MAX,1),(INT64_MAX-1,1),(INT64_MAX,1),(-1,0)):
        answer = left+right if left>=0 and right>=0 and left+right<=INT64_MAX else None
        cases.append(('add-{}-{}'.format(left,right),['add',str(left),str(right)],answer))
    for left,right in ((0,INT64_MAX),(INT32_MAX,20),(INT64_MAX//20,20),
                       (INT64_MAX//20+1,20),(-1,1)):
        answer = left*right if left>=0 and right>=0 and left*right<=INT64_MAX else None
        cases.append(('product-{}-{}'.format(left,right),['product',str(left),str(right)],answer))
    results = []
    work = out / 'boundaries'
    work.mkdir()
    for label, arguments, expected in cases:
        record = run([str(executables['capacity_boundaries'])]+arguments, work,
            work / (label+'.log'), env, deadline, label, 512*(1<<20))
        content = (work / record['log']).read_text(encoding='utf-8',errors='replace')
        if expected is None:
            good = record['returncode'] != 0 and 'Capacity boundary' in content
        else:
            match = re.search(r'^CAPACITY_BOUNDARY_RESULT (\d+)$',content,re.MULTILINE)
            good = record['returncode']==0 and match is not None and int(match.group(1))==expected
        record.update(case=label, expected_result=expected, status='PASS' if good else 'FAIL')
        results.append(record)
        if not good:
            raise RuntimeError('Boundary assertion failed: ' + label)
    # These are six physically allocated records with large virtual offsets,
    # not arrays with billions of entries. They exercise the production H*x.
    for first in (1,INT32_MAX-2,INT32_MAX+3,INT64_MAX-6):
        label='shifted-offset-{}'.format(first)
        record=run([str(executables['cache_capacity_driver']),'shifted-matvec',str(first)],
            work,work/(label+'.log'),env,deadline,label,512*(1<<20))
        content=(work/record['log']).read_text(encoding='utf-8',errors='replace')
        good=record['returncode']==0 and 'ED2_SHIFTED_CSR_PASS' in content
        record.update(case=label,status='PASS' if good else 'FAIL',physically_allocated_records=6)
        results.append(record)
        if not good:
            raise RuntimeError('Shifted production Hx failed: '+label)
    label='physical-preallocation-budget-refusal'
    record=run([str(executables['capacity_csr_driver']),'64','37','1'],work,
        work/(label+'.log'),env,deadline,label,512*(1<<20))
    content=(work/record['log']).read_text(encoding='utf-8',errors='replace')
    good=(record['returncode']!=0 and 'exceeds declared cap before allocation' in content
          and 'CAPACITY_PHASE allocate' not in content)
    record.update(case=label,status='PASS' if good else 'FAIL',physically_allocated_records=0)
    results.append(record)
    if not good:
        raise RuntimeError('Physical preallocation memory cap did not reject')
    dump(out/'boundaries.json',{'status':'PASS','cases':results,'allocates_large_arrays':False})
    return results


def archive(out):
    destination=Path(str(out)+'.tar.gz')
    temporary=Path(str(destination)+'.tmp')
    with tarfile.open(str(temporary),'w:gz',compresslevel=1) as tf:
        for path in sorted(out.rglob('*')):
            if (path.is_file() and not path.is_symlink()
                    and 'build' not in path.relative_to(out).parts
                    and path.suffix not in ('.mod','.o') and path.name!='checkpoint'):
                tf.add(str(path),arcname=str(Path(out.name)/path.relative_to(out)),recursive=False)
    os.replace(str(temporary),str(destination))
    return destination


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile',choices=('smoke','capacity'),default='smoke')
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--memory-gib',type=int,default=64)
    parser.add_argument('--cpu-limit',type=int,default=96)
    parser.add_argument('--budget-seconds',type=int,default=39600)
    args=parser.parse_args()
    if args.memory_gib<1 or args.cpu_limit<1 or args.budget_seconds<30:
        parser.error('positive RAM/CPU and at least30 seconds required')
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    started=time.monotonic()
    deadline=started+args.budget_seconds
    status={'status':'RUNNING','profile':args.profile,'started_utc':utc(),
            'jobid':os.environ.get('PBS_JOBID'),'runner_returncode':None}
    audit={'status':'RUNNING','boundaries':None,'physical':[],
           'physical_int32_offset_crossing':False,'physical_int32_dimension_reached':False,
           'scope':'Synthetic production cached Hx plus no-allocation boundary arithmetic; not a full spin-model solver qualification'}
    dump(out/'job-status.json',status)
    dump(out/'audit.json',audit)
    def interrupted(signum,frame):
        raise InterruptedError('Signal {}'.format(signum))
    signal.signal(signal.SIGTERM,interrupted)
    signal.signal(signal.SIGINT,interrupted)
    code=1
    try:
        declared=args.memory_gib*GIB
        cgroup_state=cgroup_memory()
        cgroup=cgroup_state['limit_bytes']
        effective=min(declared,cgroup) if cgroup is not None else declared
        affinity=sorted(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else None
        threads=min(args.cpu_limit,len(affinity)) if affinity is not None else args.cpu_limit
        # Keep the default smoke allocation small even inside a96-core node.
        if args.profile=='smoke':
            threads=min(threads,4)
        usable=max(0,effective*75//100-min(GIB,effective//8))
        if cgroup_state['headroom_bytes'] is not None:
            usable=min(usable,max(0,cgroup_state['headroom_bytes']*75//100-min(GIB,effective//8)))
        if args.profile=='smoke':
            usable=min(usable,256*(1<<20))
        env={k:v for k,v in os.environ.items() if not k.startswith('ED2_')}
        env.update(OMP_NUM_THREADS=str(threads),OMP_THREAD_LIMIT=str(threads),
                   OMP_DYNAMIC='FALSE',OMP_PLACES='cores',OMP_PROC_BIND='spread',
                   OMP_STACKSIZE='2M',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
        runtime={'host':socket.gethostname(),'platform':platform.platform(),
                 'python_executable':sys.executable,'python_version':sys.version,
                 'affinity':affinity,'threads':threads,'declared_memory_bytes':declared,
                 'cgroup_memory_limit_bytes':cgroup,'effective_memory_limit_bytes':effective,
                 'cgroup_memory':cgroup_state,
                 'usable_payload_bytes':usable,'memory_available_bytes':memory_available(),
                 'lscpu':text_command(['lscpu']),
                 'environment':{k:v for k,v in env.items() if k.startswith(('OMP_','OPENBLAS_','MKL_'))}}
        dump(out/'runtime.json',runtime)
        executables=build(out,env,deadline)
        contract=run([str(executables['cpc_blas_lapack_contract_driver'])],out,
            out/'blas-contract.log',dict(env,OMP_NUM_THREADS='1',OMP_THREAD_LIMIT='1'),
            deadline,'LP64-BLAS-contract',512*(1<<20))
        if contract['returncode']:
            raise RuntimeError('LP64 BLAS contract failed')
        audit['blas_contract']={'status':'PASS'}
        # Import exactly the copy captured for this run; source hashes are
        # archived together with all input files and small native proofs.
        sys.path.insert(0,str(executables['snapshot']/'tests/large_capacity'))
        from capacity_physics import generic_gates
        audit['physics']=generic_gates(executables,out,env,deadline,run,sha,dump)
        dump(out/'audit.json',audit)
        checkpoint_out=out/'checkpoints'
        checkpoint_command=[sys.executable,str(executables['snapshot']/'tests/integer_kinds/capacity_checkpoint.py'),
            '--source',str(executables['snapshot']/'source'),
            '--fc',os.environ.get('ED2_FC','gfortran'),
            '--flags='+os.environ.get('ED2_FCFLAGS','-O2 -fopenmp'),
            '--out',str(checkpoint_out)]
        checkpoint=run(checkpoint_command,out,out/'checkpoint-gate.log',
            dict(env,OMP_NUM_THREADS='1',OMP_THREAD_LIMIT='1'),deadline,'bounded-checkpoint-gate',GIB)
        if checkpoint['returncode']:
            raise RuntimeError('Bounded checkpoint qualification failed')
        checkpoint_audit=json.loads((checkpoint_out/'audit.json').read_text(encoding='utf-8'))
        if checkpoint_audit.get('status')!='PASS':
            raise RuntimeError('Bounded checkpoint audit did not pass')
        audit['checkpoints']={'status':'PASS','executions':checkpoint_audit['executions']}
        dump(out/'audit.json',audit)
        bounds_env=dict(env,OMP_NUM_THREADS=str(min(2,threads)),OMP_THREAD_LIMIT=str(min(2,threads)))
        bounds=boundary_cases(executables,out,bounds_env,deadline)
        audit['boundaries']={'status':'PASS','cases':len(bounds)}
        dump(out/'audit.json',audit)
        width=37
        maximum=((usable-8)//(56+20*width)//64)*64
        maximum=min(maximum,(INT32_MAX//64)*64)
        if maximum<64:
            raise RuntimeError('Effective RAM cannot accommodate smallest physical fixture')
        if args.profile=='smoke':
            dimensions=sorted(set(min(maximum,d) for d in (64,65536,262144)))
        else:
            dimensions=sorted(set(min(maximum,d) for d in (65536,1048576,8388608,maximum)))
        plans=[]
        for dim in dimensions:
            p=plan(dim,dim*width,width,'synthetic_csr',2,threads=threads,
                   basis_method='resident',memory_bytes=effective,fraction_percent=75,
                   reserve_bytes=min(GIB,effective//8),occupations=False)
            if p['known_peak_array_payload_bytes']>usable:
                raise RuntimeError('Internal physical ladder exceeds payload cap')
            plans.append(p)
        # Near-limit plans are calculations only. In particular a no-cache
        # four-vector solve needs160GiB of basis+vectors before other arrays.
        near=plan(INT32_MAX,0,1,'none',4,threads=threads,
                  basis_method='two_pass',memory_bytes=effective,occupations=False)
        dump(out/'preflight.json',{'physical_cases':plans,'near_int32_no_allocation':near,
             'physical_offset_crossing_planned':any(p['csr_offsets_cross_int32'] for p in plans)})
        for p in plans:
            dim=p['dimension']
            label='D{}-W{}'.format(dim,width)
            available=memory_available()
            required=p['known_peak_array_payload_bytes']+min(GIB,effective//8)
            current_cgroup=cgroup_memory()
            headroom=current_cgroup['headroom_bytes']
            if headroom is not None and headroom<required:
                raise RuntimeError('Current cgroup memory headroom {} below phase requirement {} before {}'.format(
                    headroom,required,label))
            if available is not None and available<required:
                raise RuntimeError('Available RAM {} below phase requirement {} before {}'.format(available,required,label))
            record=run([str(executables['capacity_csr_driver']),str(dim),str(width),str(usable)],
                out,out/(label+'.log'),env,deadline,label,effective)
            text=(out/record['log']).read_text(encoding='utf-8',errors='replace')
            if record['returncode'] or 'ED2_SYNTHETIC_CAPACITY_PASS' not in text:
                raise RuntimeError('Physical capacity test failed: '+label)
            actual=re.search(r'^CAPACITY_ACTUAL_THREADS (\d+)$',text,re.MULTILINE)
            entry=re.search(r'^CAPACITY_RECORDS (\d+)$',text,re.MULTILINE)
            modes=re.findall(r'^CAPACITY_MODE_PASS (\d+)\s+(\S+)\s+(\S+)$',text,re.MULTILINE)
            if actual is None or int(actual.group(1))!=threads or entry is None or int(entry.group(1))!=dim*width:
                raise RuntimeError('Physical metadata differs from requested case: '+label)
            if [int(m[0]) for m in modes]!=[1,7]:
                raise RuntimeError('Missing independent Fourier modes: '+label)
            record.update(status='PASS',dimension=dim,records=dim*width,
                          payload_bytes=p['known_peak_array_payload_bytes'],actual_threads=threads,
                          crosses_int32_offset=p['csr_offsets_cross_int32'],
                          modes=[dict(mode=int(m[0]),hx_seconds=float(m[1]),max_error=float(m[2])) for m in modes])
            audit['physical'].append(record)
            audit['physical_int32_offset_crossing'] |= record['crosses_int32_offset']
            dump(out/'audit.json',audit)
            print('PASS {} ({}/{})'.format(label,len(audit['physical']),len(plans)),flush=True)
        if args.profile=='capacity' and not audit['physical_int32_offset_crossing']:
            code=2
            audit['status']='PARTIAL'
            audit['reason']='Arithmetic boundaries and RAM-bounded physical cases passed; available allocation cannot physically cross INT32_MAX CSR offsets.'
        else:
            code=0
            audit['status']='PASS'
        audit['qualification_tier']=('physical_csr_offsets_above_int32' if audit['physical_int32_offset_crossing']
                                     else 'small_physical_and_no_allocation_boundaries')
    except (TimeoutError,InterruptedError) as exc:
        code=2
        audit.update(status='INCOMPLETE',failure='{}: {}'.format(type(exc).__name__,exc))
    except Exception as exc:
        code=1
        audit.update(status='FAIL',failure='{}: {}'.format(type(exc).__name__,exc))
    finally:
        status.update(status=audit['status'],ended_utc=utc(),wall_seconds=time.monotonic()-started,
                      runner_returncode=code,audit_status=audit['status'])
        dump(out/'audit.json',audit)
        dump(out/'job-status.json',status)
        try:
            print('ARCHIVING '+str(out),flush=True)
            evidence=archive(out)
            print('EVIDENCE '+str(evidence),flush=True)
        except Exception as exc:
            code=1
            status.update(status='FAIL',audit_status='FAIL',runner_returncode=code,archive_error=str(exc))
            audit.update(status='FAIL',archive_error=str(exc))
            dump(out/'audit.json',audit)
            dump(out/'job-status.json',status)
        print('ED2_CAPACITY_{} physical={}'.format(status['status'],len(audit['physical'])),flush=True)
    return code


if __name__=='__main__':
    sys.exit(main())
