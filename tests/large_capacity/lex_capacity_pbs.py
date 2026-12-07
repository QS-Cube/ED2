#!/usr/bin/env python3
"""One-job PRESTO lex symmetry capacity campaign submission / entry / status (Python3.6+)."""
from __future__ import print_function
import argparse
import datetime
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile
import time

ROOT=Path(__file__).resolve().parents[2]
PROFILES={
    'smoke':dict(cpus=4,memory_gib=8,queue='debug',walltime='00:45:00',budget_seconds=2400),
    'node384':dict(cpus=96,memory_gib=320,queue='standard',walltime='12:00:00',budget_seconds=39600),
}
FORWARDED=('ED2_FC','ED2_FCFLAGS','ED2_LDFLAGS','ED2_LIBS','BLASDIR')


def dump(path,value):
    temporary=path.with_name(path.name+'.tmp')
    temporary.write_text(json.dumps(value,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    os.replace(str(temporary),str(path))


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def submit(args):
    limits=dict(PROFILES[args.profile])
    if args.memory_gib is not None:
        if args.memory_gib<1 or args.memory_gib>limits['memory_gib']:
            raise ValueError('Memory override must be positive and cannot exceed profile allocation')
        limits['memory_gib']=args.memory_gib
    if args.cpus is not None:
        if args.cpus<1 or args.cpus>limits['cpus']:
            raise ValueError('CPU override must be positive and cannot exceed profile allocation')
        limits['cpus']=args.cpus
    (ROOT/'submissions').mkdir(exist_ok=True)
    (ROOT/'results').mkdir(exist_ok=True)
    fd,name=tempfile.mkstemp(prefix='lex-capacity-'+args.profile+'-',suffix='.json',dir=str(ROOT/'submissions'))
    config={'profile':args.profile,'root':str(ROOT),'limits':limits,'submitted_utc':utc(),
            'environment':{key:os.environ[key] for key in FORWARDED if key in os.environ}}
    with os.fdopen(fd,'w') as stream:
        json.dump(config,stream,indent=2,sort_keys=True)
        stream.write('\n')
    exports=['ED2_LEX_CAPACITY_CONFIG='+name]
    if os.environ.get('ED2_LEX_CAPACITY_COMPUTE_PYTHON'):
        exports.append('ED2_LEX_CAPACITY_COMPUTE_PYTHON='+os.environ['ED2_LEX_CAPACITY_COMPUTE_PYTHON'])
    if any(any(c in value for c in (',','\n','\r')) for value in exports):
        raise ValueError('PBS exported values cannot contain commas or newlines')
    command=['qsub','-N','ED2-lex-'+args.profile,'-q',limits['queue'],
             '-l','select=1:ncpus={}:mem={}gb'.format(limits['cpus'],limits['memory_gib']),
             '-l','walltime='+limits['walltime'],'-l','place=exclhost',
             '-v',','.join(exports),str(ROOT/'tests/large_capacity/lex_capacity.pbs')]
    result=subprocess.run(command,cwd=str(ROOT),stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                          universal_newlines=True)
    if result.returncode:
        sys.stderr.write(result.stderr)
        raise RuntimeError('qsub failed; config retained at '+name)
    jobid=result.stdout.strip()
    if not re.match(r'^[0-9]+(?:\.[A-Za-z0-9_.-]+)?$',jobid):
        raise RuntimeError('qsub response could not be parsed; inspect before resubmitting: '+repr(jobid))
    run=ROOT/'results'/('lex-capacity-'+args.profile+'-'+jobid)
    dump(ROOT/'results/latest-lex-capacity.json',{'jobid':jobid,'run':str(run),'profile':args.profile})
    print('Config: '+name,file=sys.stderr)
    print('Results: '+str(run),file=sys.stderr)
    print(jobid)
    return 0


def status(args):
    if args.run:
        run=Path(args.run).resolve()
    else:
        latest=ROOT/'results/latest-lex-capacity.json'
        if not latest.is_file():
            raise RuntimeError('No recorded capacity submission; provide --run PATH')
        run=Path(json.loads(latest.read_text(encoding='utf-8'))['run'])
    print('RUN='+str(run))
    for name in ('job-status.json','wrapper-status.json','audit.json'):
        path=run/name
        if path.is_file():
            value=json.loads(path.read_text(encoding='utf-8'))
            if name=='audit.json':
                value={k:value.get(k) for k in ('status','qualification_tier','generic_gates','required_basis_lengths',
                    'basis_completed_lengths','hx_completed_lengths','solver_status','failure','reason')}
            print(name+'\n'+json.dumps(value,indent=2,sort_keys=True))
        else:
            print(name+': not yet available')
    log=Path(str(run)+'.job.log')
    if log.is_file():
        print('Recent output:')
        print('\n'.join(log.read_text(encoding='utf-8',errors='replace').splitlines()[-20:]))
    return 0


def entry():
    started=time.monotonic()
    config=json.loads(Path(os.environ['ED2_LEX_CAPACITY_CONFIG']).read_text(encoding='utf-8'))
    if Path(config['root']).resolve()!=ROOT:
        raise ValueError('Submission root differs from current wrapper')
    profile=config['profile']
    limits=config['limits']
    reference=PROFILES[profile]
    if not (1<=limits['cpus']<=reference['cpus'] and 1<=limits['memory_gib']<=reference['memory_gib']):
        raise ValueError('Invalid submitted resource limits')
    if not (30<=limits['budget_seconds']<=reference['budget_seconds']):
        raise ValueError('Invalid submitted time budget')
    jobid=os.environ['PBS_JOBID']
    if not re.match(r'^[0-9]+(?:\.[A-Za-z0-9_.-]+)?$',jobid):
        raise ValueError('Invalid PBS_JOBID')
    out=ROOT/'results'/('lex-capacity-'+profile+'-'+jobid)
    out.parent.mkdir(exist_ok=True)
    log=Path(str(out)+'.job.log')
    command=[sys.executable,'-u',str(ROOT/'tests/large_capacity/lex_capacity.py'),
             '--profile',profile,'--out',str(out),'--memory-gib',str(limits['memory_gib']),
             '--cpu-limit',str(limits['cpus']),'--budget-seconds',str(limits['budget_seconds'])]
    env=dict(os.environ)
    env.update(config['environment'])
    env['PYTHONUNBUFFERED']='1'
    child=None
    def forward(signum,frame):
        if child is not None and child.poll() is None:
            child.send_signal(signum)
    old_term=signal.signal(signal.SIGTERM,forward)
    old_int=signal.signal(signal.SIGINT,forward)
    error=None
    code=1
    with log.open('x',encoding='utf-8') as stream:
        def emit(line):
            print(line,flush=True)
            stream.write(line+'\n')
            stream.flush()
        emit('ED2_COMPUTE_PYTHON {} {}'.format(sys.executable,sys.version.replace('\n',' ')))
        emit('START '+json.dumps(command))
        try:
            child=subprocess.Popen(command,cwd=str(ROOT),env=env,stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,universal_newlines=True,bufsize=1)
            for line in child.stdout:
                emit(line.rstrip('\n'))
            code=child.wait()
        except Exception as exc:
            error='{}: {}'.format(type(exc).__name__,exc)
            if child is not None and child.poll() is None:
                child.terminate()
                try:
                    child.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    child.kill()
                    child.wait()
        finally:
            if child is not None and child.stdout is not None:
                child.stdout.close()
        errors=[error] if error else []
        try:
            saved=json.loads((out/'job-status.json').read_text(encoding='utf-8'))
            audit=json.loads((out/'audit.json').read_text(encoding='utf-8'))
            if saved.get('runner_returncode')!=code or saved.get('status')!=audit.get('status'):
                errors.append('Runner return code/status does not match saved evidence')
            expected={0:('PASS',),1:('FAIL',),2:('PARTIAL','INCOMPLETE')}
            if saved.get('status') not in expected.get(code,()):
                errors.append('Runner exit code contradicts saved status')
        except (OSError,ValueError) as exc:
            errors.append('Missing/unreadable runner evidence: '+str(exc))
        if errors:
            code=1
        out.mkdir(exist_ok=True)
        wrapper={'status':'FAIL' if errors else saved['status'],
                 'runner_returncode':child.returncode if child is not None else None,
                 'wrapper_returncode':code,'errors':errors,'ended_utc':utc(),
                 'wall_seconds':time.monotonic()-started,'command':command}
        dump(out/'wrapper-status.json',wrapper)
        # The wrapper owns only its own status; never rewrite runner outcomes.
        try:
            from capacity_run import archive
            shutil_source=out/'wrapper.job.log'
            shutil_source.write_bytes(log.read_bytes())
            evidence=archive(out)
            emit('EVIDENCE '+str(evidence))
        except Exception as exc:
            code=1
            wrapper.update(status='FAIL',wrapper_returncode=code,archive_error=str(exc))
            dump(out/'wrapper-status.json',wrapper)
    signal.signal(signal.SIGTERM,old_term)
    signal.signal(signal.SIGINT,old_int)
    return code


def main():
    if sys.version_info<(3,6):
        raise RuntimeError('Python3.6 or newer is required on the compute node')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=('submit','entry','status'))
    parser.add_argument('profile',choices=tuple(PROFILES),nargs='?',default='smoke')
    parser.add_argument('--memory-gib',type=int)
    parser.add_argument('--cpus',type=int)
    parser.add_argument('--run')
    args=parser.parse_args()
    if args.action=='submit':
        return submit(args)
    if args.action=='status':
        return status(args)
    return entry()


if __name__=='__main__':
    try:
        sys.exit(main())
    except Exception as exc:
        print('ED2_LEX_CAPACITY_PBS_FAIL: {}: {}'.format(type(exc).__name__,exc),file=sys.stderr)
        sys.exit(1)
