#!/usr/bin/env python3
"""Single-job large cubic capacity + production Lanczos, Python 3.6 stdlib."""
import argparse
import csv
import itertools
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import signal
import socket
import statistics
import struct
import sys
import time
import lex_capacity as base
from lex_capacity import (ROOT,GIB,require,load_module,run,build,generic_gates,cubic_count,
                          cubic_input,check_samples,sample_oracle,scalar,headroom_ok,
                          archive,cgroup_memory,dump,memory_available,sha,text_command,utc,
                          comb,load_preflight,env_subset)

PROFILES={'smoke':(3,4),'pilot':(8,16),'node384':(16,32,36,40,44,48,50,52)}
REQUIRED={'smoke':(3,4),'pilot':(8,16),'node384':(16,32,36,40,44,48)}
SOLVERS={'smoke':(3,4),'pilot':(8,16),'node384':(16,48,50,52)}


def planning(count,payload):
    n=count['sites'];d=count['full_oh_dimension'];words=count['group_order']
    # Transitive cubic fixture has stabilizer order 48. Main arrays
    # trans/invtrans use 8*N*(N+1); the linear allowance covers all
    # permutation-growth, signatures and metadata. Native guards remain.
    table=max(268435456,8*n*(n+1)+4096*n+64*(1<<20))
    extra=256*(1<<20)+2048*n+16*words
    basis=table+extra+16*d
    csr=8*(d+1)+20*19*d
    cache_peak=basis+20*19*d+csr
    solve_peak=basis+csr+64*d+112*2048+24
    allowance=max(cache_peak,solve_peak)
    return dict(max_words=max(200000,words),max_stabilizer=64,max_table_bytes=table,
                basis_allowance_bytes=basis,hx_allowance_bytes=allowance,
                solver_allowance_bytes=solve_peak,cache_peak_allowance_bytes=cache_peak,
                payload_cap_bytes=payload,hx_fits=allowance<=payload,
                note='Fixture-specific allowance, not an exact RSS prediction; native guards retained')


def lower_bound(length):
    # H-Epol = -9 I + hard-core hopping + nonnegative pair repulsion.
    # Embed into unrestricted symmetric bosons at total momentum zero.
    c=[math.cos(2*math.pi*k/length) for k in range(length)]
    return -9+3*min(c[a]+c[b]+c[(-a-b)%length] for a in range(length) for b in range(length))-1e-10


def raw_rank(state):return 1+sum(comb(site-1,i) for i,site in enumerate(state,1))


def neighbors(site,length):
    n=site-1;xyz=[n%length,(n//length)%length,n//(length*length)]
    for axis in range(3):
        for delta in (-1,1):
            p=list(xyz);p[axis]=(p[axis]+delta)%length
            yield 1+p[0]+length*(p[1]+length*p[2])


class BasisReader:
    def __init__(self,path,d):
        require(path.stat().st_size==16*d,'Basis proof extent mismatch')
        self.stream=path.open('rb');self.d=d;self.cached={}
    def close(self):self.stream.close()
    def rank(self,i):
        self.stream.seek(8*(i-1));return struct.unpack('=q',self.stream.read(8))[0]
    def weight(self,i):
        self.stream.seek(8*(self.d+i-1));return struct.unpack('=d',self.stream.read(8))[0]
    def find(self,rank):
        if rank not in self.cached:
            lo,hi=1,self.d
            while lo<hi:
                mid=(lo+hi)//2
                if self.rank(mid)<rank:lo=mid+1
                else:hi=mid
            require(self.rank(lo)==rank,'Independent hop target absent from basis')
            weight=self.weight(lo);require(math.isfinite(weight) and weight>0,'Invalid target weight')
            self.cached[rank]=(lo,weight)
        return self.cached[rank]


def projected_row(reader,state,length,row,weight):
    occupied=set(state);contacts=0;terms={row:0.0}
    for site in state:
        for target in neighbors(site,length):
            if target in occupied:contacts+=1;continue
            moved=tuple(sorted((occupied-{site})|{target}))
            rep,_=sample_oracle(length,moved)
            _,stab=sample_oracle(length,rep)
            j,w=reader.find(raw_rank(rep));expected=math.sqrt(48*length**3*stab)
            require(abs(w-expected)<=3e-12*expected,'Independent target normalization mismatch')
            terms[j]=terms.get(j,0.0)+0.5*w/weight
    require(contacts%2==0,'Invalid contact count')
    terms[row]+=-9+contacts//2
    return terms


def vector_value(row,q):
    if q==1:return complex((row*31%103-51)/103.,(row*43%97-48)/97.)
    return complex((row*37%113-56)/113.,(row*23%89-44)/89.)


def hx_oracle(work,count,samples):
    reader=BasisReader(work/'basis.bin',count['full_oh_dimension']);length=count['length']
    try:
        expected={}
        for sample in samples:
            i=sample['ordinal'];terms=projected_row(reader,sample['state'],length,i,sample['weight'])
            terms[i]+=0.75*count['sites']
            for q in (1,2):expected[q,i]=sum(c*vector_value(j,q) for j,c in terms.items())
        rows=[];lines=(work/'hx-samples.txt').read_text().splitlines()
        require(len(lines)==66,'Incomplete complex Hx samples')
        ordered=[(q,s['ordinal']) for q in (1,2) for s in samples]
        for line,key in zip(lines,ordered):
            q,i,x,y=line.split();actual=complex(float(x),float(y));q=int(q);i=int(i)
            require((q,i)==key,'Hx sample order mismatch');want=expected[key];err=abs(actual-want)
            require(math.isfinite(err) and err<=3e-12*max(1.,abs(want)),'Independent Hx sample mismatch')
            rows.append(dict(vector=q,row=i,actual=[actual.real,actual.imag],expected=[want.real,want.imag],error=err))
        maximum=max(r['error'] for r in rows)
        dump(work/'hx-oracle.json',dict(status='PASS',rows=rows,max_absolute_error=maximum));return maximum
    finally:reader.close()


def jacobi_min(matrix):
    a=[list(row) for row in matrix];n=len(a)
    require(all(abs(a[i][j]-a[j][i])<1e-12 for i in range(n) for j in range(n)),'Independent matrix not symmetric')
    for sweep in range(100):
        if max((abs(a[i][j]) for i in range(n) for j in range(i+1,n)),default=0)<1e-12:return min(a[i][i] for i in range(n))
        for i in range(n):
            for j in range(i+1,n):
                v=a[i][j]
                if abs(v)<1e-14:continue
                tau=(a[j][j]-a[i][i])/(2*v);t=math.copysign(1.,tau)/(abs(tau)+math.hypot(1,tau))
                c=1/math.sqrt(1+t*t);s=t*c;a[i][i]-=t*v;a[j][j]+=t*v;a[i][j]=a[j][i]=0.
                for k in range(n):
                    if k==i or k==j:continue
                    x,y=a[k][i],a[k][j];a[k][i]=a[i][k]=c*x-s*y;a[k][j]=a[j][k]=s*x+c*y
    raise RuntimeError('Independent Jacobi did not converge')


def dense_ground(work,count):
    n=count['sites'];d=count['full_oh_dimension'];length=count['length'];reps={}
    for rest in itertools.combinations(range(2,n+1),2):
        state=(1,)+rest;rep,stab=sample_oracle(length,state)
        if rep==state:reps[raw_rank(state)]=(state,math.sqrt(48*n*stab))
    require(len(reps)==d,'Independent full basis mismatch');reader=BasisReader(work/'basis.bin',d)
    try:
        matrix=[[0.]*d for _ in range(d)]
        for i,rank in enumerate(sorted(reps),1):
            state,w=reps[rank];require(reader.rank(i)==rank and abs(reader.weight(i)-w)<1e-10,'Independent dense basis mismatch')
            for j,c in projected_row(reader,state,length,i,w).items():matrix[i-1][j-1]=c
        return jacobi_min(matrix)
    finally:reader.close()


def completed_case(binaries,out,env,count,plan,stage,deadline,memory_bytes,threads,reference):
    length=count['length'];label='L{}-m3-{}'.format(length,stage);work=out/label;work.mkdir()
    oracle=load_module('lex_scale_fixture',binaries['snapshot']/'tests/lex_basis/validate_v4.py')
    input_path=work/'input.txt';minitr=max(64,16*length);itrint=16;maxitr=2048
    if length<=4:minitr=1;itrint=1
    solver_input='&input_lancz maxitr={}, minitr={}, itrint={}, lnc_ene_conv=1e-14 /\n'.format(maxitr,minitr,itrint)
    input_path.write_text(cubic_input(length,oracle)+(solver_input if stage=='solve' else ''))
    case_env=dict(env,ED2_REPRESENTATIVE='lex',ED2_BASIS_BUILD='two_pass',
        ED2_LEX_MAX_WORDS=str(plan['max_words']),ED2_LEX_MAX_STABILIZER=str(plan['max_stabilizer']),
        ED2_LEX_MAX_TABLE_BYTES=str(plan['max_table_bytes']),ED2_MEMORY_LIMIT_BYTES=str(plan['payload_cap_bytes']),
        ED2_CSR_COMPLEX_CACHE='1',ED2_CSR_RELEASE_PADDED_CACHE='1',ED2_CSR_DIRECT_BUILD='0',
        ED2_CACHE_COEFF_BOUND='0',ED2_CSR_PARALLEL_PACK='1')
    dump(work/'case.json',dict(case=count,plan=plan,stage=stage,solver_input=solver_input if stage=='solve' else None,
        environment={k:v for k,v in case_env.items() if k.startswith('ED2_')}))
    r=run([str(binaries['large']),stage],work,work/'stdout.log',case_env,deadline,label,memory_bytes,input_path)
    r.update(length=length,stage=stage,case=label,solver_status='NOT_RUN',basis_status='NOT_RUN',hx_status='NOT_RUN')
    try:
        text=(work/'stdout.log').read_text(encoding='utf-8',errors='replace');d=count['full_oh_dimension']
        # Qualify each completed phase independently, even on solver timeout.
        if 'LEX_CAPACITY_BASIS_PASS' in text:
            require(scalar(text,'LEX_CAPACITY_RAW_DIMENSION')==count['raw_dimension'],'Raw dimension mismatch')
            require(scalar(text,'LEX_CAPACITY_DIMENSION')==d,'Burnside dimension mismatch')
            require(scalar(text,'LEX_CAPACITY_ACTUAL_THREADS')==threads,'OpenMP team mismatch')
            samples=check_samples(work,count)
            expected_ord=[1+(d-1)*i//32 for i in range(33)]
            require([s['ordinal'] for s in samples]==expected_ord,'Basis sample order mismatch')
            dump(work/'sample-oracle.json',dict(status='PASS',samples=samples))
            r.update(dimension=d,raw_dimension=count['raw_dimension'],table_bytes=scalar(text,'LEX_CAPACITY_TABLE_BYTES'),
                peak_table_bytes=scalar(text,'LEX_CAPACITY_PEAK_TABLE_BYTES'),setup_seconds=scalar(text,'LEX_CAPACITY_SETUP_SECONDS',float),
                basis_seconds=scalar(text,'LEX_CAPACITY_BASIS_SECONDS',float),sample_checks=len(samples))
            require(r['peak_table_bytes']<=plan['max_table_bytes'],'Peak table exceeds certified cap')
            r['basis_enumeration_seconds']=max(0,r['basis_seconds']-r['setup_seconds'])
            require((work/'basis.bin').stat().st_size==16*d,'Basis proof extent mismatch')
            r['proof_sha256']={'basis.bin':sha(work/'basis.bin')}
            if reference is not None:
                require(r['proof_sha256']['basis.bin']==reference,'Previous PRESTO basis fingerprint differs')
            r['basis_status']='PASS'
        if 'LEX_CAPACITY_HX_PASS' in text:
            require(r['basis_status']=='PASS','Hx without verified basis')
            r['cache_seconds']=scalar(text,'LEX_CAPACITY_CACHE_SECONDS',float)
            r['records']=scalar(text,'LEX_CAPACITY_RECORDS');require(d<=r['records']<=19*d,'CSR record bound violated')
            r['analytic_relative_residual']=scalar(text,'LEX_CAPACITY_ANALYTIC_REL_RESIDUAL',float)
            require(r['analytic_relative_residual']<=1e-11,'Uniform-state residual too large')
            blocks=re.findall(r'^LEX_CAPACITY_HX_BLOCK (\d+)\s+(\d+)\s+(\S+)$',text,re.M)
            require([int(x[0]) for x in blocks]==list(range(1,6)),'Incomplete Hx blocks')
            r['hx_blocks']=[dict(block=int(b),repetitions=int(n),seconds=float(s)) for b,n,s in blocks]
            require(all(x['repetitions']>0 and math.isfinite(x['seconds']) and x['seconds']>0 for x in r['hx_blocks']),'Invalid Hx timings')
            times=[x['seconds']/x['repetitions'] for x in r['hx_blocks']]
            r['hx_seconds']=statistics.median(times);r['hx_all_blocks_ge_0p2s']=all(x['seconds']>=0.2 for x in r['hx_blocks'])
            r['hx_block_spread']=max(times)/min(times);r['hx_performance_eligible']=r['hx_all_blocks_ge_0p2s'] and r['hx_block_spread']<=1.1
            r['hx_sample_max_absolute_error']=hx_oracle(work,count,samples);r['hx_sample_checks']=66
            r['proof_sha256']['hx-samples.txt']=sha(work/'hx-samples.txt');r['hx_status']='PASS'
        if 'LEX_CAPACITY_SOLVER_PASS' in text:
            require(r['hx_status']=='PASS' and stage=='solve','Solver without qualified Hx')
            for name in ('solver_seconds','energy_shifted','energy_physical','rayleigh_shifted','psi_norm','residual','shift'):
                r[name]=scalar(text,'LEX_CAPACITY_'+name.upper(),float)
            r['solver_steps']=scalar(text,'LEX_CAPACITY_SOLVER_STEPS')
            require(1<=r['solver_steps']<=maxitr,'Invalid Lanczos steps')
            require(abs(r['shift']-0.75*count['sites'])<1e-9,'Incorrect energy origin')
            require(abs(r['energy_physical']-r['shift']-r['energy_shifted'])<1e-8,'Reconstructed energy mismatch')
            require(r['residual']<=1e-6 and abs(r['psi_norm']-1)<=1e-10 and abs(r['energy_shifted']-r['rayleigh_shifted'])<=1e-8,'Eigenpair accuracy gate failed')
            lower=lower_bound(length);upper=r['rayleigh_shifted']+1e-9
            require(lower<=upper and upper<=1e-8,'Independent ground energy bounds violated')
            r.update(free_boson_lower_bound_shifted=lower,variational_upper_bound_shifted=upper,ground_bracket_width=upper-lower)
            if length<=4:
                r['independent_dense_energy_shifted']=dense_ground(work,count)
                require(abs(r['energy_shifted']-r['independent_dense_energy_shifted'])<=1e-9,'Independent dense ground energy mismatch')
            r['solver_status']='PASS'
        if r['timeout']:
            if 'LEX_CAPACITY_PHASE solve' in text and r['solver_status']!='PASS':r['solver_status']='PARTIAL'
            r.update(status='PARTIAL',reason='Per-case or total time allowance expired')
        else:
            require(r['returncode']==0 and 'ED2_LEX_CAPACITY_NATIVE_PASS' in text,'Native fixture failed: '+label)
            require(r['basis_status']=='PASS' and r['hx_status']=='PASS' and (stage!='solve' or r['solver_status']=='PASS'),'Missing required phase evidence')
            r['driver_seconds']=scalar(text,'LEX_CAPACITY_DRIVER_SECONDS',float);r['status']='PASS'
        print('{} {} basis={} hx={} solver={} dim={}'.format(r['status'],label,r['basis_status'],r['hx_status'],r['solver_status'],r.get('dimension')),flush=True)
    except Exception as exc:
        if stage=='solve' and 'LEX_CAPACITY_PHASE solve' in locals().get('text','') and r['solver_status']!='PASS':
            r['solver_status']='FAIL'
        r.update(status='FAIL',reason='{}: {}'.format(type(exc).__name__,exc))
        print('FAIL '+label+' '+r['reason'],flush=True)
    finally:
        dump(work/'result.json',r)
        for name in ('basis.bin','hx.bin'):
            path=work/name
            if path.exists():path.unlink()
    return r


FIELDS=['length','stage','status','dimension','raw_dimension','setup_seconds','basis_enumeration_seconds','basis_seconds','cache_seconds',
        'hx_seconds','driver_seconds','wall_seconds','peak_rss_kib','table_bytes','peak_table_bytes','records','analytic_relative_residual',
        'hx_sample_max_absolute_error','hx_all_blocks_ge_0p2s','hx_block_spread','hx_performance_eligible','basis_status','hx_status','solver_status',
        'solver_seconds','solver_steps','energy_shifted','energy_physical','residual','psi_norm','free_boson_lower_bound_shifted',
        'variational_upper_bound_shifted','ground_bracket_width','predicted_seconds','reason']


def summarize(out,audit):
    for phase in ('basis','hx','solver'):
        audit[phase+'_completed_lengths']=[r['length'] for r in audit['rows'] if r.get(phase+'_status')=='PASS']
    with (out/'summary.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=FIELDS,extrasaction='ignore');writer.writeheader();writer.writerows(audit['rows'])
    dump(out/'audit.json',audit)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile',choices=tuple(PROFILES),default='smoke');parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--memory-gib',type=int,default=8);parser.add_argument('--cpu-limit',type=int,default=4)
    parser.add_argument('--budget-seconds',type=int,default=2400);args=parser.parse_args()
    if args.memory_gib<1 or args.cpu_limit<1 or args.budget_seconds<60:parser.error('Positive resources and >=60s required')
    out=args.out.resolve();out.mkdir(parents=True,exist_ok=False);started=time.monotonic();deadline=started+args.budget_seconds
    required=REQUIRED[args.profile];required_solver=[l for l in required if l in SOLVERS[args.profile]]
    status=dict(status='RUNNING',profile=args.profile,started_utc=utc(),jobid=os.environ.get('PBS_JOBID'),runner_returncode=None)
    audit=dict(status='RUNNING',required_basis_lengths=list(required),required_hx_lengths=list(required),required_solver_lengths=required_solver,
        generic_gates=None,rows=[],solver_status='NOT_RUN',contract='PASS requires generic gates and mandatory basis/Hx/solver phases; optional sizes may skip for resources only')
    dump(out/'job-status.json',status);summarize(out,audit)
    def interrupted(signum,frame):raise InterruptedError('Signal {}'.format(signum))
    signal.signal(signal.SIGTERM,interrupted);signal.signal(signal.SIGINT,interrupted);code=1
    try:
        declared=args.memory_gib*GIB;cgroup=cgroup_memory();effective=declared
        if cgroup['limit_bytes'] is not None:effective=min(effective,cgroup['limit_bytes'])
        usable=max(0,effective*75//100-min(GIB,effective//8))
        if cgroup['headroom_bytes'] is not None:usable=min(usable,max(0,cgroup['headroom_bytes']*75//100-min(GIB,effective//8)))
        affinity=sorted(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else None
        threads=min(args.cpu_limit,len(affinity)) if affinity is not None else args.cpu_limit
        env={k:v for k,v in os.environ.items() if not k.startswith('ED2_')}
        env.update(OMP_NUM_THREADS=str(threads),OMP_THREAD_LIMIT=str(threads),OMP_DYNAMIC='FALSE',OMP_PLACES='cores',
            OMP_PROC_BIND='spread',OMP_STACKSIZE='2M',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',GFORTRAN_UNBUFFERED_ALL='y')
        dump(out/'runtime.json',dict(host=socket.gethostname(),platform=platform.platform(),python=sys.version,python_executable=sys.executable,
            affinity=affinity,threads=threads,declared_memory_bytes=declared,effective_memory_bytes=effective,payload_cap_bytes=usable,
            cgroup=cgroup,memory_available_bytes=memory_available(),lscpu=text_command(['lscpu']),environment=env_subset(env)))
        binaries=build(out,env,deadline,scale=True)
        reference=json.loads((binaries['snapshot']/'validation/presto-31700-reference.json').read_text())
        for name,h in reference['build']['source_sha256'].items():
            if name.startswith('source/'):require(sha(binaries['snapshot']/name)==h,'Frozen production source mismatch: '+name)
        contract=run([str(binaries['blas'])],out,out/'blas-contract.log',env,deadline,'LP64-contract',min(GIB,effective))
        if contract['timeout']:raise TimeoutError('LP64 contract timeout')
        require(contract['returncode']==0,'LP64 contract failed');audit['blas_contract']='PASS'
        audit['generic_gates']=generic_gates(binaries,out,env,deadline,usable);summarize(out,audit)
        preflight=load_preflight(binaries['snapshot']);counts=[];plans=[]
        frozen_counts={r['count']['length']:r['count'] for r in json.loads((binaries['snapshot']/'validation/planned-capacity.json').read_text())}
        last=dict(sites=32768,dimension=3800113,basis_seconds=28.075,cache_seconds=50.430)
        last_solver=None;blocked=None;reserve_seconds=min(180,max(15,args.budget_seconds//10))
        for length in PROFILES[args.profile]:
            stage='solve' if length in SOLVERS[args.profile] else 'hx'
            if time.monotonic()>=deadline-reserve_seconds or blocked:
                audit['rows'].append(dict(length=length,stage=stage,status='SKIPPED',reason=blocked or 'Remaining time budget',solver_status='NOT_RUN'));summarize(out,audit);continue
            print('PREFLIGHT Burnside L={}'.format(length),flush=True)
            count=cubic_count(length,preflight)
            if length in frozen_counts:
                require(all(count[key]==value for key,value in frozen_counts[length].items()),'Independent preflight count differs from packaged count')
            plan=planning(count,usable);counts.append(count);plans.append(plan)
            dump(out/'preflight.json',dict(counts=counts,plans=plans,fixture_only=True))
            d=count['full_oh_dimension'];n=count['sites']
            basis=max(0.1,last['basis_seconds']*(n/float(last['sites']))**2)
            cache=max(0.1,last['cache_seconds']*n*d/float(last['sites']*last['dimension']))
            solver=0.
            if stage=='solve':
                if last_solver is None:solver=max(10.,0.00004*d)
                else:solver=max(10.,last_solver['solver_seconds']*d/last_solver['dimension']*max(1.,length/last_solver['length']))
            predicted=basis+cache+solver+10;reserve=min(4*GIB,effective//8)
            ok,head=headroom_ok(plan['hx_allowance_bytes']+reserve)
            disk=shutil.disk_usage(str(out)).free;disk_ok=disk>=16*d+max(64*(1<<20),16*d//8)
            remaining=deadline-time.monotonic()-reserve_seconds
            reason=('Memory allowance/headroom cannot accommodate case' if not plan['hx_fits'] or not ok else
                'Insufficient disk space for transient basis proof' if not disk_ok else
                'Measured scaling predicts insufficient time' if remaining<max(30,1.5*predicted) else None)
            if reason:
                row=dict(length=length,stage=stage,status='SKIPPED',reason=reason,headroom=head,disk_free_bytes=disk,
                         predicted_seconds=predicted,solver_status='NOT_RUN');blocked=reason
            else:
                allowance=max(300.,4*(basis+cache+solver)+120.)
                if length==48:allowance=max(allowance,10800.)
                case_deadline=min(deadline-reserve_seconds,time.monotonic()+allowance)
                previous=reference['rows'].get(str(length),{}).get('proof_sha256',{}).get('basis.bin')
                row=completed_case(binaries,out,env,count,plan,stage,case_deadline,effective,threads,previous)
                row.update(predicted_seconds=predicted,optional=length not in required,headroom=head,disk_free_bytes=disk)
                if row['status']=='PASS':
                    last=dict(row,sites=n)
                    if row['solver_status']=='PASS':last_solver=row
                else:blocked=row.get('reason','Previous case incomplete')
            audit['rows'].append(row);summarize(out,audit)
            if row['status']=='FAIL':raise RuntimeError(row.get('reason','Native failure'))
        summarize(out,audit)
        audit['solver_status']='PASS' if set(required_solver).issubset(audit['solver_completed_lengths']) else 'PARTIAL'
        passed=(set(required).issubset(r['length'] for r in audit['rows'] if r['status']=='PASS')
                and set(required).issubset(audit['hx_completed_lengths']) and audit['solver_status']=='PASS')
        audit['status']='PASS' if passed else 'PARTIAL';code=0 if passed else 2
        audit['qualification_tier']='required_physical_scale_and_solver' if passed else 'partial_required_physical_scale'
    except (TimeoutError,InterruptedError) as exc:code=2;audit.update(status='INCOMPLETE',failure=str(exc))
    except Exception as exc:code=1;audit.update(status='FAIL',failure='{}: {}'.format(type(exc).__name__,exc))
    finally:
        if any(r.get('solver_status')=='FAIL' for r in audit['rows']):audit['solver_status']='FAIL'
        elif audit['status']=='INCOMPLETE' and audit['solver_status']!='PASS':audit['solver_status']='PARTIAL'
        status.update(status=audit['status'],ended_utc=utc(),wall_seconds=time.monotonic()-started,runner_returncode=code,audit_status=audit['status'])
        for path in out.glob('L*-m3-*/*.bin'):path.unlink()
        dump(out/'job-status.json',status);summarize(out,audit)
        try:print('EVIDENCE '+str(archive(out)),flush=True)
        except Exception as exc:
            code=1;status.update(status='FAIL',audit_status='FAIL',runner_returncode=1,archive_error=str(exc));audit.update(status='FAIL',archive_error=str(exc));dump(out/'job-status.json',status);summarize(out,audit)
        print('ED2_LEX_SCALE_'+audit['status'],flush=True)
    return code


if __name__=='__main__':sys.exit(main())
