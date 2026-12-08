#!/usr/bin/env python3
"""Independent native v4 gate: exhaustive words, basis, phases, and physical H.

The oracle directly enumerates the original six-factor word set and raw bounded
occupations. It contains no Schreier transversals, signatures, or anchor pruning.
Python 3.6+ standard library suffices for the complete structural and matrix gate;
NumPy, when available, additionally checks every eigenvalue/eigenpair.
"""
from __future__ import print_function
import argparse
from collections import Counter
import cmath
import csv
from fractions import Fraction
import hashlib
from itertools import product
import json
import math
import os
from pathlib import Path
import random
import re
import shlex
import shutil
import struct
import subprocess
import time


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def fixture(name, caps, nmin, nmax, generators=None, periods=None, momenta=None):
    n=len(caps); identity=tuple(range(n+1))
    gs=list(generators or []); ls=list(periods or []); ms=list(momenta or [0]*len(gs))
    gs += [identity]*(6-len(gs));ls += [1]*(6-len(ls));ms += [0]*(6-len(ms))
    return dict(name=name,caps=list(caps),nmin=nmin,nmax=nmax,generators=gs,periods=ls,momenta=ms)


def cycle(n, sites=None):
    sites=list(range(1,n+1)) if sites is None else list(sites)
    p=list(range(n+1))
    for a,b in zip(sites,sites[1:]+sites[:1]):p[a]=b
    return tuple(p)


def reflection(n):
    return (0,)+tuple((-(s-1))%n+1 for s in range(1,n+1))


def cubic(L, symmetry='full_oh'):
    n=L**3
    def idx(x,y,z):return 1+x%L+L*(y%L+L*(z%L))
    xyz=[((s-1)%L,((s-1)//L)%L,(s-1)//(L*L)) for s in range(1,n+1)]
    fun=[lambda x,y,z:(x+1,y,z),lambda x,y,z:(x,y+1,z),lambda x,y,z:(x,y,z+1)]
    periods=[L]*3
    if symmetry=='full_oh':
        fun += [lambda x,y,z:(-y,x,z),lambda x,y,z:(x,-y,-z),lambda x,y,z:(-y,-z,-x)]
        periods += [4,2,6]
    elif symmetry=='reflections':
        fun += [lambda x,y,z:(-x,y,z),lambda x,y,z:(x,-y,z),lambda x,y,z:(x,y,-z)]
        periods += [2,2,2]
    return [(0,)+tuple(idx(*f(*s)) for s in xyz) for f in fun],periods


def conjugate(g,labels):
    out=[0]*len(g)
    for x in range(len(g)):out[labels[x]]=labels[g[x]]
    return tuple(out)


def cases():
    out=[]
    for n in [2,3,4,5,6,8]:
        for k in sorted(set([0,1,n//2,n-1])):
            out.append(fixture('cycle{}_k{}'.format(n,k),[1]*n,0,min(4,n),[cycle(n)],[n],[k]))
    for k in [0,4]:
        for parity in [0,1]:
            out.append(fixture('dihedral8_k{}_p{}'.format(k,parity),[1]*8,0,4,
                [cycle(8),reflection(8)],[8,2],[k,parity]))
    out.extend([
        fixture('mixed_nontransitive_cutoff',[1,2,1,2,1,2],0,4,[(0,3,4,5,6,1,2)],[3],[1]),
        fixture('mixed_nontransitive_fixed',[1,2,1,2,1,2],3,3,[(0,3,4,5,6,1,2)],[3],[2]),
        fixture('zero_capacity',[1,0,1,0,2,0],0,4,[(0,3,4,1,2,5,6)],[2],[0]),
        fixture('zero_capacity_phase',[1,0,1,0,2,0],0,4,[(0,3,4,1,2,5,6)],[2],[1]),
        fixture('spin1_chain6',[2]*6,0,3,[cycle(6)],[6],[1]),
        fixture('spin3half_chain4',[3]*4,0,4,[cycle(4)],[4],[2]),
        fixture('unequal_orbits',[2,1,2,1,2,0],0,4,[cycle(6,[1,3,5]),cycle(6,[2,4])],[3,2],[1,1]),
        fixture('S4',[2]*4,0,4,[(0,2,1,3,4),(0,2,3,1,4),cycle(4)],[2,3,4],[0,0,0]),
        fixture('S4_sign',[2]*4,0,4,[(0,2,1,3,4),(0,2,3,1,4),cycle(4)],[2,3,4],[1,0,2]),
        fixture('duplicate_words',[2]*4,0,3,[cycle(4),cycle(4)],[4,4],[1,1]),
        fixture('identity',[0,1,2,0,3],0,4),
        fixture('vacuum_only',[1]*4,0,0,[cycle(4)],[4],[0]),
        fixture('vacuum_forbidden',[1]*4,0,0,[cycle(4)],[4],[1]),
        fixture('empty_raw_space',[0]*4,1,3,[cycle(4)],[4],[0]),
    ])
    rng=random.Random(820617)
    for c in list(out):
        n=len(c['caps']);labels=list(range(1,n+1));rng.shuffle(labels);labels=[0]+labels
        caps=[0]*n
        for s in range(1,n+1):caps[labels[s]-1]=c['caps'][s-1]
        out.append(fixture(c['name']+'_relabelled',caps,c['nmin'],c['nmax'],
            [conjugate(g,labels) for g in c['generators']],c['periods'],c['momenta']))
    gs,ls=cubic(2)
    out.append(fixture('cubic2_full_oh',[1]*8,3,3,gs,ls,[1,1,1,0,0,0]))
    # The deliberately irregular seven-cycle has different lex/colex anchors.
    out.append(fixture('colex_anchor_counterexample',[1]*7,3,3,[(0,6,5,2,7,4,3,1)],[7],[0]))
    return out


def bounded_states(c):
    caps=c['caps'];nmin=c['nmin'];nmax=c['nmax'];states=[]
    tail=[0]*(len(caps)+1)
    for i in range(len(caps)-1,-1,-1):tail[i]=tail[i+1]+caps[i]
    def recurse(site,left,occupied):
        used=nmax-left
        if used+tail[site]<nmin:return
        if site==len(caps):
            if nmin<=used<=nmax:states.append((0,)*left+occupied)
            return
        for count in range(min(caps[site],left)+1):
            recurse(site+1,left-count,occupied+(site+1,)*count)
    recurse(0,nmax,())
    return sorted(states,key=lambda n:tuple(reversed(n)))


def image(p,n):return tuple(sorted(p[x] for x in n))


class WordOracle:
    def __init__(self,c):
        self.c=c;self.n=len(c['caps']);identity=tuple(range(self.n+1));self.words=[]
        powers=[]
        for g,L in zip(c['generators'],c['periods']):
            require(sorted(g)==list(identity) and g[0]==0,'invalid oracle permutation')
            require(all(c['caps'][s-1]==c['caps'][g[s]-1] for s in range(1,self.n+1)),'oracle capacity mismatch')
            p=identity;ps=[]
            for k in range(L):p=tuple(g[x] for x in p);ps.append(p)
            require(p==identity,'oracle period not closing');powers.append(ps)
        unique={}
        for revell in product(*[range(1,L+1) for L in reversed(c['periods'])]):
            ell=tuple(reversed(revell));p=identity
            for j in reversed(range(6)):p=tuple(powers[j][ell[j]-1][x] for x in p)
            q=sum((Fraction(m*i,L) for m,i,L in zip(c['momenta'],ell,c['periods'])),Fraction())%1
            self.words.append((p,q,ell))
            if p in unique:require(unique[p][0]==q,'inconsistent oracle word phase')
            else:unique[p]=(q,ell)
        self.group=[(p,qell[0]) for p,qell in unique.items()]
        counts=Counter(p for p,q,e in self.words)
        require(len(set(counts.values()))==1,'nonuniform oracle word multiplicity')
        require(all(tuple(g[x] for x in p) in unique for p in unique for g in c['generators']),
            'word set fails independent group closure')
        self.multiplicity=next(iter(counts.values()))
        self.order=len(unique);self.word_count=len(self.words)
        self.orbit_min=[0]+[min(p[s] for p in unique) for s in range(1,self.n+1)]
        self.cache={}

    def inspect(self,n,order='lex'):
        key=(n,order)
        if key in self.cache:return self.cache[key]
        images=[(image(p,n),q,ell) for p,q,ell in self.words]
        index=(lambda v:v[0]) if order=='lex' else (lambda v:tuple(reversed(v[0])))
        best=min(images,key=index)[0]
        stabilizers=[q for p,q in self.group if image(p,n)==n]
        allowed=all(q==0 for q in stabilizers)
        ro=self.multiplicity**2*self.order*len(stabilizers) if best==n and allowed else 0
        result=dict(best=best,allowed=allowed,ro=ro,
            phases={q for m,q,ell in images if m==best},stabilizer=len(stabilizers))
        self.cache[key]=result
        return result

    def check_ell(self,n,best,ell):
        require(all(1<=i<=L for i,L in zip(ell,self.c['periods'])),'ell outside supplied range')
        p=tuple(range(self.n+1))
        for j in reversed(range(6)):
            for k in range(ell[j]):p=tuple(self.c['generators'][j][x] for x in p)
        require(image(p,n)==best,'native ell does not transport input to native canonical state')
        return sum((Fraction(m*i,L) for m,i,L in zip(self.c['momenta'],ell,self.c['periods'])),Fraction())%1


def clean_env(threads=1,limit=None,extra=None):
    env={k:v for k,v in os.environ.items() if not k.startswith('ED2_')}
    env.update(OMP_NUM_THREADS=str(threads),OMP_THREAD_LIMIT=str(limit or threads),OMP_DYNAMIC='FALSE',
        OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    env.update(extra or {})
    return env


def run(exe,text,path,threads=1,limit=None,extra=None,args=None,timeout=120):
    path.mkdir(parents=True,exist_ok=True)
    (path/'input.txt').write_text(text)
    result=subprocess.run([str(exe)]+list(args or []),input=text.encode(),cwd=str(path),
        env=clean_env(threads,limit,extra),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=timeout)
    (path/'stdout.log').write_bytes(result.stdout)
    return result


def group_input(c,states,repetitions=1,limits=None):
    limits=limits or {};n=len(c['caps'])
    lines=['{} {} {} {} {} {} {}'.format(n,c['nmax'],len(states),repetitions,
        limits.get('max_words',200000),limits.get('max_stabilizer',4096),limits.get('max_table_bytes',268435456))]
    lines += [' '.join(map(str,c[k])) for k in ['periods','momenta','caps']]
    lines += [' '.join(map(str,g)) for g in c['generators']]
    if c['nmax']>0:lines += [' '.join(map(str,n)) for n in states]
    return '\n'.join(lines)+'\n'


def basis_input(c,ham=None,lane='full'):
    lines=['{} {} {}'.format(len(c['caps']),c['nmin'],c['nmax'])]
    lines += [' '.join(map(str,c[k])) for k in ['periods','momenta','caps']]
    lines += [' '.join(map(str,g)) for g in c['generators']]
    if ham is None:lines.append('0')
    else:
        cache={'ondemand':0,'half':ham['dimension']//2,'full':-1,'csr':-1,'direct':-1}[lane]
        lines += ['1','{} {} {}'.format(len(ham['one']),len(ham['two']),cache)]
        lines += [' '.join(map(str,row)) for row in ham['one']+ham['two']]
    return '\n'.join(lines)+'\n'


def from_bits(text):return struct.unpack('>d',bytes.fromhex(text))[0]


def check_group(path,c,states,oracle):
    log=(path/'stdout.log').read_text()
    prepared=re.search(r'^PREPARED\s+(\d+)\s+(\d+)\s+(\d+)',log,re.M)
    require(prepared is not None,'native prepare did not succeed')
    require(int(prepared.group(1))==oracle.order,'group order mismatch')
    require(int(prepared.group(2))==oracle.word_count,'word count mismatch')
    native_min=list(map(int,re.search(r'^ORBIT_MIN(.*)$',log,re.M).group(1).split()))
    require(native_min==oracle.orbit_min,'point orbit minima mismatch')
    lines=(path/'lex.dat').read_text().splitlines()
    require(len(lines)==len(states),'native group query count mismatch')
    for k,(line,n) in enumerate(zip(lines,states)):
        parts=line.split();idx=int(parts[0]);ro=float(parts[1]);ell=tuple(map(int,parts[2:8]));best=tuple(map(int,parts[8:]))
        expected=oracle.inspect(n)
        require(idx==k+1 and best==expected['best'],(c['name'],n,'canonical mismatch',best,expected['best']))
        require(ro==float(expected['ro']),(c['name'],n,'normalization',ro,expected['ro']))
        q=oracle.check_ell(n,best,ell)
        require(q in expected['phases'],'native transporter has wrong character')
        if n==best:require(ell==tuple(c['periods']),'canonical input must prefer identity operation')
    return dict(raw_states=len(states),group_order=oracle.order,word_count=oracle.word_count,
        native_table_bytes=int(prepared.group(3)),data_sha256=sha(path/'lex.dat'))


def read_basis(path):
    return [(int(v[0]),from_bits(v[1])) for v in (line.split() for line in (path/'basis.dat').read_text().splitlines())]


def check_basis(path,c,states,oracle,order='lex'):
    ranks={n:i+1 for i,n in enumerate(states)}
    expected=[(i+1,math.sqrt(oracle.inspect(n,order)['ro'])) for i,n in enumerate(states)
        if oracle.inspect(n,order)['ro']]
    actual=read_basis(path)
    require([i for i,r in actual]==[i for i,r in expected],(c['name'],order,'basis ranks differ'))
    for (i,r),(j,e) in zip(actual,expected):require(abs(r-e)<2e-12*max(1,e),'basis normalization differs')
    raw_lines=(path/'raw.dat').read_text().splitlines()
    rep_lines=(path/'representative.dat').read_text().splitlines()
    require(len(raw_lines)==len(rep_lines)==len(states),'raw or representative output count differs')
    for i,(n,line,repline) in enumerate(zip(states,raw_lines,rep_lines)):
        parts=line.split();ro=from_bits(parts[1]);raw=tuple(map(int,parts[2:]));e=oracle.inspect(n,order)
        require(int(parts[0])==i+1 and raw==n,'native raw ranking differs from Cartesian oracle')
        require(abs(ro-e['ro'])<3e-12*max(1,e['ro']),'native raw checkstate differs')
        pp=list(map(int,repline.split()));rank,t=pp[:2];ell=tuple(pp[2:8]);best=tuple(pp[8:])
        require(rank==i+1 and t==ranks[e['best']] and best==e['best'],(c['name'],n,'representative rank',pp,e))
        oracle.check_ell(n,best,ell)
        if n==best:require(ell==tuple(c['periods']),'representative identity preference differs')
    return dict(raw_states=len(states),basis_dimension=len(actual),
        fingerprints={name:sha(path/name) for name in ['basis.dat','raw.dat','representative.dat']})


def compile_driver(source,out,fc,driver,group_only=False):
    out.mkdir(parents=True,exist_ok=True);modulefiles=['lex_symmetry.f90'] if group_only else [
        'input_param.f90','lex_symmetry.f90','state_lists.f90','ham2vec.f90']
    if not group_only and (source/'ed2_kinds.f90').exists():modulefiles.insert(0,'ed2_kinds.f90')
    if not (source/'lex_symmetry.f90').exists():modulefiles.remove('lex_symmetry.f90')
    exe=out/'driver'
    command=shlex.split(fc)+['-O2','-fopenmp','-fcheck=all','-fbacktrace','-finit-integer=-991']
    command += [str(source/f) for f in modulefiles]+[str(driver),'-o',str(exe)]
    (out/'compile_command.json').write_text(json.dumps(command,indent=2)+'\n')
    result=subprocess.run(command,cwd=str(out),stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    (out/'compile.log').write_bytes(result.stdout)
    require(result.returncode==0,'Compile failed: '+str(out/'compile.log'))
    return exe


def group_guards(exe,out):
    valid=cycle(4)
    items=[
        ('nonclosing_period',fixture('x',[1]*4,0,1,[valid],[3]),{}),
        ('nonzero_padding',fixture('x',[1]*3,0,1,[(1,0,2,3)],[2]),{}),
        ('nonpermutation',fixture('x',[1]*3,0,1,[(0,2,2,3)],[2]),{}),
        ('capacity_mismatch',fixture('x',[1,2,1,2],0,1,[valid],[4]),{}),
        ('nonclosed_word_set',fixture('x',[1]*3,0,1,[(0,2,1,3),(0,1,3,2)],[2,2]),{}),
        ('duplicate_character',fixture('x',[1]*4,0,1,[valid,valid],[4,4],[0,1]),{}),
        ('dihedral_character',fixture('x',[1]*8,0,1,[cycle(8),reflection(8)],[8,2],[1,0]),{}),
        ('nonuniform_words',fixture('x',[1]*3,0,1,[(0,2,1,3),(0,1,3,2),(0,3,2,1)],[2,2,2]),{}),
        ('word_budget',fixture('x',[1]*4,0,1,[valid],[4]),{'max_words':3}),
        ('table_budget',fixture('x',[1]*4,0,1,[valid],[4]),{'max_table_bytes':40}),
        ('stabilizer_budget',fixture('x',[1]*4,0,1,[(0,2,1,3,4),(0,2,3,1,4),valid],[2,3,4]),{'max_stabilizer':4}),
        ('invalid_budget',fixture('x',[1]*4,0,1,[valid],[4]),{'max_words':0}),
    ]
    rows=[]
    for name,c,limits in items:
        path=out/name;result=run(exe,group_input(c,[],limits=limits),path)
        require(result.returncode==0 and b'REJECT ' in result.stdout,'Expected certificate rejection: '+name)
        rows.append(dict(case=name,status='PASS_REJECT',reason=result.stdout.decode().strip()))
    return rows


def lane_env(lane):
    if lane=='csr':return {'ED2_CSR_COMPLEX_CACHE':'1','ED2_CSR_RELEASE_PADDED_CACHE':'1'}
    if lane=='direct':return {'ED2_CSR_COMPLEX_CACHE':'1','ED2_CSR_RELEASE_PADDED_CACHE':'1','ED2_CSR_DIRECT_BUILD':'1'}
    return {}


def physics_cases():
    out=[]
    c=fixture('chain6_complex_momentum',[1]*6,2,2,[cycle(6)],[6],[1])
    out.append((c,[],[(a,a%6+1,1.,1.,.73,0.,0.,.17,0.,0.,0.) for a in range(1,7)]))
    c=fixture('chain8_reflection_odd',[1]*8,3,3,[cycle(8),reflection(8)],[8,2],[4,1])
    out.append((c,[],[(a,a%8+1,1.,1.,1.,0.,0.,0.,0.,0.,0.) for a in range(1,9)]))
    c=fixture('mixed6_complex_cutoff',[1,2,1,2,1,2],0,3,[(0,3,4,5,6,1,2)],[3],[1])
    out.append((c,[(a,.17,-.09,.12) for a in range(1,7)],
        [(a,a%6+1,.9,1.1,.71,.12,-.05,.07,.04,.02,-.03) for a in range(1,7)]))
    c=fixture('zero_cap_nontransitive',[1,0,1,0,2,0],0,3,[(0,3,4,1,2,5,6)],[2],[0])
    out.append((c,[(a,.21,.13,.04) for a in [1,3,5]],
        [(a,5,1.,.8,.63,.0,.0,.0,.12,.07,.02) for a in [1,3]]))
    c=fixture('S4_full_mixed',[2]*4,0,3,[(0,2,1,3,4),(0,2,3,1,4),cycle(4)],[2,3,4],[0,0,0])
    out.append((c,[(a,.11,.07,-.05) for a in range(1,5)],
        [(a,b,.9,1.1,.8,.0,.0,.0,.08,-.02,.04) for a in range(1,5) for b in range(a+1,5)]))
    return out


def raw_hamiltonian(c,states,one,two):
    """Product-spin operators on occupation counts, independent of ED2 row code."""
    nsites=len(c['caps']);lookup={n:i for i,n in enumerate(states)};d=len(states)
    H=[[0j]*d for _ in range(d)]
    occ=[tuple(n.count(s) for s in range(1,nsites+1)) for n in states]
    occindex={n:i for i,n in enumerate(occ)}
    def op(n,site,axis):
        site-=1;m=n[site];cap=c['caps'][site]
        if axis==2:return [(n,.5*cap-m)]
        result=[]
        if m>0:
            nn=list(n);nn[site]-=1
            result.append((tuple(nn),.5*math.sqrt(m*(cap-m+1))*(1 if axis==0 else -1j)))
        if m<cap:
            nn=list(n);nn[site]+=1
            result.append((tuple(nn),.5*math.sqrt((m+1)*(cap-m))*(1 if axis==0 else 1j)))
        return result
    for col,n in enumerate(occ):
        for row in one:
            for axis,h in enumerate(row[1:]):
                for dst,z in op(n,row[0],axis):
                    target=occindex.get(dst)
                    if target is not None:H[target][col]+=h*z
        for row in two:
            a,b=row[:2];jx,jy,jz,dx,dy,dz,gx,gy,gz=row[2:]
            terms=[(0,0,jx),(1,1,jy),(2,2,jz),(1,2,dx+gx),(2,1,-dx+gx),
                   (2,0,dy+gy),(0,2,-dy+gy),(0,1,dz+gz),(1,0,-dz+gz)]
            for ax,bx,coup in terms:
                if not coup:continue
                for middle,cz in op(n,b,bx):
                    for dst,az in op(middle,a,ax):
                        target=occindex.get(dst)
                        if target is not None:H[target][col]+=coup*cz*az
    return H


def projected_columns(oracle,states,ranks):
    index={n:i for i,n in enumerate(states)};cols=[]
    for rank in ranks:
        r=states[rank-1];values={}
        for p,q in oracle.group:
            dst=index[image(p,r)];values[dst]=values.get(dst,0j)+cmath.exp(-2j*math.pi*float(q))
        norm=math.sqrt(sum(abs(z)**2 for z in values.values()))
        require(norm>1e-10,'oracle projected column vanished')
        cols.append({i:z/norm for i,z in values.items() if abs(z)>1e-14})
    return cols


def project(H,cols):
    return [[sum(zi.conjugate()*H[i][j]*zj for i,zi in a.items() for j,zj in b.items())
        for b in cols] for a in cols]


def maxdiff(A,B):
    return max([abs(a-b) for rowa,rowb in zip(A,B) for a,b in zip(rowa,rowb)] or [0.])


def run_physics(exe,out):
    rows=[]
    try:import numpy as np
    except ImportError:np=None
    for c,one,two in physics_cases():
        oracle=WordOracle(c);states=bounded_states(c);raw=raw_hamiltonian(c,states,one,two)
        modes={}
        for order in ['colex','lex']:
            dimension=sum(bool(oracle.inspect(n,order)['ro']) for n in states)
            require(dimension>0,'empty physics fixture')
            expected=None
            for lane in ['ondemand','half','full','csr','direct']:
                path=out/c['name']/order/lane
                env=lane_env(lane);env['ED2_REPRESENTATIVE']=order
                proc=run(exe,basis_input(c,dict(one=one,two=two,dimension=dimension),lane),path,threads=4,extra=env)
                require(proc.returncode==0,'native Hamiltonian failed: '+str(path))
                info=check_basis(path,c,states,oracle,order)
                ranks=[r for r,w in read_basis(path)];cols=projected_columns(oracle,states,ranks)
                if expected is None:expected=project(raw,cols)
                actual=[[0j]*dimension for _ in range(dimension)];cache=[[0j]*dimension for _ in range(dimension)]
                for line in (path/'hamiltonian.dat').read_text().splitlines():
                    vv=line.split();i,j=map(int,vv[:2]);xr,xi,yr,yi=map(float,vv[2:])
                    actual[i-1][j-1]=complex(xr,xi);cache[i-1][j-1]=complex(yr,yi)
                direct_error=maxdiff(actual,expected);cache_error=maxdiff(cache,expected)
                require(max(direct_error,cache_error)<3e-11,(c['name'],order,lane,'matrix mismatch',direct_error,cache_error))
                rows.append(dict(case=c['name'],convention=order,lane=lane,raw_dimension=len(states),
                    projected_dimension=dimension,status='PASS',dense_matrix_error=direct_error,cached_matrix_error=cache_error))
                modes[order]=(actual,cols,ranks)
        A,Qc,rc=modes['colex'];B,Ql,rl=modes['lex'];d=len(A)
        # Native ell gives the exact phase for the colex->lex monomial map.
        V=[[0j]*d for _ in range(d)];li={states[r-1]:j for j,r in enumerate(rl)}
        rep_lines=(out/c['name']/'lex'/'full'/'representative.dat').read_text().splitlines()
        for i,rank in enumerate(rc):
            native=list(map(int,rep_lines[rank-1].split()));ell=native[2:8];best=tuple(native[8:])
            q=oracle.check_ell(states[rank-1],best,ell);V[i][li[best]]=cmath.exp(2j*math.pi*float(q))
        mapping_error=0.
        for i in range(d):
            nonzero=[(j,z) for j,z in enumerate(V[i]) if z]
            require(len(nonzero)==1,'monomial map not a permutation')
            j,z=nonzero[0]
            for x in set(Qc[i])|set(Ql[j]):mapping_error=max(mapping_error,abs(Ql[j].get(x,0)-z*Qc[i].get(x,0)))
        require(mapping_error<3e-12,'native phase monomial map differs from physical columns')
        eig={}
        if np is not None:
            aa=np.asarray(A);bb=np.asarray(B);vv=np.asarray(V)
            ew,ev=np.linalg.eigh(aa);ewb=np.linalg.eigvalsh(bb);mapped=vv.conj().T@ev
            eig=dict(all_eigenvalue_max=float(np.max(np.abs(ew-ewb))),
                all_eigenvector_residual_max=float(np.max(np.abs(bb@mapped-mapped*ew))))
            require(max(eig.values())<3e-11,'native full eigenpair mapping failed')
        rows.append(dict(case=c['name'],convention='mapped',status='PASS',basis_mapping_max=mapping_error,
            eigensolver='numpy' if np is not None else 'not installed; full native matrices verified',**eig))
    return rows


def run_marshall_start(exe,out):
    """Identical physical initial vector across conventions and symmetry tiers."""
    rows=[];L=2;n=L**3
    def sigma(state):
        parity=sum((s-1)%L+((s-1)//L)%L+(s-1)//(L*L) for s in state if s)%2
        return -1. if parity else 1.
    for symmetry in ['translation','reflections','full_oh']:
        gs,periods=cubic(L,symmetry)
        c=fixture('marshall_'+symmetry,[1]*n,3,3,gs,periods,[L//2]*3+[0]*(len(gs)-3))
        oracle=WordOracle(c);states=bounded_states(c)
        expected=[sigma(s)/math.sqrt(len(states)) for s in states]
        for convention in ['colex','lex']:
            path=out/symmetry/convention
            proc=run(exe,basis_input(c),path,threads=4,extra={'ED2_REPRESENTATIVE':convention})
            require(proc.returncode==0,'Marshall basis construction failed')
            basis=read_basis(path);cols=projected_columns(oracle,states,[r for r,w in basis])
            start=[sigma(states[rank-1])/weight for rank,weight in basis]
            norm=math.sqrt(sum(x*x for x in start));start=[x/norm for x in start]
            raw=[0j]*len(states)
            for coeff,col in zip(start,cols):
                for i,z in col.items():raw[i]+=coeff*z
            error=max(abs(a-b) for a,b in zip(raw,expected))
            require(error<3e-13,'Native Marshall start does not reconstruct common raw vector')
            rows.append(dict(symmetry=symmetry,convention=convention,N=n,n=3,status='PASS',
                raw_dimension=len(states),basis_dimension=len(basis),word_multiplicity=oracle.multiplicity,
                common_raw_vector_error=error,formula='sigma(representative)/list_r, then unit normalization'))
    return rows


def run_provenance(exe,out):
    c=fixture('checkpoint',[1]*7,3,3,[(0,6,5,2,7,4,3,1)],[7],[0]);rows=[];saved={}
    for convention in ['colex','lex']:
        path=out/('write_'+convention)
        proc=run(exe,basis_input(c),path,extra={'ED2_REPRESENTATIVE':convention},args=['write'])
        require(proc.returncode==0 and (path/'basis.bin').exists(),'Provenance write failed')
        saved[convention]=(path/'basis.bin').read_bytes()
        rows.append(dict(case='write_'+convention,status='PASS',metadata_sha256=sha(path/'basis.bin')))
    checks=[('same_colex','colex','colex','',True),('same_lex','lex','lex','',True),
        ('lex_reads_colex','lex','colex','',False),('colex_reads_lex','colex','lex','',False),
        ('legacy_colex_absent','colex',None,'',True),('lex_absent','lex',None,'',False)]
    checks += [('lex_mutated_'+field,'lex','lex',field,False) for field in ['rank','norm','spin','caps','generator','sector']]
    checks += [('lex_bad_header','lex','bad_header','',False),('lex_truncated','lex','truncated','',False)]
    for name,convention,source,mutation,succeeds in checks:
        path=out/name;path.mkdir(parents=True,exist_ok=True)
        if source:
            data=saved.get(source,saved['lex'])
            if source=='bad_header':data=data[:4]+b'X'+data[5:]
            if source=='truncated':data=data[:80]
            (path/'basis.bin').write_bytes(data)
        proc=run(exe,basis_input(c),path,extra={'ED2_REPRESENTATIVE':convention},args=['verify',mutation])
        require((proc.returncode==0)==succeeds,'Unexpected provenance outcome '+name)
        if succeeds:require(b'PROVENANCE_TEST_PASS' in proc.stdout,'Provenance pass marker missing')
        else:require(b'wavefunction' in proc.stdout.lower() or b'Wavefunction' in proc.stdout,'Provenance diagnostic missing')
        rows.append(dict(case=name,status='PASS' if succeeds else 'PASS_REJECT'))
    return rows


def run_checkpoints(exe,out):
    """Exercise actual multi-vector writes/reads, including partial replacement."""
    base=fixture('checkpoint',[1]*7,3,3,[(0,6,5,2,7,4,3,1)],[7],[0])
    other=fixture('checkpoint_changed_basis',[1]*7,3,3,[cycle(7)],[7],[0])
    small=fixture('checkpoint_single_coordinate',[1]*2,1,1,[cycle(2)],[2],[0])
    rows=[];step_counts={}
    def step(path,c,convention,command,index=1,succeeds=True,label=None):
        key=str(path);number=step_counts.get(key,0)+1;step_counts[key]=number
        result=run(exe,basis_input(c),path,extra={'ED2_REPRESENTATIVE':convention},args=[command,str(index)])
        label=label or '{}_{}_{}'.format(convention,command,index)
        prefix='{:02d}_{}'.format(number,label)
        (path/'stdout.log').rename(path/(prefix+'.log'))
        (path/'input.txt').rename(path/(prefix+'.input'))
        require((result.returncode==0)==succeeds,('Unexpected actual checkpoint outcome',str(path),label,result.returncode))
        if succeeds:require(b'CHECKPOINT_TEST_PASS' in result.stdout,'Actual checkpoint pass marker missing')
        else:require(b'wavefunction' in result.stdout.lower() or b'checkpoint' in result.stdout.lower(),
            'Actual checkpoint rejection missing a useful diagnostic')
        rows.append(dict(case=path.name,step=label,status='PASS' if succeeds else 'PASS_REJECT'))
    for convention in ['colex','lex']:
        path=out/('same_'+convention)
        step(path,base,convention,'write')
        step(path,base,convention,'read',1)
        step(path,base,convention,'read',2)
        # Per-vector certification remains sufficient without a mutable sidecar.
        if (path/'basis.bin').exists():(path/'basis.bin').unlink()
        step(path,base,convention,'read',2,label='read_without_global_sidecar')
    for source,target in [('colex','lex'),('lex','colex')]:
        path=out/('partial_'+source+'_to_'+target)
        step(path,base,source,'write')
        step(path,base,target,'write_one',1)
        step(path,base,target,'read',1)
        step(path,base,target,'read',2,False,label='reject_stale_vector2')
    path=out/'partial_lex_changed_basis'
    step(path,base,'lex','write')
    step(path,other,'lex','write_one',1)
    step(path,other,'lex','read',1)
    step(path,other,'lex','read',2,False,label='reject_stale_same_convention_vector2')
    for c in [base,small]:
        path=out/('legacy_'+c['name'])
        step(path,c,'colex','legacy')
        step(path,c,'colex','read',2)
        step(path,c,'lex','read',2,False,label='reject_untagged_lex')
    for kind in ['metadata','payload']:
        path=out/('truncated_'+kind)
        step(path,base,'lex','write')
        file=path/'wf2.bin';data=file.read_bytes()
        file.write_bytes(data[:64] if kind=='metadata' else data[:-5])
        step(path,base,'lex','read',2,False,label='reject_truncated_'+kind)
    return rows


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',required=True,type=Path,help='Directory containing production .f90 files')
    ap.add_argument('--baseline','--baseline-source',dest='baseline',type=Path,help='Frozen v3 source dir for bitwise default comparison')
    ap.add_argument('--output','--out',dest='output',required=True,type=Path)
    ap.add_argument('--fc',default='gfortran')
    ap.add_argument('--only',default='')
    ap.add_argument('--group-only',action='store_true')
    args=ap.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=True);start=time.time()
    here=Path(__file__).resolve().parent;source=args.source.resolve();snap=out/'source_snapshot';snap.mkdir(exist_ok=True)
    wanted=['ed2_kinds.f90','input_param.f90','lex_symmetry.f90','state_lists.f90','ham2vec.f90']
    for file in wanted:
        if (source/file).exists():shutil.copyfile(str(source/file),str(snap/file))
    group_exe=compile_driver(snap,out/'build_group',args.fc,here/'lex_driver.f90',True)
    basis_exe=None if args.group_only else compile_driver(snap,out/'build_basis',args.fc,here/'basis_driver.f90')
    baseline_exe=None
    if args.baseline and not args.group_only:
        baseline_exe=compile_driver(args.baseline.resolve(),out/'build_baseline',args.fc,here/'basis_driver.f90')
    fixtures=cases();fixtures=[c for c in fixtures if args.only in c['name']]
    (out/'cases.json').write_text(json.dumps(fixtures,indent=2)+'\n')
    rows=[];failures=[];physics=[];guards=[];stress=[];marshall=[];provenance=[];checkpoints=[]
    for c in fixtures:
        try:
            states=bounded_states(c);oracle=WordOracle(c)
            for name,threads,limit,repeats in [('t1',1,1,1),('t4_limited2_reinit',4,2,2)]:
                path=out/'group'/c['name']/name
                proc=run(group_exe,group_input(c,states,repeats),path,threads,limit)
                require(proc.returncode==0,'Native group process failed: '+str(path))
                rows.append(dict(case=c['name'],kind='group',mode=name,status='PASS',**check_group(path,c,states,oracle)))
            if basis_exe is not None:
                has_basis=any(oracle.inspect(n)['ro'] for n in states)
                prior=None
                for name,threads,limit,extra,cmdargs in [
                    ('lex_t1',1,1,{},[]),('lex_t4',4,4,{},[]),
                    ('lex_limited_chunk17_reinit',4,2,{'ED2_BASIS_CHUNK':'17'},['--repeat-setup'])]:
                    env=dict(extra,ED2_REPRESENTATIVE='lex');path=out/'basis'/c['name']/name
                    proc=run(basis_exe,basis_input(c),path,threads,limit,env,cmdargs)
                    if not has_basis:
                        require(proc.returncode!=0,'Empty projected space unexpectedly succeeded')
                        require(b'empty' in proc.stdout.lower() or b'THS' in proc.stdout,'Empty rejection missing useful diagnostic')
                        rows.append(dict(case=c['name'],kind='basis',mode=name,status='PASS_EMPTY',raw_states=len(states)))
                        continue
                    require(proc.returncode==0,'Native basis failed: '+str(path))
                    info=check_basis(path,c,states,oracle)
                    if prior is None:prior=info['fingerprints']
                    require(info['fingerprints']==prior,'Lex output changed across teams/chunk/reinit')
                    rows.append(dict(case=c['name'],kind='basis',mode=name,status='PASS',**info))
                if baseline_exe is not None:
                    fingerprints=[]
                    for name,exe in [('frozen_v3',baseline_exe),('default_v4',basis_exe)]:
                        path=out/'default'/c['name']/name;proc=run(exe,basis_input(c),path)
                        if not has_basis:
                            require(proc.returncode!=0,'Empty baseline unexpectedly succeeded');fingerprints.append(None)
                        else:
                            require(proc.returncode==0,'Default source failed: '+str(path))
                            info=check_basis(path,c,states,oracle,'colex');fingerprints.append(info['fingerprints'])
                    require(fingerprints[0]==fingerprints[1],'Default v4 differs bitwise from frozen v3')
                    rows.append(dict(case=c['name'],kind='default',mode='v3_v4',status='PASS',raw_states=len(states)))
            print('PASS',c['name'],len(states),'raw states',flush=True)
        except Exception as e:
            failures.append(dict(case=c['name'],error=str(e)));print('FAIL',c['name'],str(e),flush=True)
    if not args.only:
        try:guards=group_guards(group_exe,out/'guards')
        except Exception as e:failures.append(dict(case='guards',error=str(e)))
        try:
            reinit_exe=compile_driver(snap,out/'build_reinitialize',args.fc,here/'reinitialize_driver.f90',True)
            proc=run(reinit_exe,'',out/'reinitialize')
            require(proc.returncode==0 and b'CROSS_SIZE_REINITIALIZATION_PASS' in proc.stdout,
                'Cross-size valid-failed-valid group reinitialization failed')
            stress.append(dict(case='cross_size_valid_failed_valid',preparations=36,status='PASS'))
        except Exception as e:failures.append(dict(case='reinitialization',error=str(e)))
        if basis_exe is not None:
            try:physics=run_physics(basis_exe,out/'physics')
            except Exception as e:failures.append(dict(case='physics',error=str(e)))
            try:marshall=run_marshall_start(basis_exe,out/'marshall_start')
            except Exception as e:failures.append(dict(case='marshall_start',error=str(e)))
            try:
                prov_exe=compile_driver(snap,out/'build_provenance',args.fc,here/'provenance_driver.f90')
                provenance=run_provenance(prov_exe,out/'provenance')
            except Exception as e:failures.append(dict(case='provenance',error=str(e)))
            try:
                checkpoint_exe=compile_driver(snap,out/'build_checkpoints',args.fc,here/'checkpoint_driver.f90')
                checkpoints=run_checkpoints(checkpoint_exe,out/'checkpoints')
            except Exception as e:failures.append(dict(case='actual_checkpoints',error=str(e)))
    expected_modes=2 if args.group_only else (6 if baseline_exe else 5)
    expected=len(fixtures)*expected_modes
    if len(rows)!=expected:failures.append(dict(case='coverage',error='Expected {} case executions, found {}'.format(expected,len(rows))))
    audit=dict(schema='ed2_lex_v4_native_gate_v1',status='PASS' if not failures else 'FAIL',
        cases=len(fixtures),expected_case_executions=expected,completed_case_executions=len(rows),
        distinct_raw_state_contexts=sum(len(bounded_states(c)) for c in fixtures),
        rows=rows,guards=guards,stress=stress,physics=physics,marshall_start=marshall,provenance=provenance,
        actual_checkpoints=checkpoints,
        failures=failures,elapsed_seconds=time.time()-start,
        source_sha256={f:sha(snap/f) for f in wanted if (snap/f).exists()},
        harness_sha256={f:sha(here/f) for f in ['validate_v4.py','basis_driver.f90','lex_driver.f90',
            'provenance_driver.f90','reinitialize_driver.f90','checkpoint_driver.f90']},
        compiler=subprocess.check_output(shlex.split(args.fc)+['--version']).decode().splitlines()[0],
        flags=['-O2','-fopenmp','-fcheck=all','-fbacktrace','-finit-integer=-991'])
    (out/'audit.json').write_text(json.dumps(audit,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:audit[k] for k in ['status','cases','expected_case_executions','completed_case_executions',
        'distinct_raw_state_contexts','failures','elapsed_seconds']},indent=2),flush=True)
    raise SystemExit(0 if not failures else 1)


if __name__=='__main__':main()
