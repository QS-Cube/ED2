#!/usr/bin/env python3
"""Independent bounded-occupation and ordered-word basis regression.
Run with a GNU Fortran compiler; compares reference, auto, pruned and
indexed modes in one build, including parallel and repeated setup.
"""
import argparse
import cmath
from fractions import Fraction
import itertools
import json
import math
import os
from pathlib import Path
import random
import shlex
import struct
import subprocess
import tempfile

def identity(n):
    return tuple(range(n + 1))


def permutation(n, fun):
    return (0,) + tuple(fun(i) for i in range(1, n + 1))


def case(name, caps, low, high, generators=(), periods=(), momenta=()):
    n = len(caps)
    gens = list(generators) + [identity(n)] * (6 - len(generators))
    lens = list(periods) + [1] * (6 - len(periods))
    ms = list(momenta) + [0] * (6 - len(momenta))
    return dict(name=name, caps=list(caps), low=low, high=high,
                generators=[list(g) for g in gens], periods=lens, momenta=ms)


def chain(name, n, low, high, m=0, reflect=False, odd=False, mixed=False):
    step = 2 if mixed else 1
    trans = permutation(n, lambda i: (i - 1 + step) % n + 1)
    ref = permutation(n, lambda i: (-(i - 1)) % n + 1)
    gens = [trans]
    lens = [n // step]
    ms = [m]
    if reflect:
        gens += [identity(n)] * 4 + [ref]
        lens += [1] * 4 + [2]
        ms += [0] * 4 + [int(odd)]
    caps = [1 + (i % 2) if mixed else 1 for i in range(n)]
    return case(name, caps, low, high, gens, lens, ms)


def cubic(name, length, number, symmetry, corner=False, odd_ref=False,
          a2=False, ungerade=False):
    n = length ** 3
    def index(x, y, z):
        return 1 + x % length + length * (y % length + length * (z % length))
    def p(fun):
        ans = [0]
        for j in range(n):
            x, y, z = j % length, (j // length) % length, j // length ** 2
            ans.append(index(*fun(x, y, z)))
        return tuple(ans)
    gens = [p(lambda x,y,z:(x+1,y,z)), p(lambda x,y,z:(x,y+1,z)),
            p(lambda x,y,z:(x,y,z+1))]
    lens = [length] * 3
    ms = [length // 2 if corner else 0] * 3
    if symmetry == 'reflections':
        gens += [p(lambda x,y,z:(-x,y,z)), p(lambda x,y,z:(x,-y,z)),
                 p(lambda x,y,z:(x,y,-z))]
        lens += [2,2,2]
        ms += [int(odd_ref),0,0]
    elif symmetry == 'full_oh':
        gens += [p(lambda x,y,z:(-y,x,z)), p(lambda x,y,z:(x,-y,-z)),
                 p(lambda x,y,z:(-y,-z,-x))]
        lens += [4,2,6]
        ms += [2 if a2 else 0,0,3 if ungerade else 0]
    return case(name, [1] * n, number, number, gens, lens, ms)


def relabel(c, seed):
    c = json.loads(json.dumps(c))
    n = len(c['caps'])
    q = list(range(1, n+1))
    random.Random(seed).shuffle(q)
    q = [0] + q
    inv = [0] * (n+1)
    for i,j in enumerate(q):
        inv[j] = i
    c['generators'] = [[q[g[inv[j]]] for j in range(n+1)]
                        for g in c['generators']]
    c['caps'] = [c['caps'][inv[j]-1] for j in range(1,n+1)]
    c['name'] += '_relabelled'
    return c


def write_input(c, path):
    lines = ['{} {} {}'.format(len(c['caps']),c['low'],c['high'])]
    for values in [c['periods'],c['momenta'],c['caps']] + c['generators']:
        lines.append(' '.join(map(str,values)))
    path.write_text('\n'.join(lines)+'\n')


def bounded_states(c):
    n, high, low = len(c['caps']),c['high'],c['low']
    result = []
    def visit(site, left, occupied):
        if site == n:
            number = high - left
            if number >= low:
                result.append((0,)*left + tuple(occupied))
            return
        for count in range(min(left,c['caps'][site])+1):
            visit(site+1,left-count,occupied+[site+1]*count)
    visit(0,high,[])
    return sorted(result,key=lambda a:a[::-1])


def decode_hex(s):
    return struct.unpack('>d',bytes.fromhex(s))[0]


def words(c):
    """Enumerate six original exponents, slot 1 varying fastest."""
    n=len(c['caps']);powers=[]
    for g,L in zip(c['generators'],c['periods']):
        if sorted(g)!=list(range(n+1)) or g[0]!=0:
            raise AssertionError('Fixture permutation invalid')
        if any(c['caps'][i-1]!=c['caps'][g[i]-1] for i in range(1,n+1)):
            raise AssertionError('Fixture capacity preservation invalid')
        p=list(range(n+1));slot=[]
        for i in range(1,L+1):
            p=[g[j] for j in p];slot.append(tuple(p))
        if slot[-1]!=tuple(range(n+1)):
            raise AssertionError('Fixture declared period invalid')
        powers.append(slot)
    answer=[]
    for reverse in itertools.product(*[range(1,L+1) for L in c['periods'][::-1]]):
        ell=tuple(reverse[::-1]);p=tuple(range(n+1))
        for slot in range(5,-1,-1):p=tuple(powers[slot][ell[slot]-1][j] for j in p)
        phase=sum((Fraction(m*i,L) for m,i,L in zip(c['momenta'],ell,c['periods'])),Fraction(0))%1
        answer.append((p,ell,phase))
    return answer


def oracle(c):
    states=bounded_states(c);rank={state:i+1 for i,state in enumerate(states)}
    operations=words(c);expected=[]
    for s in states:
        best=s;ell=tuple(c['periods']);stabilizers=[]
        for p,exponents,phase in operations:
            image=tuple(sorted(p[j] for j in s))
            if image not in rank:raise AssertionError('Word left physical occupation space')
            if image[::-1]<best[::-1]:best=image;ell=exponents
            if image==s:stabilizers.append(phase)
        # The reference initializes ell at the identity exponents and updates
        # only on a strict smaller image. This handles stabilizer ties exactly.
        ro=0.0
        if best==s:
            counts={}
            for phase in stabilizers:counts[phase]=counts.get(phase,0)+1
            coef=sum(count*cmath.exp(-2j*math.pi*float(phase)) for phase,count in counts.items())
            ro=abs(coef)**2*len(operations)/len(stabilizers)
        expected.append(dict(rank=rank[best],ell=ell,state=best,ro=ro))
    return states, expected

def fixtures():
    return [case('identity', [1]*6, 0, 3),
            case('zero_caps', [1,0,2,0,1,0], 0, 4),
            case('vacuum', [0]*4, 0, 0),
            chain('phase_chain', 8, 1, 3, 1),
            chain('mixed_reflection', 8, 0, 4, 2, True, True, True),
            cubic('cubic_oh', 4, 1, 'full_oh', corner=True),
            relabel(cubic('cubic_oh', 4, 1, 'full_oh', corner=True), 20261206),
            cubic('cubic_reflections', 3, 2, 'reflections'),
            case('empty_sector', [1]*4, 0, 0,
                 [permutation(4, lambda i: i % 4 + 1)], [4], [1])]


def check(dest, states, targets):
    admitted = []
    lines = (dest/'raw.dat').read_text().splitlines()
    assert len(lines) == len(states)
    for i, (line, state, target) in enumerate(zip(lines, states, targets), 1):
        f = line.split()
        assert int(f[0]) == i and tuple(map(int, f[2:])) == state
        ro = decode_hex(f[1])
        assert math.isfinite(ro) and abs(ro-target['ro']) <= 1e-10+3e-12*target['ro']
        if target['ro'] > 1e-15:
            admitted.append(i)
    basis = [(int(a), decode_hex(b)) for a,b in
             (line.split() for line in (dest/'basis.dat').read_text().splitlines())]
    assert [i for i,r in basis] == admitted
    for i,r in basis:
        assert abs(r*r-targets[i-1]['ro']) <= 1e-10+3e-12*targets[i-1]['ro']
    lines = (dest/'representative.dat').read_text().splitlines()
    assert len(lines) == min(1025,len(states))
    for line in lines:
        f = list(map(int, line.split())); target = targets[f[0]-1]
        assert f[1] == target['rank'] and tuple(f[2:8]) == target['ell']
        assert tuple(f[8:]) == target['state']
    return tuple((dest/f).read_bytes() for f in ['raw.dat','basis.dat','representative.dat'])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, default=Path(__file__).resolve().parent.parent/'source')
    p.add_argument('--fc', default=os.environ.get('FC','gfortran'))
    args = p.parse_args()
    driver = Path(__file__).with_name('audit_basis_symmetry_driver.f90').resolve()
    src = args.source.resolve()
    modes = [('reference',1,{'ED2_SYMMETRY_ENGINE':'reference','ED2_BASIS_ENGINE':'legacy','ED2_BASIS_KERNEL':'reference','ED2_BASIS_PREFILTER':'0'}),
             ('auto',1,{}), ('auto_4',4,{}),
             ('pruned',4,{'ED2_SYMMETRY_ENGINE':'pruned'}),
             ('indexed',1,{'ED2_SYMMETRY_ENGINE':'indexed'}),
             ('indexed_4',4,{'ED2_SYMMETRY_ENGINE':'indexed'}),
             ('repeat',4,{'ED2_BASIS_CHUNK':'17'})]
    count = raw_count = 0
    with tempfile.TemporaryDirectory(prefix='ed2-basis-audit-') as tmp:
        root = Path(tmp); exe = root/'basis_driver'
        kinds = [str(src/'ed2_kinds.f90')] if (src/'ed2_kinds.f90').exists() else []
        subprocess.run(shlex.split(args.fc)+['-O2','-fopenmp','-fcheck=all','-fbacktrace','-o',str(exe)]+kinds+[str(src/'input_param.f90'),str(src/'lex_symmetry.f90'),str(src/'state_lists.f90'),str(driver)],cwd=root,check=True)
        for c in fixtures():
            states, targets = oracle(c); raw_count += len(states)
            expected_empty = not any(t['ro']>1e-15 for t in targets)
            reference = None
            for label,threads,options in modes:
                dest = root/c['name']/label; dest.mkdir(parents=True)
                write_input(c,dest/'input.txt')
                env = {k:v for k,v in os.environ.items() if not k.startswith(('ED2_BASIS_','ED2_SYMMETRY_','ED2_REPRESENTATIVE'))}
                env.update(options, OMP_NUM_THREADS=str(threads), OMP_THREAD_LIMIT=str(threads), OMP_DYNAMIC='FALSE')
                cmd = [str(exe)] + (['--repeat-setup'] if label=='repeat' else [])
                r = subprocess.run(cmd,cwd=dest,input=(dest/'input.txt').read_bytes(),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env,timeout=120)
                if expected_empty:
                    assert r.returncode != 0 and b'requested symmetry sector is empty' in r.stdout, r.stdout.decode(errors='replace')
                else:
                    assert r.returncode == 0, r.stdout.decode(errors='replace')
                    assert ('TEST_ACTUAL_TEAM='+str(threads)+'\n').encode() in r.stdout
                    bits = check(dest,states,targets)
                    if reference is None: reference = bits
                    assert bits == reference, (c['name'],label,'bitwise output mismatch')
                count += 1
            print('PASS',c['name'],len(states),'states',flush=True)
    print('PASS {} executions; {} independently enumerated raw states'.format(count,raw_count))


if __name__ == '__main__':
    main()
