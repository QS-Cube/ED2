#!/usr/bin/env python3
"""Exercise production solver allocation refusal without giant allocations."""
import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[2] / 'source')
    p.add_argument('--fc', default='gfortran')
    p.add_argument('--flags', default='-O0 -g -fopenmp -fcheck=all -ftrapv')
    p.add_argument('--libs', default='-llapack -lblas')
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=True)
    source = args.source.resolve()
    exe = root / 'capacity_solver'
    modules = ('ed2_kinds','blas_lapack_interfaces','input_param','lex_symmetry',
               'state_lists','ham2vec','lanczos','eigen_solver')
    command = shlex.split(args.fc) + shlex.split(args.flags) + ['-o',str(exe)]
    command += [str(source / (name + '.f90')) for name in modules]
    command += [str(Path(__file__).with_name('capacity_solver_driver.f90').resolve())]
    command += shlex.split(args.libs)
    r = subprocess.run(command,cwd=str(root),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                       universal_newlines=True)
    (root / 'build.log').write_text(r.stdout)
    if r.returncode:
        raise AssertionError(r.stdout)
    cases = []
    lanczos = '&input_lancz maxitr=100,minitr=2,itrint=1,lnc_ene_conv=1d-12 /\n'
    trlan = '&input_TRLan NOE=1,NOK=2,NOM=4,maxitr=100,lnc_ene_conv=1d-12,i_vec_min=1,i_vec_max=1 /\n'
    for mode,limit,stdin,diagnostic in (
            ('lanczos','1048576',lanczos,'Conventional Lanczos: modeled array payload'),
            ('trlanczos','1048576',trlan,'Thick restart Lanczos: modeled array payload'),
            ('dense','1048576','','Full diagonalization matrices: modeled array payload'),
            ('dense-query','2100000','','Dense queried LAPACK workspace: modeled array payload')):
        env = dict(os.environ,ED2_MEMORY_LIMIT_BYTES=limit,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
        r = subprocess.run([str(exe),mode],cwd=str(root),env=env,input=stdin,
                           stdout=subprocess.PIPE,stderr=subprocess.STDOUT,universal_newlines=True,timeout=30)
        (root / (mode + '.log')).write_text(r.stdout)
        if not r.returncode or diagnostic not in r.stdout:
            raise AssertionError(mode + ': failed to reject before large allocation\n' + r.stdout)
        cases.append(dict(mode=mode,limit=limit,expected_rejection=diagnostic))
    for value in ('0','-1','1e9','1,2','9223372036854775808','', '9'*65):
        env = dict(os.environ,ED2_MEMORY_LIMIT_BYTES=value)
        r = subprocess.run([str(exe),'parse'],cwd=str(root),env=env,
                           stdout=subprocess.PIPE,stderr=subprocess.STDOUT,universal_newlines=True,timeout=30)
        if not r.returncode or 'ED2_MEMORY_LIMIT_BYTES' not in r.stdout:
            raise AssertionError('Accepted invalid budget ' + repr(value))
        cases.append(dict(mode='invalid-budget',value=value))
    for value in (None,'1','9223372036854775807'):
        env = dict(os.environ)
        env.pop('ED2_MEMORY_LIMIT_BYTES',None)
        if value is not None:
            env['ED2_MEMORY_LIMIT_BYTES']=value
        r = subprocess.run([str(exe),'parse'],cwd=str(root),env=env,
                           stdout=subprocess.PIPE,stderr=subprocess.STDOUT,universal_newlines=True,timeout=30)
        if r.returncode or 'MEMORY_LIMIT '+str(0 if value is None else value) not in r.stdout:
            raise AssertionError('Valid budget rejected\n'+r.stdout)
        cases.append(dict(mode='valid-budget',value=value))
    report=dict(status='PASS',executions=len(cases),cases=cases,compile_command=command,
                scope='Guard tests; no near-INT32-sized vector or dense matrix allocated')
    (root/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print('ED2_CAPACITY_SOLVER_PASS executions={}'.format(len(cases)))


if __name__=='__main__':
    main()
