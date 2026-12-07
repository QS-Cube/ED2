#!/usr/bin/env python3
"""Small generic model gates used by the capacity campaign; Python 3.6+."""
from __future__ import print_function
import json
import math
import os
from pathlib import Path
import re
import sys

# Resolve imports from the source snapshot, not an installed ED2 checkout.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cpc_cache_hotpath_regression import CASES, inputs


def generic_gates(executables, out, env, deadline, run, sha, dump):
    root=out/'physics'
    root.mkdir()
    results=[]
    baseline={}
    teams=sorted(set((1,min(4,int(env['OMP_NUM_THREADS'])))))
    for team in teams:
        for case in CASES:
            for basis in ('retained','two_pass'):
                for layout in ('padded','spool','released'):
                    label='{}-t{}-{}-{}'.format(case,team,basis,layout)
                    work=root/label
                    dimension=inputs(work,case,layout)
                    child_env=dict(env,OMP_NUM_THREADS=str(team),OMP_THREAD_LIMIT=str(team),
                        ED2_BASIS_BUILD=basis,ED2_CACHE_COEFF_BOUND='1',
                        ED2_CSR_COMPLEX_CACHE='0' if layout=='padded' else '1',
                        ED2_CSR_RELEASE_PADDED_CACHE='0' if layout=='padded' else '1',
                        ED2_CSR_DIRECT_BUILD='1' if layout=='spool' else '0',
                        ED2_CSR_DIRECT_METHOD='spool',ED2_CSR_DIRECT_BATCH_ROWS='7')
                    record=run([str(executables['cpc_csr_matvec_driver'])],work,work/'stdout.log',
                        child_env,deadline,label,512*(1<<20),stdin=work/'input.dat')
                    text=(work/'stdout.log').read_text(encoding='utf-8',errors='replace')
                    if record['returncode'] or text.count('CPC_CSR_DENSE_REFERENCE_PASS')!=2:
                        raise RuntimeError('Generic dense-H gate failed: '+label)
                    if 'ED2_BASIS_BUILD '+basis not in text:
                        raise RuntimeError('Requested basis method was not recorded: '+label)
                    hx_hash=sha(work/'csr_matvec_bits.txt')
                    csr_hash=sha(work/'csr_arrays.bin') if layout!='padded' else None
                    key=(team,case,layout)
                    if basis=='retained':
                        baseline[key]=(hx_hash,csr_hash)
                    elif (hx_hash,csr_hash)!=baseline[key]:
                        raise RuntimeError('Basis method changed ordered CSR or Hx bits: '+label)
                    record.update(case=case,threads=team,basis=basis,layout=layout,
                        dimension=dimension,hx_sha256=hx_hash,csr_sha256=csr_hash,status='PASS')
                    results.append(record)
    # The native dense gate above checks Hx independently. This final exercise
    # traverses main -> basis/cache -> eigensolver with mixed site spins and a
    # complex non-U(1) Hamiltonian; compare two iterative ground energies with
    # the independent dense diagonalization result in the same source build.
    solver_results=[]
    energies={}
    for basis in ('retained','two_pass'):
        for algorithm in (3,1,2):
            label='solver-{}-ALG{}'.format(basis,algorithm)
            work=root/label
            inputs(work,'mixed_tensor','spool')
            deck=(work/'input.dat').read_text(encoding='utf-8')
            deck,count=re.subn(r'\bALG\s*=\s*\d+','ALG={}'.format(algorithm),deck)
            if count!=1:
                raise RuntimeError('Unable to set solver algorithm')
            (work/'input.dat').write_text(deck,encoding='utf-8')
            child_env=dict(env,OMP_NUM_THREADS='1',OMP_THREAD_LIMIT='1',
                ED2_BASIS_BUILD=basis,ED2_CSR_COMPLEX_CACHE='1',ED2_CSR_RELEASE_PADDED_CACHE='1',
                ED2_CSR_DIRECT_BUILD='1',ED2_CSR_DIRECT_METHOD='spool',ED2_CACHE_COEFF_BOUND='1')
            record=run([str(executables['QS3ED2'])],work,work/'stdout.log',
                child_env,deadline,label,512*(1<<20),stdin=work/'input.dat')
            if record['returncode']:
                raise RuntimeError('Small full solver failed: '+label)
            text=(work/'stdout.log').read_text(encoding='utf-8',errors='replace')
            if 'ED2_BASIS_BUILD '+basis not in text:
                raise RuntimeError('Requested solver basis method was not recorded: '+label)
            rows=(work/'eigenvalues.dat').read_text(encoding='utf-8').splitlines()
            values=[]
            for row in rows:
                fields=row.split()
                if not fields:
                    continue
                if len(fields)<2:
                    raise RuntimeError('Malformed solver energy row')
                values.append(float(fields[1].replace('D','E').replace('d','e')))
            if not values or not all(math.isfinite(v) for v in values):
                raise RuntimeError('Nonfinite or missing solver energy')
            energy=values[0]
            if algorithm==3:
                energies[basis]=energy
            elif abs(energy-energies[basis])>1.0e-9*max(1.0,abs(energy)):
                raise RuntimeError('Iterative/dense ground energy mismatch: '+label)
            if basis=='two_pass' and abs(energy-energies['retained'])>1.0e-9*max(1.0,abs(energy)):
                raise RuntimeError('Basis methods changed solver ground energy')
            record.update(basis=basis,algorithm=algorithm,ground_energy=energy,status='PASS')
            solver_results.append(record)
    result={'status':'PASS','native_dense_hx_cases':len(results),
            'dense_vector_proofs':2*len(results),'full_solver_cases':len(solver_results),
            'models':list(CASES),'records':results,'solvers':solver_results,
            'limitation':'Small finite models; this does not establish full-solver memory capacity near INT32_MAX.'}
    dump(out/'physics.json',result)
    print('ED2_CAPACITY_PHYSICS_PASS hx_cases={} solver_cases={}'.format(len(results),len(solver_results)),flush=True)
    return {'status':'PASS','native_dense_hx_cases':len(results),'full_solver_cases':len(solver_results)}
