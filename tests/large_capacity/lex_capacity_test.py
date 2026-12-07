#!/usr/bin/env python3
"""Small independent oracle / campaign-controller regression (Python 3.6+)."""
from __future__ import print_function
import contextlib
import io
import itertools
import os
from pathlib import Path
import sys
import tempfile
import time
import unittest
from unittest import mock

import lex_capacity as suite
import lex_capacity_pbs as pbs


class LexCapacityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.preflight=suite.load_preflight(suite.ROOT)

    def test_exact_dimensions(self):
        # Independent explicitly enumerated orbit fixture at L3.
        expected=self.preflight.enumerated_orbits(3,3,True)
        self.assertEqual(suite.cubic_count(3,self.preflight)['full_oh_dimension'],expected)
        self.assertEqual(suite.cubic_count(4,self.preflight)['full_oh_dimension'],44)
        self.assertEqual(suite.cubic_count(16,self.preflight)['full_oh_dimension'],63157)
        self.assertEqual(suite.cubic_count(18,self.preflight)['full_oh_dimension'],125803)

    def test_rank_inverse_exhaustive(self):
        states=sorted(itertools.combinations(range(1,12),3),key=lambda state:tuple(reversed(state)))
        for rank,state in enumerate(states,1):
            self.assertEqual(suite.unrank_three(rank,11),state)

    def test_anchored_sample_oracle_against_full_group(self):
        # Complete explicit affine operations on a small cube, independent of
        # the anchored 48*m construction used by the large sampled proof.
        L=3;n=L**3
        maps=[self.preflight.site_permutation(L,o,t) for o in self.preflight.orientations()
              for t in itertools.product(range(L),repeat=3)]
        states=sorted(itertools.combinations(range(1,n+1),3))[::137]
        for state in states:
            # preflight uses z-fast ordering; cube invariance makes the group
            # the same complete signed permutation group in x-fast numbering.
            images=[tuple(sorted(mapping[s-1]+1 for s in state)) for mapping in maps]
            best=min(images)
            result,stab=suite.sample_oracle(L,best)
            self.assertEqual(result,best)
            expected=sum(tuple(sorted(mapping[s-1]+1 for s in best))==best for mapping in maps)
            self.assertEqual(stab,expected)

    def test_matrix_evidence_completeness(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'matrix.dat'
            path.write_text('1 1 1 0 1 0\n')
            self.assertEqual(suite.check_physical_matrix(path,[[1+0j]]),0.0)
            for bad in ('','1 1 nan 0 nan 0\n','1 1 1 0 1 0\n1 1 1 0 1 0\n',
                        '0 1 1 0 1 0\n','1 1 1 0 1\n'):
                path.write_text(bad)
                with self.assertRaises(RuntimeError):suite.check_physical_matrix(path,[[1+0j]])

    def test_memory_planning(self):
        count=suite.cubic_count(3,self.preflight)
        low=suite.planning(count,1<<20);self.assertFalse(low['basis_fits']);self.assertFalse(low['hx_fits'])
        high=suite.planning(count,1<<30);self.assertTrue(high['basis_fits']);self.assertTrue(high['hx_fits'])
        self.assertGreaterEqual(high['max_words'],200000)
        self.assertGreaterEqual(high['max_table_bytes'],268435456)

    def test_failed_case_retains_native_status(self):
        count=suite.cubic_count(3,self.preflight);plan=suite.planning(count,1<<30)
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)
            def failed(command,work,log,*args,**kwargs):
                log.write_text('native failure\n')
                return dict(returncode=7,timeout=False,wall_seconds=0.1,peak_rss_kib=1)
            with mock.patch.object(suite,'run',side_effect=failed):
                row=suite.completed_case(dict(snapshot=suite.ROOT,large=Path('/unused')),out,{},count,plan,
                    'basis',time.monotonic()+5,1<<30,1)
            self.assertEqual(row['status'],'FAIL');self.assertEqual(row['returncode'],7)
            self.assertEqual(__import__('json').loads((out/'L3-m3-basis/result.json').read_text())['status'],'FAIL')

    def test_hx_basis_mismatch_cannot_publish_pass(self):
        count=suite.cubic_count(3,self.preflight);plan=suite.planning(count,1<<30);d=count['full_oh_dimension']
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)
            def success(command,work,log,*args,**kwargs):
                values={'RAW_DIMENSION':count['raw_dimension'],'DIMENSION':d,'ACTUAL_THREADS':1,
                        'TABLE_BYTES':1024,'PEAK_TABLE_BYTES':2048,'SETUP_SECONDS':0.1,
                        'BASIS_SECONDS':0.2,'DRIVER_SECONDS':0.5}
                log.write_text('ED2_LEX_CAPACITY_NATIVE_PASS\n'+''.join('LEX_CAPACITY_{} {}\n'.format(k,v)
                    for k,v in values.items()))
                (work/'basis.bin').write_bytes(b'0'*(16*d));(work/'hx.bin').write_bytes(b'0'*(32*d))
                return dict(returncode=0,timeout=False,wall_seconds=0.1,peak_rss_kib=1)
            with mock.patch.object(suite,'run',side_effect=success), \
                 mock.patch.object(suite,'check_samples',return_value=[]), \
                 contextlib.redirect_stdout(io.StringIO()) as printed:
                row=suite.completed_case(dict(snapshot=suite.ROOT,large=Path('/unused')),out,{},count,plan,
                    'hx',time.monotonic()+5,1<<30,1,expected_basis_sha256='expected-other-hash')
            self.assertEqual(row['status'],'FAIL');self.assertIn('fingerprint',row['reason'])
            self.assertNotIn('PASS L3',printed.getvalue())
            self.assertEqual(__import__('json').loads((out/'L3-m3-hx/result.json').read_text())['status'],'FAIL')

    def test_runtime_headroom(self):
        with mock.patch.object(suite,'memory_available',return_value=500), \
             mock.patch.object(suite,'cgroup_memory',return_value={'headroom_bytes':300}):
            self.assertTrue(suite.headroom_ok(299)[0]);self.assertFalse(suite.headroom_ok(301)[0])

    def test_child_timeout_retains_evidence(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)
            with contextlib.redirect_stdout(io.StringIO()):
                result=suite.run([sys.executable,'-c','import time; print("started",flush=True); time.sleep(20)'],
                    path,path/'child.log',dict(os.environ),time.monotonic()+0.15,'timeout')
            self.assertTrue(result['timeout']);self.assertNotEqual(result['returncode'],0)
            self.assertIn('started',(path/'child.log').read_text())
            self.assertLess(result['wall_seconds'],6)

    def test_fresh_shell_status(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);(root/'results').mkdir();run=root/'results'/'lex-capacity-smoke-123.server'
            run.mkdir();suite.dump(root/'results/latest-lex-capacity.json',dict(run=str(run),jobid='123.server',profile='smoke'))
            suite.dump(run/'job-status.json',dict(status='PASS',runner_returncode=0))
            suite.dump(run/'audit.json',dict(status='PASS',basis_completed_lengths=[3,4],hx_completed_lengths=[3,4]))
            class Args: run=None
            with mock.patch.object(pbs,'ROOT',root),contextlib.redirect_stdout(io.StringIO()) as output:
                self.assertEqual(pbs.status(Args()),0)
            self.assertIn('RUN='+str(run),output.getvalue())
            self.assertIn('PASS',output.getvalue())

    def test_pbs_profile_limits(self):
        self.assertEqual(pbs.PROFILES['node384']['memory_gib'],320)
        self.assertEqual(pbs.PROFILES['node384']['cpus'],96)
        self.assertEqual(pbs.PROFILES['node384']['budget_seconds'],39600)
        self.assertEqual(pbs.PROFILES['smoke']['memory_gib'],8)


if __name__=='__main__':
    unittest.main()
