"""Scale campaign controller and independent physics checks."""
import unittest
from unittest import mock
import contextlib
import io
import json
import os
import tempfile
import time
from pathlib import Path
import lex_scale as s

class TestScale(unittest.TestCase):
    def test_planner(self):
        for length,d in [(32,3800113),(48,42820213),(52,69131728)]:
            n=length**3;plan=s.planning(dict(sites=n,full_oh_dimension=d,group_order=48*n),239<<30)
            self.assertTrue(plan['hx_fits']);self.assertGreaterEqual(plan['max_table_bytes'],8*n*(n+1))
            self.assertGreater(plan['cache_peak_allowance_bytes'],plan['solver_allowance_bytes'])
    def test_lower_bound(self):
        self.assertAlmostEqual(s.lower_bound(48),-13.5,places=8)
        self.assertAlmostEqual(s.lower_bound(3),-13.5,places=8)
    def test_jacobi(self):self.assertAlmostEqual(s.jacobi_min([[2,1],[1,2]]),1)
    def test_neighbors(self):
        for l in (3,52):self.assertEqual(len(set(s.neighbors(1,l))),6)
    def test_memory_refusal(self):
        n=52**3;d=69131728
        self.assertFalse(s.planning(dict(sites=n,full_oh_dimension=d,group_order=48*n),47<<30)['hx_fits'])
    def test_manifest_counts(self):
        rows=json.loads((s.ROOT/'tests/large_capacity/lex_scale_data/planned-capacity.json').read_text())
        for r in rows:
            c=r['count'];self.assertEqual(c['burnside_sum'],c['group_order']*c['full_oh_dimension'])
            self.assertEqual(c['sites'],c['length']**3)
    def test_partial_coverage(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);a=dict(rows=[dict(length=48,status='PARTIAL',basis_status='PASS',hx_status='PASS',solver_status='PARTIAL')])
            s.summarize(p,a);self.assertEqual(a['basis_completed_lengths'],[48]);self.assertEqual(a['hx_completed_lengths'],[48]);self.assertEqual(a['solver_completed_lengths'],[])
    def test_profiles(self):
        self.assertIn(48,s.REQUIRED['node384']);self.assertIn(48,s.SOLVERS['node384']);self.assertNotIn(52,s.REQUIRED['node384'])

    def _record_build(self, out, scale):
        """Record build selection without claiming native compilation."""
        def record(command, work, log, *args, **kwargs):
            log.write_text('Build-selection unit test; no compiler executed.\n')
            if '-o' in command:
                Path(command[command.index('-o')+1]).write_bytes(b'not a native executable\n')
            return dict(returncode=0,timeout=False,log=log.name)
        def diagnostic(command, *args, **kwargs):
            return dict(command=command,returncode=0,output='Build-selection test only\n')
        env={'ED2_FC':'record-only-fortran','ED2_FCFLAGS':'-O0',
             'ED2_LDFLAGS':'','ED2_LIBS':''}
        with mock.patch.dict(os.environ,env,clear=True), \
             mock.patch.object(s.base,'run',side_effect=record), \
             mock.patch.object(s.base,'text_command',side_effect=diagnostic):
            if scale:
                s.base.build(out,{},time.monotonic()+30,scale=True)
            else:
                # Deliberately omit the new argument to test backward compatibility.
                s.base.build(out,{},time.monotonic()+30)
        return json.loads((out/'build.json').read_text())

    def test_default_build_keeps_original_capacity_driver(self):
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory);record=self._record_build(out,False)
            large=record['commands'][1]
            self.assertTrue(any(p.endswith('/lex_capacity_driver.f90') for p in large))
            self.assertFalse(any(p.endswith('/lex_scale_driver.f90') for p in large))
            self.assertNotIn('source_origin_paths',record)
            self.assertFalse((out/'source_snapshot/SOURCE_MANIFEST.json').exists())
            self.assertFalse((out/'source_snapshot/tests/large_capacity/lex_scale.py').exists())

    def test_scale_build_binds_historical_metadata_and_driver(self):
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory);record=self._record_build(out,True)
            large=record['commands'][1];snapshot=out/'source_snapshot'
            self.assertTrue(any(p.endswith('/lex_scale_driver.f90') for p in large))
            self.assertFalse(any(p.endswith('/lex_capacity_driver.f90') for p in large))
            origins=record['source_origin_paths']
            self.assertEqual(set(origins),{'SOURCE_MANIFEST.json',
                'validation/planned-capacity.json','validation/presto-31700-reference.json'})
            for archived,origin in origins.items():
                self.assertEqual((snapshot/archived).read_bytes(),(s.ROOT/origin).read_bytes())
                self.assertEqual((snapshot/origin).read_bytes(),(snapshot/archived).read_bytes())
                self.assertEqual(record['source_sha256'][archived],s.sha(snapshot/archived))
                self.assertEqual(record['source_sha256'][origin],s.sha(snapshot/origin))
            for name in ('lex_scale.py','lex_scale_driver.f90','lex_scale_test.py'):
                relative='tests/large_capacity/'+name
                self.assertEqual((snapshot/relative).read_bytes(),(s.ROOT/relative).read_bytes())

    def test_native_exit_zero_without_required_phases_fails(self):
        preflight=s.load_preflight(s.ROOT);count=s.cubic_count(3,preflight)
        plan=s.planning(count,1<<30)
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)
            def incomplete(command,work,log,*args,**kwargs):
                log.write_text('ED2_LEX_CAPACITY_NATIVE_PASS\n')
                return dict(returncode=0,timeout=False,wall_seconds=.1,peak_rss_kib=1)
            with mock.patch.object(s,'run',side_effect=incomplete), \
                 contextlib.redirect_stdout(io.StringIO()):
                row=s.completed_case(dict(snapshot=s.ROOT,large=Path('/unused')),
                    out,{},count,plan,'solve',time.monotonic()+30,1<<30,1,None)
            self.assertEqual(row['status'],'FAIL')
            self.assertEqual(row['solver_status'],'NOT_RUN')
            self.assertIn('Missing required phase evidence',row['reason'])
            saved=json.loads((out/'L3-m3-solve/result.json').read_text())
            self.assertEqual(saved['status'],'FAIL')

if __name__=='__main__':unittest.main()
