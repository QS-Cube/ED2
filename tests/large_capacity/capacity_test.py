#!/usr/bin/env python3
"""Capacity planner and controller failure-path checks; no large allocation."""
from __future__ import print_function
import argparse
import ast
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import unittest
from unittest import mock

from capacity_plan import plan, GIB, INT32_MAX, INT64_MAX
import capacity_pbs
import capacity_run


class PayloadPlans(unittest.TestCase):
    def test_int32_terminal_extent_and_ram_refusal(self):
        value=plan(INT32_MAX,0,1,'none',4,memory_bytes=64*GIB)
        self.assertEqual(value['csr_rowptr_extent'],1<<31)
        self.assertEqual(value['components_bytes']['basis_rank_and_norm'],16*INT32_MAX)
        self.assertEqual(value['phase_array_payload_bytes']['solver'],80*INT32_MAX)
        self.assertFalse(value['estimated_all_phases_fit'])

    def test_reject_dimension_overflow(self):
        for value in (0,-1,INT32_MAX+1,INT64_MAX,True):
            with self.assertRaises(ValueError):
                plan(value,0,1,'none')

    def test_offset_terminal_overflow(self):
        with self.assertRaises(ValueError):
            plan(INT32_MAX,INT64_MAX,INT32_MAX)

    def test_sparse_storage_can_exceed_int32_entries(self):
        value=plan(100000000,3000000000,37,'spool',2,occupations=False,
                   basis_method='resident',memory_bytes=128*GIB)
        self.assertTrue(value['csr_offsets_cross_int32'])
        self.assertTrue(value['estimated_all_phases_fit'])

    def test_phased_spool_peak(self):
        d,e,w=1000,2500,4
        value=plan(d,e,w,'spool',4,batch_rows=64,occupations=False,basis_method='resident',
                   auxiliary_bytes=123,solver_extra_bytes=456)
        r=8*(d+1);c=r+20*e;s=20*w*64
        self.assertEqual(value['phase_array_payload_bytes']['cache_build'],16*d+max(r+2*s,c)+123)
        self.assertEqual(value['phase_array_payload_bytes']['solver'],16*d+c+64*d+123+456)
        self.assertEqual(value['components_bytes']['scratch_file'],20*e)

    def test_padded_construction_needs_both_layouts(self):
        value=plan(100,300,7,'padded_pack',occupations=False,basis_method='resident')
        self.assertEqual(value['phase_array_payload_bytes']['cache_build'],
                         1600+20*7*100+8*101+20*300)

    def test_retained_basis_unknown_not_certified(self):
        value=plan(100,300,7,basis_method='retained')
        self.assertTrue(value['fits_payload_budget'])
        self.assertFalse(value['all_phase_peaks_known'])
        self.assertFalse(value['estimated_all_phases_fit'])
        value=plan(100,300,7,basis_method='retained',basis_extra_bytes=200000)
        self.assertTrue(value['all_phase_peaks_known'])

    def test_unallocated_alternative_overflow_does_not_block_spool(self):
        # The full padded alternative exceeds int64, while the selected small
        # record-count spool has representable arrays. Its huge staging is
        # representable too; RAM feasibility is a distinct question.
        value=plan(INT32_MAX,INT32_MAX,INT32_MAX,'spool',batch_rows=1,
                   occupations=False,basis_method='resident',memory_bytes=1024*GIB)
        self.assertGreater(value['components_bytes']['padded_cache'],INT64_MAX)
        self.assertTrue(value['int64_byte_arithmetic_fits'])

    def test_default_physical_plan_exact_size(self):
        cap=64*GIB*75//100-GIB
        d=((cap-8)//796//64)*64
        value=plan(d,d*37,37,'synthetic_csr',2,basis_method='resident',occupations=False)
        self.assertEqual(d,63399296)
        self.assertEqual(value['records'],2345773952)
        self.assertEqual(value['known_peak_array_payload_bytes'],796*d+8)
        self.assertTrue(value['estimated_all_phases_fit'])


class Controller(unittest.TestCase):
    def test_cgroup_v1_uses_memory_subgroup_and_parent_headroom(self):
        values={
            '/sys/fs/cgroup/memory/pbs/job/memory.limit_in_bytes':str(64*GIB),
            '/sys/fs/cgroup/memory/pbs/job/memory.usage_in_bytes':str(8*GIB),
            '/sys/fs/cgroup/memory/pbs/memory.limit_in_bytes':str(96*GIB),
            '/sys/fs/cgroup/memory/pbs/memory.usage_in_bytes':str(60*GIB),
            '/sys/fs/cgroup/memory/memory.limit_in_bytes':str((1<<63)-4096),
            '/sys/fs/cgroup/memory/memory.usage_in_bytes':str(128*GIB),
        }
        def read(path):
            if str(path) not in values:
                raise OSError('fixture missing')
            return values[str(path)]
        records=capacity_run.cgroup_records('5:memory:/pbs/job\n',
            '33 22 0:28 / /sys/fs/cgroup/memory rw - cgroup cgroup rw,memory\n',read)
        self.assertEqual([r['version'] for r in records],[1,1,1])
        headroom=min(r['headroom_bytes'] for r in records if r['headroom_bytes'] is not None)
        self.assertEqual(headroom,36*GIB)
        self.assertIsNone(records[-1]['limit_bytes'])

    def test_cgroup_v2_mount_root_and_zero_limit(self):
        values={
            '/sys/fs/cgroup/job/memory.max':'max',
            '/sys/fs/cgroup/job/memory.current':'100',
            '/sys/fs/cgroup/memory.max':'0',
            '/sys/fs/cgroup/memory.current':'200',
        }
        def read(path):
            if str(path) not in values:
                raise OSError('fixture missing')
            return values[str(path)]
        records=capacity_run.cgroup_records('0::/pbs/job\n',
            '33 22 0:28 /pbs /sys/fs/cgroup rw - cgroup2 cgroup rw\n',read)
        self.assertEqual([r['path'] for r in records],['/sys/fs/cgroup/job','/sys/fs/cgroup'])
        self.assertEqual(records[-1]['limit_bytes'],0)
        self.assertEqual(records[-1]['headroom_bytes'],0)

    def test_timeout_kills_child_and_cannot_pass(self):
        with tempfile.TemporaryDirectory() as temporary:
            path=Path(temporary)
            with self.assertRaises(TimeoutError):
                capacity_run.run([sys.executable,'-c','import time; time.sleep(5)'],path,
                    path/'timeout.log',dict(os.environ),time.monotonic()+0.05,'timeout fixture')

    def test_wait4_captures_short_child_resident_memory(self):
        with tempfile.TemporaryDirectory() as temporary:
            path=Path(temporary)
            result=capacity_run.run([sys.executable,'-c','x=bytearray(32*1024*1024); print(len(x))'],
                path,path/'rss.log',dict(os.environ),time.monotonic()+10,'RSS fixture')
            self.assertEqual(result['returncode'],0)
            self.assertGreaterEqual(result['peak_rss_kib'],32*1024)

    def test_submit_resources_and_latest_run(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary)
            response=subprocess.CompletedProcess([],0,stdout='123.server\n',stderr='')
            args=argparse.Namespace(profile='capacity',memory_gib=16,cpus=8)
            with mock.patch.object(capacity_pbs,'ROOT',root),mock.patch.object(
                    capacity_pbs.subprocess,'run',return_value=response) as call:
                self.assertEqual(capacity_pbs.submit(args),0)
            command=call.call_args[0][0]
            self.assertIn('select=1:ncpus=8:mem=16gb',command)
            self.assertIn('place=exclhost',command)
            latest=json.loads((root/'results/latest-capacity.json').read_text())
            self.assertEqual(latest['jobid'],'123.server')
            self.assertTrue(latest['run'].endswith('capacity-capacity-123.server'))
            configs=list((root/'submissions').glob('*.json'))
            self.assertEqual(len(configs),1)
            config=json.loads(configs[0].read_text())
            self.assertEqual(config['limits']['memory_gib'],16)

    def test_reject_overrequested_resources_before_qsub(self):
        for memory,cpus in ((65,96),(64,97),(0,96)):
            args=argparse.Namespace(profile='capacity',memory_gib=memory,cpus=cpus)
            with mock.patch.object(capacity_pbs.subprocess,'run') as call:
                with self.assertRaises(ValueError):
                    capacity_pbs.submit(args)
                call.assert_not_called()

    def test_unexpected_submission_response_not_recorded_as_job(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary)
            response=subprocess.CompletedProcess([],0,stdout='accepted maybe\n',stderr='')
            args=argparse.Namespace(profile='smoke',memory_gib=None,cpus=None)
            with mock.patch.object(capacity_pbs,'ROOT',root),mock.patch.object(
                    capacity_pbs.subprocess,'run',return_value=response):
                with self.assertRaises(RuntimeError):
                    capacity_pbs.submit(args)
            self.assertFalse((root/'results/latest-capacity.json').exists())

    def test_archive_excludes_binary_build_includes_source_and_status(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary)/'run'
            (root/'build').mkdir(parents=True)
            (root/'source_snapshot').mkdir()
            (root/'build/driver').write_bytes(b'binary')
            (root/'source_snapshot/code.f90').write_text('end\n')
            (root/'audit.json').write_text('{"status":"FAIL"}\n')
            output=capacity_run.archive(root)
            import tarfile
            with tarfile.open(str(output)) as tf:
                names=tf.getnames()
            self.assertIn('run/audit.json',names)
            self.assertIn('run/source_snapshot/code.f90',names)
            self.assertNotIn('run/build/driver',names)

    def test_wrapper_pass_and_contradictory_child_receipts(self):
        for saved_returncode,exitcode in ((0,0),(1,0),(0,2)):
            with tempfile.TemporaryDirectory() as temporary:
                root=Path(temporary)
                scripts=root/'tests/large_capacity'
                scripts.mkdir(parents=True)
                child='''import json,sys
from pathlib import Path
out=Path(sys.argv[sys.argv.index('--out')+1])
out.mkdir(parents=True)
(out/'job-status.json').write_text(json.dumps(dict(status='PASS',runner_returncode=RETURN_CODE)))
(out/'audit.json').write_text(json.dumps(dict(status='PASS')))
print('FIXTURE_CHILD_DONE',flush=True)
sys.exit(EXIT_CODE)
'''.replace('RETURN_CODE',str(saved_returncode)).replace('EXIT_CODE',str(exitcode))
                (scripts/'capacity_run.py').write_text(child)
                config=root/'config.json'
                limits=dict(capacity_pbs.PROFILES['smoke'])
                config.write_text(json.dumps(dict(root=str(root),profile='smoke',limits=limits,environment={})))
                with mock.patch.object(capacity_pbs,'ROOT',root),mock.patch.dict(os.environ,
                        ED2_CAPACITY_CONFIG=str(config),PBS_JOBID='123.server'):
                    actual=capacity_pbs.entry()
                out=root/'results/capacity-smoke-123.server'
                wrapper=json.loads((out/'wrapper-status.json').read_text())
                saved=json.loads((out/'job-status.json').read_text())
                self.assertEqual(saved['runner_returncode'],saved_returncode)
                self.assertEqual(saved['status'],'PASS')
                good=saved_returncode==exitcode==0
                self.assertEqual(actual,0 if good else 1)
                self.assertEqual(wrapper['status'],'PASS' if good else 'FAIL')
                self.assertTrue(Path(str(out)+'.tar.gz').is_file())

    def test_python36_syntax(self):
        if sys.version_info<(3,8):
            self.skipTest('Grammar-version parsing unavailable; running actualPython3.6 is sufficient')
        for file in Path(__file__).parent.glob('capacity_*.py'):
            ast.parse(file.read_text(encoding='utf-8'),filename=str(file),feature_version=(3,6))


if __name__=='__main__':
    unittest.main()
