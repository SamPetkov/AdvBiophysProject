"""Exact RNG continuation, prefix authentication and bounded-stop controls."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import tempfile
import time
import unittest
import subprocess
import sys

import numpy as np
import numba

from analyze_sampling_campaign import IntegrityError,verify_campaign
from extend_sampling_campaign import (prepare_extension,extend_case,finalize,
    write_json,verify_prefixes,sha256)
from run_sampling_campaign import ROOT,run_case


class ExtensionChecks(unittest.TestCase):
    def setUp(self):
        self.temporary=tempfile.TemporaryDirectory();self.base=Path(self.temporary.name)
        self.args=dict(prepare=0,warmup=0,production=40,chunk=20,stride=5,
            radius=.0015,angle_scale=1.,max_depth=6,chains=1,workers=1,max_seconds=60.)

    def tearDown(self):
        self.temporary.cleanup()

    def parent(self,directory='parent',production=40,deadline=None):
        out=self.base/directory;out.mkdir();args=dict(self.args,production=production)
        row=run_case(dict(vertices=16,condition='baseline',chain=0,args=args,
            output=str(out/'n16_baseline_chain0'),deadline=time.monotonic()+60 if deadline is None else deadline))
        sources={name:sha256(ROOT/name) for name in ['fast_closed_domain.py','closed_domain.py','run_sampling_campaign.py']}
        record=dict(parameters=args,vertices=[16],conditions=['baseline'],runs=[row],
            source_sha256=sources,numpy=np.__version__,numba=numba.__version__,
            base_commit='fixture',all_completed=row['completed'],all_invariants_passed=row['invariant_pass'])
        write_json(out/'receipt.json',record)
        (out/'source_snapshot').mkdir()
        for name in sources:
            (out/'source_snapshot'/name).write_bytes((ROOT/name).read_bytes())
        return out

    def extend(self,parent,out='extension',deadline=None):
        output=self.base/out
        record,specs,start=prepare_extension(parent,output,20,max_seconds=60.,workers=1,command=['test'])
        if deadline is not None:
            specs[0]['deadline']=deadline
        row=extend_case(specs[0]);record['runs'].append(row)
        finalize(record,output,start,len(specs))
        verified=verify_campaign(output,output/'source_snapshot')
        return output,verified

    def test_exact_uninterrupted_equivalence_and_all_prefixes(self):
        parent=self.parent();parent_bytes=(parent/'receipt.json').read_bytes()
        old=verify_campaign(parent,parent/'source_snapshot')[1][(16,'baseline',0)]
        output,(record,cases,issues,_)=self.extend(parent)
        self.assertFalse(issues);self.assertTrue(record['all_completed'])
        child=cases[(16,'baseline',0)]
        self.assertTrue(verify_prefixes(old['arrays'],child['arrays']))
        self.assertEqual(record['parameters']['production'],60)
        self.assertEqual(child['receipt']['extension_parent_npz_sha256'],old['receipt']['npz_sha256'])
        self.assertEqual(record['extension']['parent_receipt_sha256'],hashlib.sha256(parent_bytes).hexdigest())
        self.assertEqual((output/'parent_receipt.json').read_bytes(),parent_bytes)
        self.assertEqual((parent/'receipt.json').read_bytes(),parent_bytes)
        direct=self.parent('uninterrupted',production=60)
        full=verify_campaign(direct,direct/'source_snapshot')[1][(16,'baseline',0)]
        for key in ['draws','steps','warmup','warmup_steps','circle','dispersed','postwarm','final','frames','frame_steps']:
            self.assertEqual(child['arrays'][key].dtype,full['arrays'][key].dtype)
            self.assertEqual(child['arrays'][key].shape,full['arrays'][key].shape)
            self.assertEqual(child['arrays'][key].tobytes(),full['arrays'][key].tobytes(),key)
        self.assertEqual(child['receipt']['production_counters'],full['receipt']['production_counters'])
        self.assertEqual(set(record['source_sha256']),set(old['receipt'].get('source_sha256',[]))|
            {'fast_closed_domain.py','closed_domain.py','run_sampling_campaign.py','extend_sampling_campaign.py'})

    def test_recursive_extension_restores_same_stream(self):
        parent=self.parent();first,_=self.extend(parent,'first')
        second,(_,cases,issues,_)=self.extend(first,'second')
        self.assertFalse(issues)
        direct=self.parent('uninterrupted',production=80)
        full=verify_campaign(direct,direct/'source_snapshot')[1][(16,'baseline',0)]
        new=cases[(16,'baseline',0)]
        for key in ['draws','steps','frames','frame_steps','final']:
            self.assertEqual(new['arrays'][key].tobytes(),full['arrays'][key].tobytes(),key)

    def test_expired_deadline_preserves_prefix_but_cannot_complete(self):
        parent=self.parent();old=verify_campaign(parent,parent/'source_snapshot')[1][(16,'baseline',0)]
        _,(record,cases,issues,_)=self.extend(parent,deadline=time.monotonic()-1)
        row=cases[(16,'baseline',0)]['receipt']
        self.assertFalse(record['all_completed']);self.assertFalse(row['completed'])
        self.assertEqual(row['production_completed'],40);self.assertEqual(row['extension_completed'],0)
        self.assertTrue(any(i['reason']=='incomplete_stage' for i in issues))
        self.assertTrue(verify_prefixes(old['arrays'],cases[(16,'baseline',0)]['arrays']))

    def test_corrupt_parent_is_rejected_before_output_creation(self):
        parent=self.parent();path=parent/'n16_baseline_chain0'/'chain.npz'
        path.write_bytes(path.read_bytes()+b'corruption')
        output=self.base/'rejected'
        with self.assertRaisesRegex(IntegrityError,'SHA-256 mismatch'):
            prepare_extension(parent,output,20)
        self.assertFalse(output.exists())

    def test_incomplete_parent_cannot_be_extended(self):
        parent=self.parent(deadline=time.monotonic()-1)
        output=self.base/'rejected'
        with self.assertRaisesRegex(IntegrityError,'completed and invariant-passing'):
            prepare_extension(parent,output,20)
        self.assertFalse(output.exists())

    def test_changed_prefix_is_rejected(self):
        parent=self.parent();old=verify_campaign(parent,parent/'source_snapshot')[1][(16,'baseline',0)]['arrays']
        new={key:value.copy() for key,value in old.items()};new['resume_start']=old['final'].copy()
        new['draws'][0,0]+=1
        with self.assertRaisesRegex(IntegrityError,'Retained prefix changed'):
            verify_prefixes(old,new)

    def test_invalid_filters_sizes_and_existing_output_rejected(self):
        parent=self.parent()
        with self.assertRaises(ValueError):
            prepare_extension(parent,self.base/'bad_size',21)
        with self.assertRaises(ValueError):
            prepare_extension(parent,self.base/'bad_filter',20,vertices=[48])
        with self.assertRaises(FileExistsError):
            prepare_extension(parent,parent,20)

    def test_cli_worker_and_saved_receipt_contract(self):
        parent=self.parent();output=self.base/'cli_extension'
        completed=subprocess.run([sys.executable,str(ROOT/'extend_sampling_campaign.py'),
            '--input',str(parent),'--output',str(output),'--additional-proposals','20',
            '--max-seconds','30','--workers','1'],text=True,capture_output=True,timeout=45)
        self.assertEqual(completed.returncode,0,completed.stdout+completed.stderr)
        record,cases,issues,_=verify_campaign(output,output/'source_snapshot')
        self.assertFalse(issues);self.assertTrue(record['all_completed'])
        self.assertEqual(cases[(16,'baseline',0)]['receipt']['production_completed'],60)


if __name__=='__main__':
    unittest.main()
