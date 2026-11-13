"""Native-empty/archived/synthetic integration tests; no new production."""
import copy
import json
import os
from pathlib import Path
import shutil
import tempfile
import sys
import unittest
from unittest.mock import patch

import numpy as np

import localized_campaign as campaign
import analyze_localized_campaign as analysis
from analyze_sampling_campaign import IntegrityError
from localized_campaign_plan import CONDITIONS

ROOT = Path(__file__).resolve().parent
CACHE = (ROOT.parent/'.cache').resolve()


def temporary():
    CACHE.mkdir(exist_ok=True)
    result = tempfile.TemporaryDirectory(prefix='localized_campaign_', dir=CACHE)
    if not Path(result.name).resolve().is_relative_to(CACHE):
        raise RuntimeError('Temporary directory escaped the workspace cache')
    return result


def synthetic_group(seed=34, count=2048, stuck=False):
    rng = np.random.default_rng(seed)
    q = .15+.002*rng.normal(size=(4, count, 48))
    h = .2+.003*rng.normal(size=(4, count, 48))
    draws = rng.normal(size=(4, count, 8))
    draws[:, :, 4:] = np.stack([q.mean(axis=2), h.mean(axis=2), q[:, :, 0], q[:, :, 24]], axis=2)
    if stuck:
        draws[:, :, 3] = 1.
    return draws, q, h


class CampaignIntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = temporary()
        cls.addClassCleanup(cls.temporary.cleanup)
        cls.template = Path(cls.temporary.name)/'template'
        campaign.prepare(cls.template)

    def setUp(self):
        self.temp = temporary()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)/'campaign'
        shutil.copytree(self.template, self.root)
        self.manifest = campaign.load_manifest(self.root)

    def test_native_preparation_binds_32_empty_histories_and_parents(self):
        manifest = campaign.load_manifest(self.root, check_parents=True)
        states = campaign.check_history(self.root, manifest, [])
        self.assertEqual(len(states), 32)
        self.assertTrue(all(state['step'] == 0 and state['counters'] == [0, 0] for state in states.values()))
        _, native = campaign.parents()
        for row in manifest['chains']:
            _, base, _, arrays = campaign.store.read(self.root/row['file'])
            np.testing.assert_array_equal(base['initial'], native[row['vertices'], row['chain']]['arrays']['final'])
            self.assertEqual(len(arrays['steps']), 0)

    def test_plan_source_and_brief_tampering_fail_closed(self):
        real_sha = campaign.sha
        with patch.object(campaign, 'sha', side_effect=lambda path: '0'*64 if Path(path).name == 'localized_recording.py' else real_sha(path)):
            with self.assertRaises(IntegrityError):
                campaign.frozen_mechanics()
        for target in ['plan', 'source', 'brief']:
            with self.subTest(target=target):
                manifest = copy.deepcopy(self.manifest)
                if target == 'plan':
                    manifest['plan']['blocks'][0]['end'] += 50
                elif target == 'source':
                    manifest['sources']['localized_campaign.py'] = '0'*64
                else:
                    manifest['brief_sha256'] = '0'*64
                campaign.write(self.root/'manifest.json', manifest)
                with self.assertRaises(IntegrityError):
                    campaign.load_manifest(self.root)
        campaign.write(self.root/'manifest.json', self.manifest)

    def test_duplicate_missing_and_traversing_chain_paths_are_rejected(self):
        for kind in ['duplicate', 'missing', 'path']:
            manifest = copy.deepcopy(self.manifest)
            if kind == 'duplicate':
                manifest['chains'][1] = manifest['chains'][0]
            elif kind == 'missing':
                manifest['chains'].pop()
            else:
                manifest['chains'][0]['file'] = '../outside.sqlite'
            campaign.write(self.root/'manifest.json', manifest)
            with self.assertRaises(IntegrityError):
                campaign.load_manifest(self.root)

    def test_interrupted_attempt_and_second_controller_are_not_restarted(self):
        (self.root/'blocks/b000').mkdir()
        with self.assertRaises(IntegrityError):
            campaign.ledger(self.root, self.manifest)
        with campaign.reservation(self.root):
            with self.assertRaises(FileExistsError):
                with campaign.reservation(self.root):
                    self.fail('Second controller obtained the lock')

    def test_actual_approval_note_required_and_failed_block_stops_matrix(self):
        with self.assertRaises(ValueError):
            campaign.run(self.root, '')
        with patch.object(campaign, 'bounded', return_value=(1, 'synthetic wrapper failure; no worker started\n', False)) as command:
            with self.assertRaises(RuntimeError):
                campaign.run(self.root, 'SYNTHETIC CONTROL-FLOW TEST ONLY; NO PHYSICAL EXECUTION')
            self.assertEqual(command.call_count, 1)
            self.assertEqual(command.call_args.args[1], 600)
        progress = json.loads((self.root/'progress.json').read_bytes())
        self.assertEqual((progress['status'], progress['completed_blocks']), ('failed_or_incomplete', 0))
        self.assertEqual(len(list((self.root/'blocks').iterdir())), 1)
        with self.assertRaises((IntegrityError, FileNotFoundError)):
            campaign.run(self.root, 'SYNTHETIC RETRY REJECTION TEST')
        self.assertTrue(all(s['step'] == 0 for s in campaign.check_history(self.root, self.manifest, []).values()))

    def test_worker_boundaries_and_caps_cannot_expand(self):
        with self.assertRaises(ValueError):
            campaign.dispatch([{}]*5)
        with self.assertRaises(ValueError):
            campaign.dispatch([{}], cap=591)

    def test_prepared_native_matrix_is_descriptive_without_intervals(self):
        output = Path(self.temp.name)/'empty_analysis.json'
        result = analysis.analyze(self.root, output)
        self.assertEqual(result['status'], 'descriptive_incomplete_matrix')
        self.assertFalse(result['production_complete'])
        self.assertEqual(len(result['native_inputs']), 32)
        for mesh in result['meshes'].values():
            for key in ['primary_patch', 'primary_opposite']:
                self.assertIsNone(mesh['contrasts'][key]['interaction']['pointwise_two_mcse_interval_L'])

    def test_analysis_preserves_an_existing_orphaned_log(self):
        output = Path(self.temp.name)/'previous.json'
        log = output.with_suffix('.log.txt')
        log.write_bytes(b'Preserved previous interrupted command\n')
        code, text, timeout = campaign.bounded([sys.executable, str(ROOT/'analyze_localized_campaign.py'),
                '--root', str(self.root), '--output', str(output)], 10,
                dict(os.environ, PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
        self.assertFalse(timeout)
        self.assertNotEqual(code, 0)
        self.assertIn('FileExistsError', text)
        self.assertEqual(log.read_bytes(), b'Preserved previous interrupted command\n')
        self.assertFalse(output.exists())

    def test_pointwise_gate_does_not_override_failed_global_or_incomplete_matrix(self):
        data = synthetic_group()
        good = analysis.group_diagnostics(*data, True, expected_draws=2048)
        self.assertTrue(good['all_tracked_pass'])
        bad = analysis.group_diagnostics(*synthetic_group(stuck=True), True, expected_draws=2048)
        self.assertTrue(bad['profiles']['quarter'][0]['diagnostic_pass'])
        self.assertFalse(bad['eligible_for_inference'])
        groups = dict.fromkeys(CONDITIONS, good)
        groups['bare_fixed'] = bad
        self.assertIsNone(analysis.mesh_contrasts(groups)['primary_patch']['interaction']['mcse_L'])
        incomplete = analysis.group_diagnostics(*data, False, expected_draws=2048)
        self.assertTrue(incomplete['all_tracked_pass'])
        self.assertFalse(incomplete['eligible_for_inference'])

    def test_profile_coordinates_and_scalar_mismatch_are_checked(self):
        draws, q, h = synthetic_group(count=40)
        result = analysis.group_diagnostics(draws, q, h, False)
        self.assertEqual(result['quarter_centres'][0], .125)
        self.assertEqual(result['half_centres'][0], .25)
        self.assertEqual(result['quarter_centres'][24], .625)
        draws[0, 0, 4] += .001
        with self.assertRaises(ValueError):
            analysis.group_diagnostics(draws, q, h, False)

    def test_forged_completion_json_cannot_replace_native_prefixes(self):
        block = self.manifest['plan']['blocks'][0]
        folder = self.root/'blocks/b000'
        folder.mkdir()
        campaign.write(folder/'started.json', dict(block=block, approval_note='SYNTHETIC FORGERY FIXTURE'))
        (folder/'command.txt').write_text('synthetic; no worker ran\n', encoding='utf-8')
        workers = []
        for identity in self.manifest['chains'][:4]:
            row = dict(identity=identity, start=0, end=150000, status='completed', start_tail=identity['genesis'],
                       result=dict(step=150000, tail_digest='0'*64))
            path = folder/f'chain{identity["chain"]}.json'
            campaign.write(path, row)
            workers.append(dict(exit_code=0, receipt=path.name, receipt_sha256=campaign.sha(path), row=row))
        campaign.write(folder/'worker_receipt.json', dict(completed=True, workers=workers))
        campaign.write(folder/'receipt.json', dict(previous=campaign.sha(self.root/'manifest.json'), block=block,
                       started_sha256=campaign.sha(folder/'started.json'), log_sha256=campaign.sha(folder/'command.txt'),
                       worker_receipt_sha256=campaign.sha(folder/'worker_receipt.json'), completed=True,
                       exit_code=0, timed_out=False, wall_seconds=1))
        completed, _ = campaign.ledger(self.root, self.manifest)
        with self.assertRaises(IntegrityError):
            campaign.check_history(self.root, self.manifest, completed)


if __name__ == '__main__':
    unittest.main()
