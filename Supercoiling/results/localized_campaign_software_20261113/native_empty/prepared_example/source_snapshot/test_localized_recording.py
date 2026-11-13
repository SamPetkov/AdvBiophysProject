"""Archived-variate, corruption and transaction tests; no new production."""
from contextlib import closing
import hashlib
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

import numpy as np

import localized_recording as recording

ROOT = Path(__file__).resolve().parent
STAGE = ROOT/'results/localized_stage1_20261112'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def fixtures():
    stage = json.loads((STAGE/'receipt.json').read_text())
    pilot = json.loads((STAGE/'pilot/receipt.json').read_text())
    audit = json.loads((STAGE/'verification.json').read_text())
    if (sha(STAGE/'pilot/receipt.json') != stage['pilot_receipt_sha256'] or
        sha(STAGE/'verification.json') != stage['verification_sha256'] or not audit['passed']):
        raise AssertionError('Stage 1 receipt authentication failed')
    for name, expected in pilot['source_sha256'].items():
        if sha(ROOT/name) != expected or sha(STAGE/'pilot/source_snapshot'/name) != expected:
            raise AssertionError('Stage 1 source authentication failed')
    result = []
    for row in pilot['runs']:
        folder = STAGE/'pilot'/row['case_directory']
        if sha(folder/'receipt.json') != row['case_receipt_sha256'] or sha(folder/'case.npz') != row['npz_sha256']:
            raise AssertionError('Stage 1 case authentication failed')
        with np.load(folder/'case.npz', allow_pickle=False) as archive:
            arrays = {key: archive[key] for key in archive.files}
        result.append((row, arrays))
    return result


class RecordingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = fixtures()

    def setUp(self):
        self.cache = (ROOT.parent/'.cache').resolve()
        self.cache.mkdir(exist_ok=True)
        self.temporary = tempfile.TemporaryDirectory(prefix='localized_recording_', dir=self.cache)
        self.folder = Path(self.temporary.name).resolve()
        if not self.folder.is_relative_to(self.cache):
            raise AssertionError('Temporary directory escaped the workspace cache')
        self.addCleanup(self.temporary.cleanup)

    def make(self, name='chain.sqlite', case=None, fixture=True):
        row, arrays = self.cases[0] if case is None else case
        path = self.folder/name
        recording.create(path, arrays['initial'], arrays['circle'], row['condition'], row['seed'],
                         dict(archived_npz=row['npz_sha256']), fixture=fixture)
        return path

    def assert_old(self, path, row, expected):
        config, base, tail, arrays = recording.read(path)
        self.assertEqual(config['purpose'], 'archived_pilot_replay')
        self.assertEqual(len(tail), 64)
        np.testing.assert_array_equal(arrays['draws'][:, :5], expected['draws'])
        for key, old in [('quarter', 'quarter_chords'), ('half', 'half_chords'),
                         ('steps', 'steps'), ('frame_steps', 'frame_steps'), ('frames', 'frames'), ('final', 'final')]:
            np.testing.assert_array_equal(arrays[key], expected[old])
        np.testing.assert_array_equal(arrays['counters'], row['counters'])
        np.testing.assert_array_equal(base['initial'], expected['initial'])
        with closing(sqlite3.connect(path)) as connection:
            last = json.loads(connection.execute('SELECT metadata FROM chunks ORDER BY end_step DESC LIMIT 1').fetchone()[0])
        self.assertEqual(last['rng_after'], row['rng_state'])

    def test_all_eight_cases_match_the_archived_pilot(self):
        for index, (row, arrays) in enumerate(self.cases):
            with self.subTest(mesh=row['vertices'], condition=row['condition']):
                path = self.make(f'full{index}.sqlite', (row, arrays))
                result = recording.advance_to(path, 200)
                self.assertTrue(result['complete'])
                self.assert_old(path, row, arrays)

    def test_all_eight_stop_new_connection_resume_prefixes(self):
        for index, (row, expected) in enumerate(self.cases):
            with self.subTest(mesh=row['vertices'], condition=row['condition']):
                path = self.make(f'split{index}.sqlite', (row, expected))
                recording.advance_to(path, 100)
                _, _, prefix_digest, before = recording.read(path)
                recording.advance_to(path, 200)
                self.assert_old(path, row, expected)
                with closing(sqlite3.connect(path)) as connection:
                    first = connection.execute('SELECT digest FROM chunks ORDER BY end_step LIMIT 1').fetchone()[0]
                self.assertEqual(first, prefix_digest)
                _, _, _, after = recording.read(path)
                for key in ['draws', 'quarter', 'half', 'frames', 'steps', 'frame_steps']:
                    np.testing.assert_array_equal(after[key][:len(before[key])], before[key])

    def test_new_process_resume_matches_archived_stream(self):
        path = self.make()
        recording.advance_to(path, 100)
        code = 'import localized_recording as r,sys; r.advance_to(sys.argv[1],200)'
        child = subprocess.run([sys.executable, '-c', code, str(path)], cwd=ROOT, capture_output=True, timeout=30)
        self.assertEqual(child.returncode, 0, child.stderr.decode(errors='replace'))
        self.assert_old(path, *self.cases[0])

    def test_exception_rolls_back_data_and_rng_together(self):
        path = self.make()
        recording.advance_to(path, 100)
        _, _, prefix, arrays = recording.read(path)
        def fail():
            raise RuntimeError('injected before transaction commit')
        with self.assertRaisesRegex(RuntimeError, 'injected'):
            recording.advance_to(path, 200, before_commit=fail)
        _, _, current, observed = recording.read(path)
        self.assertEqual(current, prefix)
        for key in arrays:
            np.testing.assert_array_equal(observed[key], arrays[key])
        recording.advance_to(path, 200)
        self.assert_old(path, *self.cases[0])

    def test_hard_process_exit_recovers_only_committed_prefix(self):
        path = self.make()
        recording.advance_to(path, 100)
        _, _, prefix, _ = recording.read(path)
        code = 'import localized_recording as r,sys,os; r.advance_to(sys.argv[1],200,before_commit=lambda: os._exit(23))'
        child = subprocess.run([sys.executable, '-c', code, str(path)], cwd=ROOT, capture_output=True, timeout=30)
        self.assertEqual(child.returncode, 23, child.stderr.decode(errors='replace'))
        self.assertEqual(recording.read(path)[2], prefix)
        recording.advance_to(path, 200)
        self.assert_old(path, *self.cases[0])

    def test_expired_deadline_and_completed_resume_consume_no_new_variates(self):
        path = self.make()
        self.assertEqual(recording.advance_to(path, 200, deadline=time.monotonic()-1)['step'], 0)
        recording.advance_to(path, 200)
        before = recording.read(path)[2]
        self.assertEqual(recording.advance_to(path, 200)['tail_digest'], before)
        self.assert_old(path, *self.cases[0])

    def test_source_tamper_is_rejected_before_sampling(self):
        path = self.make()
        original = recording.source_hashes
        try:
            recording.source_hashes = lambda: dict(original(), **{'localized_recording.py': '0'*64})
            with self.assertRaisesRegex(recording.RecordingError, 'source'):
                recording.advance_to(path, 50)
        finally:
            recording.source_hashes = original

    def test_payload_and_chain_tampering_are_rejected(self):
        path = self.make()
        recording.advance_to(path, 100)
        with closing(sqlite3.connect(path)) as connection:
            connection.execute('DROP TRIGGER immutable_chunk_update')
            payload = connection.execute('SELECT payload FROM chunks').fetchone()[0]
            connection.execute('UPDATE chunks SET payload=?', (payload[:-1]+bytes([payload[-1]^1]),))
            connection.commit()
        with self.assertRaisesRegex(recording.RecordingError, 'hash chain'):
            recording.read(path)

    def test_invalid_grid_rewind_overwrite_and_unsafe_inputs(self):
        path = self.make()
        for endpoint in [1, 201, -50, 250, True]:
            with self.assertRaises(recording.RecordingError):
                recording.advance_to(path, endpoint)
        recording.advance_to(path, 100)
        with self.assertRaises(recording.RecordingError):
            recording.advance_to(path, 50)
        with self.assertRaises(FileExistsError):
            self.make()
        row, arrays = self.cases[0]
        with self.assertRaises(recording.RecordingError):
            recording.create(self.folder/'bad.sqlite', arrays['initial']*2, arrays['circle'], row['condition'], row['seed'], {})
        with self.assertRaises(recording.RecordingError):
            recording.pack({'object': np.array([None], dtype=object)})

    def test_sql_immutability_and_second_writer(self):
        path = self.make()
        recording.advance_to(path, 100)
        with closing(sqlite3.connect(path)) as connection:
            with self.assertRaises(sqlite3.IntegrityError):
                connection.execute('DELETE FROM chunks')
        with recording.writer(path):
            with self.assertRaises(sqlite3.OperationalError):
                with recording.writer(path):
                    self.fail('A second writer acquired the reserved stream')

    def test_production_schedule_declared_without_production_sampling(self):
        path = self.make(fixture=False)
        config, _, _, arrays = recording.read(path)
        self.assertEqual((config['warmup'], config['target'], config['xyz_stride']), (50000, 450000, 1000))
        self.assertEqual(len(arrays['steps']), 0)
        self.assertEqual(arrays['frames'].shape, (0, config['vertices'], 3))
        self.assertEqual(config['purpose'], 'production')

    def test_synthetic_layout_crosses_xyz_and_warmup_boundaries(self):
        # This is a constant-state recording fixture, not a sampler. The real
        # transition kernel is replaced only inside this temporary test. It
        # exercises production grids without generating new physical draws.
        path = self.make(fixture=False)
        row, old = self.cases[0]
        measured = recording.reference(old['initial'], old['A_edges'], old['C_edges'],
                                       old['theta0_radians'], row['actual_link'])
        def constant_state(vertices, *args, **kwargs):
            return dict(state=vertices.copy(), draws=measured['scalars'][None, :],
                        quarter_chords=measured['quarter_chords'][None, :],
                        half_chords=measured['half_chords'][None, :], counters=np.zeros(2, dtype=np.int64))
        with patch.object(recording, 'advance', side_effect=constant_state) as synthetic:
            recording.advance_to(path, 50050)
            self.assertEqual(synthetic.call_count, 1001)
        config, _, _, arrays = recording.read(path)
        np.testing.assert_array_equal(arrays['steps'], np.arange(50, 50051, 50))
        np.testing.assert_array_equal(arrays['frame_steps'], np.arange(1000, 50001, 1000))
        self.assertEqual(np.count_nonzero(arrays['steps'] <= config['warmup']), 1000)
        np.testing.assert_array_equal(arrays['steps'][arrays['steps'] > config['warmup']], [50050])
        self.assertEqual(arrays['frames'].shape, (50, config['vertices'], 3))
        np.testing.assert_array_equal(arrays['counters'], [0, 0])


if __name__ == '__main__':
    unittest.main()
