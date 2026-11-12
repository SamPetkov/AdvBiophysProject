"""Independent energy, measure-reduction, profile and support controls."""
import unittest
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.spatial.transform import Rotation

from closed_domain import polygon, minimum_clearance, bending_energy_kbt
from fast_closed_domain import advance as old_advance, propose
from localized_domain import advance, observe, material_profile, chord_profiles, PATCH_FACTOR
from localized_reference import observe as reference
from run_sampling_campaign import circle, proposals


class LocalizedControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p, _, _ = old_advance(circle(24), .1, .2, 2., .0015,
                                  *proposals(np.random.default_rng(314), 24, 300), record_stride=50)

    def test_heterogeneous_energy_and_local_readout_against_independent_numpy(self):
        a, c, natural = material_profile(24, True)
        c[5:13] *= 1.7
        natural[8:16] = .07
        for link in [None, -2, 0, 2]:
            compiled = observe(self.p, a, c, natural, link)
            independent = reference(self.p, a, c, natural, link)
            np.testing.assert_allclose(compiled['scalars'], independent['scalars'], atol=1e-10, rtol=0)
            np.testing.assert_allclose(compiled['quarter'], independent['quarter_chords'], atol=1e-14)
            np.testing.assert_allclose(compiled['half'], independent['half_chords'], atol=1e-14)
            self.assertAlmostEqual(compiled['torque_over_kbt'], independent['torque_over_kbt'], places=11)

    def test_fixed_twist_minimum_against_independent_constrained_quadratic(self):
        a, c, natural = material_profile(24)
        c[:7] *= 2
        natural[2:11] = .13
        result = observe(self.p, a, c, natural, -2)
        stiffness = c/polygon(self.p)[2]
        matrix = np.block([[np.diag(stiffness), np.ones((24, 1))],
                           [np.ones((1, 24)), np.zeros((1, 1))]])
        solved = np.linalg.solve(matrix, np.r_[stiffness*natural, 2*np.pi*(-2-result['scalars'][0])])
        energy = .5*np.sum(stiffness*(solved[:24]-natural)**2)
        self.assertAlmostEqual(result['twist_energy'], energy, places=10)
        self.assertAlmostEqual(result['torque_over_kbt'], -solved[-1], places=11)

    def test_torque_is_derivative_of_the_same_energy(self):
        a, c, natural = material_profile(24, True)
        c[:5] *= 1.3
        value = observe(self.p, a, c, natural, 2)
        step = 1e-5
        upper = observe(self.p, a, c, natural+2*np.pi*step/24, 2)['twist_energy']
        lower = observe(self.p, a, c, natural-2*np.pi*step/24, 2)['twist_energy']
        derivative = (lower-upper)/(2*step*2*np.pi)
        self.assertAlmostEqual(derivative, value['torque_over_kbt'], places=8)

    def test_matched_compliance_natural_turn_profiles_have_equal_energy(self):
        a, c, natural = material_profile(24, True)
        c[:7] *= 1.8
        natural[:6] = .2
        first = observe(self.p, a, c, natural, 2)
        uniform_c = np.full(24, first['contour']/first['compliance'])
        uniform_natural = np.full(24, natural.sum()/24)
        second = observe(self.p, a, uniform_c, uniform_natural, 2)
        self.assertAlmostEqual(first['twist_energy'], second['twist_energy'], places=10)

    def test_circle_interface_convention_and_mesh_limit(self):
        errors = []
        for n in [24, 48, 96, 192]:
            a, c, natural = material_profile(n, True)
            result = observe(circle(n), a, c, natural, None)
            expected = n*(1-np.cos(2*np.pi/n))*a.sum()
            self.assertAlmostEqual(result['scalars'][2], expected, places=10)
            ratio = result['scalars'][2]/bending_energy_kbt(circle(n), .1)
            self.assertAlmostEqual(ratio, (3+PATCH_FACTOR)/4, places=10)
            continuum = 2*np.pi**2*.1*(3+PATCH_FACTOR)/4
            errors.append(abs(result['scalars'][2]-continuum))
        self.assertTrue(all(second < .26*first for first, second in zip(errors, errors[1:])))

    def test_rotation_translation_and_material_relabeling(self):
        a, c, natural = material_profile(24, True)
        c[:5] *= 2
        natural[4:12] = .1
        original = observe(self.p, a, c, natural, 2)
        rotation = Rotation.from_rotvec([.2, -.4, .3]).as_matrix()
        moved = observe(self.p@rotation+[.7, -.2, .6], a, c, natural, 2)
        relabeled = observe(np.roll(self.p, 3, axis=0), np.roll(a, 3), np.roll(c, 3), np.roll(natural, 3), 2)
        np.testing.assert_allclose(moved['scalars'], original['scalars'], atol=1e-10, rtol=0)
        np.testing.assert_allclose(relabeled['scalars'], original['scalars'], atol=1e-10, rtol=0)
        np.testing.assert_allclose(relabeled['quarter'], np.roll(original['quarter'], 3), atol=1e-14)

    def test_length_scaling_and_signed_reflection(self):
        a, c, natural = material_profile(24, True)
        natural[:5] = .11
        original = observe(self.p, a, c, natural, 2)
        scaled = observe(3*self.p, 3*a, 3*c, natural, 2, radius=.0045)
        np.testing.assert_allclose(scaled['scalars'], original['scalars']*np.array([1, 1, 1, 3, 3]), atol=1e-10)
        reflected = observe(self.p*np.array([-1, 1, 1]), a, c, -natural, -2)
        np.testing.assert_allclose(reflected['scalars'], original['scalars']*np.array([-1, 1, 1, 1, 1]), atol=1e-10)

    def test_homogeneous_trajectory_reduction_with_identical_proposals(self):
        arrays = proposals(np.random.default_rng(271), 24, 200)
        old = old_advance(self.p, .1, .2, 2., .0015, *arrays, record_stride=10)
        new = advance(self.p, *material_profile(24), 2, .0015, *arrays, record_stride=10, save_stride=20)
        np.testing.assert_allclose(new['state'], old[0], atol=2e-13, rtol=0)
        np.testing.assert_allclose(new['draws'], old[1], atol=1e-10, rtol=0)
        np.testing.assert_array_equal(new['counters'], old[2])

    def test_zero_patch_is_exact_trajectory_identity(self):
        arrays = proposals(np.random.default_rng(17), 24, 100)
        bare = advance(self.p, *material_profile(24), 2, .0015, *arrays, record_stride=10, save_stride=20)
        disabled = advance(self.p, *material_profile(24, True, 1.), 2, .0015, *arrays, record_stride=10, save_stride=20)
        for key in bare:
            np.testing.assert_array_equal(bare[key], disabled[key])

    def test_relaxed_trajectory_against_independent_metropolis_reference(self):
        a, c, natural = material_profile(24, True)
        arrays = proposals(np.random.default_rng(81), 24, 80)
        actual = advance(self.p, a, c, natural, None, .0015, *arrays, record_stride=10, save_stride=20)
        p = self.p.copy()
        energy = reference(p, a, c, natural, None)['scalars'][1]
        records = []
        counts = [0, 0]
        for index, (start, span, angle, logu) in enumerate(zip(*arrays)):
            trial = propose(p, int(start), int(span), angle, .0015)
            if trial is None:
                counts[1] += 1
            else:
                trial_energy = reference(trial, a, c, natural, None)['scalars'][1]
                if logu < min(0., energy-trial_energy):
                    p, energy = trial, trial_energy
                    counts[0] += 1
            if (index+1) % 10 == 0:
                records.append(reference(p, a, c, natural, None)['scalars'])
        np.testing.assert_allclose(actual['state'], p, atol=2e-13, rtol=0)
        np.testing.assert_allclose(actual['draws'], records, atol=1e-10, rtol=0)
        np.testing.assert_array_equal(actual['counters'], counts)

    def test_relaxed_is_independent_of_twist_material_but_not_closed_zero_excess(self):
        a, c, natural = material_profile(24, True)
        arrays = proposals(np.random.default_rng(12), 24, 100)
        first = advance(self.p, a, c, natural, None, .0015, *arrays)
        second = advance(self.p, a, c*np.linspace(.5, 2, 24), natural+.7, None, .0015, *arrays)
        np.testing.assert_array_equal(first['state'], second['state'])
        np.testing.assert_array_equal(first['draws'], second['draws'])
        self.assertGreater(abs(observe(self.p, a, c, natural, 0)['scalars'][0]), 1e-6)
        closed = observe(self.p, a, c, np.full(24, 2*np.pi*2/24), 2)
        relaxed = observe(self.p, a, c, natural, None)
        self.assertGreater(closed['twist_energy'], 1e-9)
        self.assertEqual(relaxed['twist_energy'], 0.)
        self.assertEqual(relaxed['torque_over_kbt'], 0.)

    def test_recording_preserves_rejections_partial_tail_and_input(self):
        p = self.p.copy()
        starts = np.zeros(103, dtype=np.int64)
        spans = np.full(103, 4, dtype=np.int64)
        result = advance(p, *material_profile(24), None, .0015, starts, spans,
                         np.zeros(103), np.zeros(103), record_stride=10, save_stride=20)
        self.assertEqual(result['draws'].shape, (10, 5))
        self.assertEqual(result['frames'].shape, (5, 24, 3))
        np.testing.assert_array_equal(result['counters'], [0, 0])
        np.testing.assert_array_equal(p, self.p)
        np.testing.assert_array_equal(result['draws'], np.tile(result['draws'][0], (10, 1)))
        np.testing.assert_allclose(result['quarter_chords'].mean(axis=1), result['draws'][1::2, 4], atol=1e-14)

    def test_empty_compilation_call_has_no_invented_records(self):
        arrays = proposals(np.random.default_rng(1), 24, 0)
        result = advance(self.p, *material_profile(24), 2, .0015, *arrays)
        np.testing.assert_array_equal(result['state'], self.p)
        self.assertEqual(result['draws'].shape, (0, 5))
        self.assertEqual(result['frames'].shape, (0, 24, 3))
        self.assertEqual(result['quarter_chords'].shape, (0, 24))

    def test_frozen_screen_reversal_and_sampled_sweep_with_patch(self):
        accepted = 0
        rng = np.random.default_rng(71)
        for start, span, angle in zip(rng.integers(0, 24, 20), rng.integers(2, 23, 20), rng.uniform(-1, 1, 20)):
            trial = propose(self.p, int(start), int(span), angle, .0015)
            if trial is None:
                continue
            reverse = propose(trial, int(start), int(span), -angle, .0015)
            self.assertIsNotNone(reverse)
            np.testing.assert_allclose(reverse, self.p, atol=4e-14, rtol=0)
            end = (start+span) % 24
            axis = self.p[end]-self.p[start]
            axis /= np.linalg.norm(axis)
            moving = (start+np.arange(1, span)) % 24
            for fraction in [.25, .5, .75]:
                intermediate = self.p.copy()
                intermediate[moving] = self.p[start]+Rotation.from_rotvec(axis*fraction*angle).apply(self.p[moving]-self.p[start])
                self.assertGreater(minimum_clearance(intermediate), .003)
            accepted += 1
        self.assertGreater(accepted, 3)

    def test_profile_indices_and_material_patch_are_explicit(self):
        a, c, natural = material_profile(48, True)
        np.testing.assert_array_equal(a[:12], np.full(12, .1*PATCH_FACTOR))
        np.testing.assert_array_equal(a[12:], np.full(36, .1))
        profiles = chord_profiles(circle(48))
        np.testing.assert_allclose(profiles['quarter_centres'], ((np.arange(48)+6) % 48)/48)
        self.assertTrue(np.all(c > 0))
        np.testing.assert_array_equal(natural, np.zeros(48))

    def test_invalid_material_link_geometry_and_schedule_are_rejected(self):
        a, c, natural = material_profile(24)
        for bad_a, bad_c, bad_natural, link in [(a*0, c, natural, 2), (a, c*0, natural, None),
                                               (a[:-1], c, natural, 2), (a, c, natural+np.nan, 2),
                                               (a, c, natural, 2.3), (a, c, natural, True)]:
            with self.assertRaises(ValueError):
                observe(self.p, bad_a, bad_c, bad_natural, link)
        arrays = proposals(np.random.default_rng(1), 24, 10)
        with self.assertRaises(ValueError):
            advance(self.p, a, c, natural, 2, .0015, *arrays, record_stride=10, save_stride=15)
        deformed = self.p.copy()
        deformed[1] += .01
        with self.assertRaises(ValueError):
            observe(deformed, a, c, natural, 2)
        with self.assertRaises(ValueError):
            observe(self.p, a, c, natural, 2, radius=1.)

    def test_expired_pilot_checkpoint_contains_only_finite_numeric_arrays(self):
        from run_localized_pilot import run_case, sha
        cache = (Path(__file__).resolve().parent.parent/'.cache').resolve()
        cache.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='localized_test_', dir=cache) as directory:
            temporary = Path(directory).resolve()
            self.assertTrue(temporary.is_relative_to(cache))
            output = temporary/'expired_case'
            p = circle(16)
            run_case(dict(output=str(output), initial=p, circle=p, condition='bare_relaxed', seed=17,
                          deadline=-1., parent_npz_sha256='0'*64, parent_case_receipt_sha256='1'*64))
            receipt = json.loads((output/'receipt.json').read_text())
            self.assertFalse(receipt['completed'])
            self.assertEqual(receipt['proposals_completed'], 0)
            self.assertEqual(receipt['status'], 'incomplete_deadline')
            self.assertEqual(sha(output/'case.npz'), receipt['npz_sha256'])
            with np.load(output/'case.npz', allow_pickle=False) as archive:
                self.assertTrue(all(np.issubdtype(archive[k].dtype, np.number) and np.isfinite(archive[k]).all()
                                    for k in archive.files))
                self.assertEqual(archive['draws'].shape, (0, 5))
                np.testing.assert_array_equal(archive['actual_link'], [])
                np.testing.assert_array_equal(archive['C_edges'], np.full(16, .2))

    def test_pilot_auditor_rejects_changed_source_before_scientific_analysis(self):
        from run_localized_pilot import SOURCES, sha, write_json, ROOT
        from audit_localized_pilot import audit
        cache = (ROOT.parent/'.cache').resolve()
        cache.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='localized_test_', dir=cache) as directory:
            temporary = Path(directory).resolve()
            self.assertTrue(temporary.is_relative_to(cache))
            snapshot = temporary/'source_snapshot'
            snapshot.mkdir()
            hashes = {}
            for name in SOURCES:
                (snapshot/name).write_bytes((ROOT/name).read_bytes())
                hashes[name] = sha(snapshot/name)
            write_json(temporary/'receipt.json', dict(status='completed_execution_pilot', all_completed=True,
                       all_invariants_passed=True, completed_proposals=1600, wall_seconds=1., max_workers=4,
                       source_sha256=hashes))
            with (snapshot/'localized_domain.py').open('ab') as stream:
                stream.write(b'\n')
            with self.assertRaisesRegex(ValueError, 'Frozen execution source differs'):
                audit(temporary, temporary/'verification.json')


if __name__ == '__main__':
    unittest.main()
