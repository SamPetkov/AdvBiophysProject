"""Independent integral, geometry, dimension and closure controls."""
import unittest

import numpy as np
from scipy.integrate import quad

from endpoint_correlations import isotropic_distance_mean, frame_observables, closed_gaussian_reference


class EndpointGeometry(unittest.TestCase):
    def test_integral_against_independent_quadrature_and_extreme_scales(self):
        for a, b in [(0, 0), (0, 2), (2, 0), (1, 1), (.2, 1), (1e-12, 1),
                     (1e-200, 2e-200), (1e200, 2e200)]:
            scale = max(a, b)
            if scale:
                x, y = a/scale, b/scale
                value, _ = quad(lambda c: np.sqrt(max(0., x*x+y*y+2*x*y*c))/2,
                                -1, 1, epsabs=1e-12, epsrel=1e-12)
                self.assertAlmostEqual(float(isotropic_distance_mean(a, b))/scale, value, places=12)
            else:
                self.assertEqual(float(isotropic_distance_mean(a, b)), 0.)

    def test_symmetric_broadcasting_and_triangle_bounds(self):
        a = np.array([0., .2, .8, 1.])[:, None]
        b = np.array([0., .4, 1.])[None, :]
        result = isotropic_distance_mean(a, b)
        np.testing.assert_array_equal(result, isotropic_distance_mean(b, a))
        self.assertTrue(np.all(result >= np.maximum(a, b)))
        self.assertTrue(np.all(result <= a+b+1e-15))
        self.assertAlmostEqual(float(isotropic_distance_mean(1., 1.)), 4/3)

    def test_invalid_lengths_and_polygon_shapes_fail(self):
        for bad in [-1., np.inf, np.nan]:
            with self.assertRaises(ValueError):
                isotropic_distance_mean(bad, 1.)
        for bad in [np.zeros((4, 3)), np.zeros((2, 6, 3)), np.full((2, 4, 3), np.nan)]:
            with self.assertRaises(ValueError):
                frame_observables(bad)

    def test_planar_circle_has_known_signed_effect(self):
        t = np.arange(48)*2*np.pi/48
        p = np.column_stack([np.cos(t), np.sin(t), np.zeros_like(t)])
        result = frame_observables(p[None])[0]
        np.testing.assert_allclose(result, [2., 4*np.sqrt(2)/3, 2-4*np.sqrt(2)/3, 0., np.sqrt(2)], atol=1e-14)
        self.assertGreater(result[2], 0.)

    def test_reversing_fixture_has_opposite_sign(self):
        # Deliberately degenerate geometry fixture, not a physical rod sample.
        p = np.array([[0, 0, 0], [1, 0, 0], [0, 0, 0], [1, 0, 0]], float)
        np.testing.assert_allclose(frame_observables(p[None])[0], [0, 4/3, -4/3, -1, 1])

    def test_translation_rotation_scale_and_cyclic_relabeling(self):
        rng = np.random.default_rng(13)
        p = rng.normal(size=(3, 12, 3))
        rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        expected = frame_observables(p)
        np.testing.assert_allclose(frame_observables(p@rotation+[2, -3, 4]), expected, atol=1e-13)
        np.testing.assert_allclose(frame_observables(np.roll(p, 3, axis=1)), expected, atol=1e-14)
        np.testing.assert_allclose(frame_observables(2*p), expected*np.array([2, 2, 2, 4, 2]), atol=1e-13)

    def test_all_origins_are_averaged_within_each_frame(self):
        rng = np.random.default_rng(51)
        p = rng.normal(size=(2, 8, 3))
        actual = frame_observables(p)
        self.assertEqual(actual.shape, (2, 5))
        for k, frame in enumerate(p):
            half = np.mean([np.linalg.norm(frame[(i+4) % 8]-frame[i]) for i in range(8)])
            self.assertAlmostEqual(actual[k, 0], half)
            self.assertAlmostEqual(actual[k, 2], actual[k, 0]-actual[k, 1])

    def test_gaussian_closure_projection_and_exact_ratios(self):
        reference = closed_gaussian_reference(2.)
        covariance = np.asarray(reference['component_covariance'])
        projection = np.eye(4)-np.ones((4, 4))/4
        np.testing.assert_allclose(covariance, 2*projection@projection.T)
        np.testing.assert_allclose(covariance@np.ones(4), 0., atol=1e-15)
        self.assertGreaterEqual(np.linalg.eigvalsh(covariance).min(), -1e-14)
        self.assertAlmostEqual(reference['half_mean']/reference['quarter_mean'], np.sqrt(4/3))
        self.assertNotEqual(reference['half_to_quarter_ratio'], reference['independent_gaussian_ratio'])
        with self.assertRaises(ValueError):
            closed_gaussian_reference(0.)


if __name__ == '__main__':
    unittest.main()
