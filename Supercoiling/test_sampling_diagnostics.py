"""Statistical failure controls, analytic AR(1) scaling and independent FFT check."""
import json
import unittest

import numpy as np
from scipy.signal import lfilter

from sampling_diagnostics import diagnose, _autocovariance, _rank_normalize


def ar1(seed, phi, chains=4, draws=10000):
    rng = np.random.default_rng(seed)
    # Discard 1,000 synthetic warmup samples; innovations give unit variance.
    innovations = rng.normal(size=(chains, draws + 1000)) * np.sqrt(1 - phi * phi)
    return lfilter([1.0], [1.0, -phi], innovations, axis=1)[:, 1000:]


class SamplingDiagnostics(unittest.TestCase):
    def test_iid_normal(self):
        x = np.random.default_rng(127).normal(size=(4, 4000))
        d = diagnose(x)
        self.assertTrue(d["diagnostic_pass"], d)
        self.assertLess(d["rhat"], 1.01)
        self.assertGreater(d["ess_bulk"], .8 * x.size)
        self.assertLessEqual(d["ess_bulk"], x.size)
        self.assertGreater(d["ess_tail"], .75 * x.size)
        expected = x.std(ddof=1) / np.sqrt(x.size)
        self.assertGreaterEqual(d["mcse_mean"], expected * (1 - 1e-12))
        self.assertLess(d["mcse_mean"], 1.2 * expected)
        json.dumps(d, allow_nan=False)

    def test_displaced_chain(self):
        x = np.random.default_rng(91).normal(size=(4, 2000))
        x[-1] += 3
        d = diagnose(x)
        self.assertFalse(d["diagnostic_pass"])
        self.assertGreater(d["rhat_rank_split"], 1.2)
        self.assertLess(d["ess_bulk"], 50)

    def test_scale_disagreement_requires_folding(self):
        x = np.random.default_rng(116).normal(size=(4, 6000))
        x[-1] *= 5
        d = diagnose(x)
        self.assertLess(d["rhat_rank_split"], 1.01)
        self.assertGreater(d["rhat_folded_split"], 1.15)
        self.assertEqual(d["rhat"], d["rhat_folded_split"])
        self.assertFalse(d["diagnostic_pass"])

    def test_ar1_ess_matches_known_long_run_variance(self):
        phi = .9
        x = ar1(14, phi)
        d = diagnose(x)
        expected = x.size * (1 - phi) / (1 + phi)
        self.assertGreater(d["ess_mean"], .65 * expected)
        self.assertLess(d["ess_mean"], 1.35 * expected)
        self.assertGreater(d["autocorrelation_time_mean"], 12)
        self.assertGreater(d["mcse_mean"], 3.5 / np.sqrt(x.size))

    def test_antithetic_ess_cap_is_explicit(self):
        x = ar1(12, -.7, draws=2000)
        d = diagnose(x)
        for key in ["ess_bulk", "ess_tail", "ess_mean"]:
            self.assertLessEqual(d[key], x.size)
        self.assertGreater(d["ess_mean"], .9 * x.size)

    def test_affine_invariance_including_sign(self):
        x = ar1(41, .5, draws=2000)
        reference = diagnose(x)
        for a, b in [(7., -9.), (-2., 4.)]:
            d = diagnose(a * x + b)
            for key in ["rhat", "rhat_rank_split", "rhat_folded_split", "ess_bulk", "ess_tail", "ess_mean"]:
                # Folding about an even-sample median creates an exact tie
                # between its two neighbours; roundoff after an affine map
                # can resolve that tie differently. This is a rank-level,
                # sub-1e-6 Rhat effect, not a change to the model/diagnostic.
                tolerance = 1e-6 if "rhat" in key else 2e-9
                self.assertAlmostEqual(d[key], reference[key], delta=tolerance)
            self.assertAlmostEqual(d["mcse_mean"], abs(a) * reference["mcse_mean"], places=12)

    def test_constant_or_stuck_chain_never_passes(self):
        fixtures = [np.ones((4, 100)), np.arange(4.)[:, None] * np.ones((4, 100))]
        x = np.random.default_rng(5).normal(size=(4, 1000)); x[0] = 0
        fixtures.append(x)
        x = np.random.default_rng(6).normal(size=(4, 1000)); x[0, :500] = 0
        fixtures.append(x)
        for x in fixtures:
            d = diagnose(x)
            self.assertFalse(d["diagnostic_pass"])
            self.assertEqual(d["status"], "stuck")
            self.assertIsNone(d["mcse_mean"])
            self.assertTrue(d["stuck_split_chains"])
            json.dumps(d, allow_nan=False)

    def test_common_trend_detected_by_splitting(self):
        x = np.random.default_rng(71).normal(scale=.1, size=(4, 2000))
        x += np.linspace(-2, 2, 2000)
        d = diagnose(x)
        self.assertGreater(d["rhat"], 1.3)
        self.assertFalse(d["diagnostic_pass"])

    def test_nonfinite_shape_and_short_inputs(self):
        fixtures = [np.zeros(50), np.zeros((1, 50)), [[1], [2, 3]], np.full((4, 100), np.nan), np.full((4, 100), np.inf)]
        for x in fixtures:
            d = diagnose(x)
            self.assertEqual(d["status"], "invalid_input")
            self.assertFalse(d["diagnostic_pass"])
            json.dumps(d, allow_nan=False)
        self.assertEqual(diagnose(np.zeros((4, 19)))["status"], "too_short")
        d = diagnose(np.random.default_rng(2).normal(size=(4, 50)))
        self.assertFalse(d["diagnostic_pass"])
        self.assertTrue(any("100 retained" in w for w in d["warnings"]))

    def test_odd_split_discards_only_central_draw(self):
        x = np.random.default_rng(81).normal(size=(4, 2001))
        d = diagnose(x)
        x[:, 1000] = 1e6
        changed = diagnose(x)
        self.assertEqual(d, changed)
        self.assertEqual(d["dropped_central_draws"], 4)
        self.assertEqual(d["diagnostic_draw_count"], 8000)

    def test_fft_covariance_matches_direct_lag_products(self):
        x = np.random.default_rng(45).normal(size=(3, 37))
        centered = x - x.mean(axis=1, keepdims=True)
        direct = np.array([[np.dot(row[:37-t], row[t:]) / 37 for t in range(37)] for row in centered])
        np.testing.assert_allclose(_autocovariance(x), direct, rtol=2e-13, atol=5e-16)

    def test_rank_symmetry_and_ties(self):
        x = np.array([[1., 2, 2], [3, 3, 4]])
        z = _rank_normalize(x)
        self.assertAlmostEqual(float(z.mean()), 0., places=14)
        self.assertEqual(z[0, 1], z[0, 2])
        np.testing.assert_allclose(_rank_normalize(-x), -z, atol=1e-14, rtol=0)


if __name__ == "__main__":
    unittest.main()
