import unittest
import numpy as np
from scipy.linalg import expm
from model import incidence, operators, source, equilibrium, energy


class EquivalenceTests(unittest.TestCase):
    def setUp(self):
        self.w = np.linspace(.8, 1.4, 11)
        self.p = np.zeros(12); self.p[[0, -1]] = 2.
        self.a = np.zeros(11); self.a[4:7] = [.03, .08, .03]
        self.f = source(self.w, self.a)
        self.b, self.h = operators(self.w, self.p)

    def test_energy_difference_is_constant(self):
        rng = np.random.default_rng(20261025)
        target = .5 * np.dot(self.w, self.a**2)
        for q in rng.normal(size=(30, 12)):
            diff = energy(q, self.w, self.p, self.a, np.zeros(12)) - energy(q, self.w, self.p, np.zeros(11), self.f)
            self.assertAlmostEqual(diff, target, places=12)

    def test_full_equilibrium_distribution_matches(self):
        mu1, c1 = equilibrium(self.w, self.p, rest_shift=self.a)
        mu2, c2 = equilibrium(self.w, self.p, force=self.f)
        np.testing.assert_array_equal(mu1, mu2)
        np.testing.assert_array_equal(c1, c2)

    def test_force_is_internally_balanced(self):
        self.assertAlmostEqual(float(self.f.sum()), 0., places=15)
        np.testing.assert_array_equal(self.b @ np.ones(12), np.zeros(11))

    def test_independent_finite_difference_gradient(self):
        q = np.linspace(-.2, .2, 12); d = 1e-6
        grad = []
        for i in range(12):
            e = np.eye(12)[i]*d
            grad.append((energy(q+e, self.w, self.p, self.a, np.zeros(12))-energy(q-e, self.w, self.p, self.a, np.zeros(12)))/(2*d))
        np.testing.assert_allclose(grad, self.h @ q - self.f, atol=1e-10)

    def test_time_dependent_source_same_noise_same_path(self):
        rng = np.random.default_rng(7)
        q1 = np.zeros(12); q2 = q1.copy(); dt = .002
        for t in np.arange(600)*dt:
            a = self.a * np.sin(2*t)
            f = source(self.w, a)
            noise = np.sqrt(2*dt)*rng.normal(size=12)
            q1 += dt*(-self.b.T @ (self.w*(self.b@q1-a))-self.p*q1)+noise
            q2 += dt*(-self.h@q2+f)+noise
        np.testing.assert_allclose(q1, q2, atol=3e-14, rtol=0)

    def test_same_lag_covariance(self):
        _, c1 = equilibrium(self.w, self.p, rest_shift=self.a)
        _, c2 = equilibrium(self.w, self.p, force=self.f)
        for t in [0., .1, 1., 10.]:
            np.testing.assert_array_equal(expm(-self.h*t) @ c1, expm(-self.h*t) @ c2)

    def test_stiffness_can_preserve_mean_but_change_covariance(self):
        mu, cov = equilibrium(self.w, self.p, rest_shift=self.a)
        altered = self.w.copy(); altered[4:7] *= 1.8
        _, h2 = operators(altered, self.p)
        mu2, cov2 = equilibrium(altered, self.p, force=h2@mu)
        np.testing.assert_allclose(mu2, mu, atol=1e-15)
        self.assertGreater(np.linalg.norm(cov2-cov), .05)

    def test_thermal_covariance_for_nonscalar_mobility(self):
        _, c = equilibrium(self.w, self.p)
        mobility = np.diag(np.linspace(.2, 1.7, 12))
        np.testing.assert_allclose(mobility@self.h@c+c@self.h@mobility, 2*mobility, atol=2e-14)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            operators(self.w, np.zeros(12))
        with self.assertRaises(ValueError):
            equilibrium(self.w, self.p, kbt=-1)


if __name__ == '__main__':
    unittest.main(verbosity=2)
