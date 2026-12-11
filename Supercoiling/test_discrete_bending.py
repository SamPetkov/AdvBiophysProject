"""Analytic and independent angular-integration checks; no MC is launched."""
import math
import unittest
import numpy as np
from discrete_bending import (tangent_correlation, effective_persistence_length,
                              coupling_for_persistence_length)


class DiscreteBending(unittest.TestCase):
    def test_sphere_angular_quadrature(self):
        # x=cos(theta), dOmega=2*pi*dx; exponent shifted by a constant.
        # This independent integral specifically checks the angular measure.
        x, w = np.polynomial.legendre.leggauss(240)
        for k in [0., 1e-3, .03, .1, .5, 1., 4.8, 9.6, 16.8, 50.]:
            weight = w*np.exp(k*(x-1))
            measured = np.sum(weight*x)/np.sum(weight)
            self.assertAlmostEqual(tangent_correlation(k), measured, delta=2e-13)

    def test_two_step_transfer(self):
        # E[t2|t1]=c*t1; directly integrate t0.t2 over both polar angles
        # and an azimuth grid rather than using an inverse round trip.
        x, w = np.polynomial.legendre.leggauss(80)
        phi = 2*np.pi*np.arange(32)/32
        z = (x[:, None, None]*x[None, :, None]
             + np.sqrt(1-x*x)[:, None, None]*np.sqrt(1-x*x)[None, :, None]
             * np.cos(phi)[None, None, :])
        for k in [.2, 2., 8.]:
            p = w*np.exp(k*(x-1)); p /= p.sum()
            measured = np.sum(p[:, None]*p[None, :]*z.mean(axis=2))
            self.assertAlmostEqual(measured, tangent_correlation(k)**2, delta=3e-13)

    def test_flexible_and_stiff_limits(self):
        for k in [1e-8, 1e-5, 1e-3]:
            self.assertAlmostEqual(tangent_correlation(k)/(k/3), 1., delta=k*k/10+1e-14)
        for k in [100., 1e4, 1e8, 1e16]:
            lp = effective_persistence_length(1., k)
            # lp/a = k - 1/2 - 1/(12*k) + O(k^-2).
            self.assertAlmostEqual(lp/k, 1-1/(2*k)-1/(12*k*k), delta=.05/k**3+3e-15)
        self.assertEqual(effective_persistence_length(1., 0.), 0.)

    def test_inverse_across_scales(self):
        for ratio in np.geomspace(.005, 1e12, 80):
            for a in [1e-4, 1., 1e4]:
                target = ratio*a
                k = coupling_for_persistence_length(a, target)
                self.assertAlmostEqual(effective_persistence_length(a, k)/target, 1., delta=3e-12)

    def test_monotonicity_and_continuum_correction(self):
        ks = np.geomspace(1e-7, 1e7, 100)
        ls = [effective_persistence_length(1., k) for k in ks]
        self.assertTrue(all(b>a for a,b in zip(ls,ls[1:])))
        for target in [.1, .175]:
            for n in [48,96]:
                a=1/n; original=target/a
                self.assertLess(effective_persistence_length(a, original), target)
                self.assertGreater(coupling_for_persistence_length(a, target), original)

    def test_domain_and_underflow(self):
        for bad in [-1., math.inf, math.nan]:
            with self.assertRaises(ValueError): tangent_correlation(bad)
            with self.assertRaises(ValueError): effective_persistence_length(1., bad)
            with self.assertRaises(ValueError): coupling_for_persistence_length(1., bad)
        for bad_a in [0., -1., math.inf, math.nan]:
            with self.assertRaises(ValueError): effective_persistence_length(bad_a, 1.)
            with self.assertRaises(ValueError): coupling_for_persistence_length(bad_a, 1.)
        self.assertEqual(coupling_for_persistence_length(1., 0.), 0.)
        with self.assertRaises(OverflowError): coupling_for_persistence_length(1., 1e-5)


if __name__ == '__main__':
    unittest.main()
