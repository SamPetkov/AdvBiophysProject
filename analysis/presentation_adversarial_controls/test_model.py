import unittest
import numpy as np
from scipy.integrate import quad
from model import (wlc_observables,long_wlc_fraction,zero_force_msd,
    projected_ratio,crossover,gaussian_mean_norm,matched_mean_gaussians)
BASE=(39.44096023540474,3290.942747142857)
MOD=(71.6007967061024,3005.177152)
class Controls(unittest.TestCase):
    def test_zero_force(self):
        z,logz=wlc_observables(0,*BASE)
        self.assertAlmostEqual(z,0,places=11);self.assertAlmostEqual(logz,0,places=11)
    def test_force_reversal(self):
        z,p=wlc_observables(.25,*BASE); zn,pn=wlc_observables(-.25,*BASE)
        self.assertAlmostEqual(z,-zn,places=9);self.assertAlmostEqual(p,pn,places=9)
    def test_derivative(self):
        f=.25;d=1e-5;z,_=wlc_observables(f,*BASE)
        lp=wlc_observables(f+d,*BASE)[1];lm=wlc_observables(f-d,*BASE)[1]
        self.assertAlmostEqual(z/((lp-lm)*4.114/(2*d)),1,places=7)
    def test_weak_force(self):
        f=1e-7;z,_=wlc_observables(f,*BASE)
        self.assertAlmostEqual(z/(f*zero_force_msd(*BASE)/(3*4.114)),1,places=7)
    def test_angular_convergence(self):
        for f in [.1,.4,1.,5.5]:
            for spec in [BASE,MOD]:
                a=wlc_observables(f,*spec,modes=32)[0]
                b=wlc_observables(f,*spec,modes=64)[0]
                self.assertLess(abs(a-b),1e-7)
    def test_long_chain(self):
        f=.3;p=50.;L=1e7
        self.assertLess(abs(wlc_observables(f,p,L)[0]/L-long_wlc_fraction(f,p)),1e-5)
    def test_bounds_and_monotonicity(self):
        vals=[wlc_observables(f,*BASE)[0]/BASE[1] for f in [.001,.01,.1,1,5.5]]
        self.assertTrue(all(0<x<1 for x in vals));self.assertTrue(np.all(np.diff(vals)>0))
    def test_crossing(self):
        self.assertGreater(projected_ratio(.1,BASE,MOD),1)
        self.assertLess(projected_ratio(1.,BASE,MOD),1)
        f=crossover(BASE,MOD)
        self.assertAlmostEqual(projected_ratio(f,BASE,MOD),1,places=10)
    def test_equal_parameters(self):
        self.assertAlmostEqual(projected_ratio(.5,BASE,BASE),1,places=12)
    def test_gaussian_central(self):
        self.assertAlmostEqual(gaussian_mean_norm(0,1),2*np.sqrt(2/np.pi),places=12)
    def test_gaussian_quadrature(self):
        m=.8;s=1.
        def radial(r):
            return np.sqrt(2/np.pi)*r/(2*m*s)*(np.exp(-(r-m)**2/(2*s*s))-np.exp(-(r+m)**2/(2*s*s)))
        q=quad(lambda r:r*radial(r),0,12,epsabs=1e-11)[0]
        self.assertAlmostEqual(q,gaussian_mean_norm(m,s),places=10)
    def test_gaussian_match(self):
        r=matched_mean_gaussians()
        self.assertAlmostEqual(gaussian_mean_norm(r['force_mean_mu_in_sigma0'],1),gaussian_mean_norm(0,1.1),places=11)
        self.assertAlmostEqual(r['softening_centered_vector_variance'],1.21,places=12)
        self.assertGreater(r['radial_variance_ratio'],1)
    def test_input_errors(self):
        for spec in [(-1,100),(40,0)]:
            with self.assertRaises(ValueError):wlc_observables(.1,*spec)
        with self.assertRaises(ValueError):projected_ratio(0,BASE,MOD)
        with self.assertRaises(ValueError):matched_mean_gaussians(1)
if __name__=='__main__':unittest.main()
