"""Independent numerical checks of the literature-driven model restrictions."""
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from model import Parameters, displacement
from literature_checks import (isotropic_mean_norm, polar_mean_norm, polarisation,
    signed_source_tails, signed_source_displacement, crossing_from_tails,
    absolute_segment_change)

class TestLiteratureRestrictions(unittest.TestCase):
    def test_correlated_affine_strain_can_compress_isotropic_segments(self):
        from literature_checks import affine_axial_mean_norm
        self.assertLess(affine_axial_mean_norm(1., -.1), 1.)
        self.assertGreater(affine_axial_mean_norm(1., .1), 1.)

    def test_affine_small_strain_derivative(self):
        from literature_checks import affine_axial_mean_norm
        h=1e-5
        derivative=(affine_axial_mean_norm(1., h)-affine_axial_mean_norm(1., -h))/(2*h)
        self.assertAlmostEqual(derivative, 1/3, places=9)

    def test_isotropic_exact_vs_independent_quadrature(self):
        for q in (-2.,-.4,0.,.2,1.5):
            numerical=quad(lambda mu:.5*np.sqrt(1+q*q+2*q*mu),-1,1,epsabs=1e-11)[0]
            self.assertAlmostEqual(isotropic_mean_norm(1.,q),numerical,places=10)

    def test_symmetric_orientation_cannot_compress(self):
        for q in np.linspace(-2,2,21):
            self.assertGreaterEqual(polar_mean_norm(1.,q,0),1-1e-12)
            self.assertAlmostEqual(polar_mean_norm(1.,q,0),polar_mean_norm(1.,-q,0),places=11)

    def test_first_derivative_is_polarisation(self):
        h=1e-5
        for beta in (0.,.25,1.,4.):
            derivative=(polar_mean_norm(1.,h,beta)-polar_mean_norm(1.,-h,beta))/(2*h)
            self.assertAlmostEqual(derivative,polarisation(beta),places=9)

    def test_second_derivative_is_orientation_weighted(self):
        h=1e-4
        for beta in (0.,1.,4.):
            density=(lambda mu:.5) if beta==0 else (lambda mu:beta/(-np.expm1(-2*beta))*np.exp(beta*(mu-1)))
            expected=quad(lambda mu:(1-mu*mu)*density(mu),-1,1)[0]
            actual=(polar_mean_norm(1.,h,beta)-2+polar_mean_norm(1.,-h,beta))/h**2
            self.assertAlmostEqual(actual,expected,places=6)

    def test_oriented_segment_can_compress(self):
        self.assertLess(polar_mean_norm(1.,-.1,4.),1)
        self.assertGreater(polar_mean_norm(1.,.1,4.),1)

    def test_dipole_tail_signs_block_crossing_formula(self):
        p=Parameters();z=[-5.,5.];w=[1.,-1.]
        Aa,Ab=signed_source_tails(z,w,p)
        self.assertLess(Aa*Ab,0)
        with self.assertRaises(ValueError):crossing_from_tails(20,Aa,Ab,(-5,5),p)
        for x in np.linspace(-14.9,14.9,51):
            delta=signed_source_displacement(x+20,z,w,p)-signed_source_displacement(x-20,z,w,p)
            self.assertLess(delta,0)

    def test_positive_source_crossing_still_exact(self):
        p=Parameters();z=[-5.,5.];w=[.3,.7]
        Aa,Ab=signed_source_tails(z,w,p)
        for n in (20.,40.,80.):
            root=brentq(lambda x:float(signed_source_displacement(x+n,z,w,p)-signed_source_displacement(x-n,z,w,p)),5-n,n-5)
            self.assertAlmostEqual(root,crossing_from_tails(n,Aa,Ab,(-5,5),p),places=10)

    def test_source_sink_force_balance(self):
        p=Parameters(); z=[-5.,5.];w=[1.,-.4]
        edges=[-np.inf,*z,np.inf]
        integral=sum(quad(lambda x:float(signed_source_displacement(x,z,w,p)),a,b,epsabs=1e-12)[0] for a,b in zip(edges[:-1],edges[1:]))
        self.assertAlmostEqual(p.k*integral,p.J*sum(w),places=10)

    def test_kinematic_multiscale_identity(self):
        p=Parameters();x=np.linspace(-500,500,501);n=20.;m=35.
        np.testing.assert_allclose(absolute_segment_change(x,n+m,p),
            absolute_segment_change(x+m,n,p)+absolute_segment_change(x-n,m,p),atol=1e-16)

    def test_signed_area_for_local_displacement(self):
        n=20.;p=Parameters()
        area=sum(quad(lambda x:float(absolute_segment_change(x,n,p)),a,b,epsabs=1e-11)[0]
                 for a,b in [(-np.inf,-n),(-n,n),(n,np.inf)])
        self.assertAlmostEqual(area,0.,places=9)

    def test_reject_invalid_inputs(self):
        with self.assertRaises(ValueError):polar_mean_norm(1.,.1,-1.)
        with self.assertRaises(ValueError):isotropic_mean_norm(0.,.1)
        with self.assertRaises(ValueError):signed_source_tails([0.],[np.nan])
        with self.assertRaises(ValueError):crossing_from_tails(1,1,1,(-5,5))

if __name__=='__main__':unittest.main(verbosity=2)
