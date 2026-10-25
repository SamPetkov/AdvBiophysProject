import unittest
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from model import (Parameters, displacement, segment_strain, zero_crossing,
                   extended_displacement, extended_zero_prediction, memory_response,
                   finite_difference_solution)

class TestMovingForceNull(unittest.TestCase):
    def test_tail_equations_and_flux_jump(self):
        p=Parameters(); a,b=p.lengths
        self.assertAlmostEqual(p.D/a**2-p.v/a-p.k,0.,places=13)
        self.assertAlmostEqual(p.D/b**2+p.v/b-p.k,0.,places=13)
        self.assertAlmostEqual(p.D*(-1/a-1/b)*p.J/p.q,-p.J,places=13)

    def test_tail_invariants_and_inversion(self):
        for v in (6.5,13.,26.,52.,104.):
            p=Parameters(v=v); a,b=p.lengths
            self.assertAlmostEqual(a*b,p.D/p.k,places=9)
            self.assertAlmostEqual(b-a,v/p.k,places=11)
            self.assertAlmostEqual(v*a*b/(b-a),p.D,places=9)
            self.assertAlmostEqual(v/(b-a),p.k,places=13)

    def test_both_width_trends_in_one_field(self):
        ls=np.array([Parameters(v=v).lengths for v in (6.5,13.,26.,52.,104.)])
        self.assertTrue(np.all(np.diff(ls[:,0])<0))
        self.assertTrue(np.all(np.diff(ls[:,1])>0))

    def test_total_load(self):
        p=Parameters()
        total=quad(lambda x:float(displacement(x,p)),-np.inf,0)[0]
        total+=quad(lambda x:float(displacement(x,p)),0,np.inf)[0]
        self.assertAlmostEqual(total,p.J/p.k,places=9)

    def test_signed_segment_distance_and_zero(self):
        p=Parameters(J=400.); c=1.
        for n in (10.,20.,40.,80.):
            z=brentq(lambda x:float(segment_strain(x,n,p,c)),-n,n)
            self.assertAlmostEqual(z,zero_crossing(n,p),places=10)
            x=np.linspace(-400,400,2001)
            d=np.abs(2*n*c+displacement(x+n,p)-displacement(x-n,p))
            np.testing.assert_allclose(d/(2*n*c)-1,segment_strain(x,n,p,c),atol=3e-16)
            self.assertTrue(np.all(segment_strain(x[x<z],n,p,c)>0))
            self.assertTrue(np.all(segment_strain(x[x>z],n,p,c)<0))

    def test_zero_shift_survives_positive_baseline_and_origin_offset(self):
        p=Parameters(J=400.); offset=37.
        def x0(s): return s+15*np.tanh(s/60)
        nvals=(20.,40.,80.); measured=[]
        for n in nvals:
            def observed(x):
                base=x0(x+n)-x0(x-n)
                change=displacement(x+n,p)-displacement(x-n,p)
                return (base+change)/base-1
            z=brentq(observed,-n,n)
            self.assertAlmostEqual(z,zero_crossing(n,p),places=9)
            measured.append(z-offset)
        a,b=p.lengths
        np.testing.assert_allclose(np.diff(measured)/np.diff(nvals),(a-b)/(a+b),atol=1e-10)

    def test_matched_peak_ratio(self):
        p=Parameters(J=400.); a,b=p.lengths
        for n in (10.,20.,40.,80.):
            ratio=abs(segment_strain(n,n,p))/segment_strain(-n,n,p)
            expected=(-np.expm1(-2*n/a))/(-np.expm1(-2*n/b))
            self.assertAlmostEqual(float(ratio),expected,places=12)
            self.assertGreater(ratio,1.)

    def test_strain_signed_area_cancels(self):
        p=Parameters(J=400.); n=20.
        total=sum(quad(lambda x:float(segment_strain(x,n,p)),a,b,epsabs=1e-10)[0]
                  for a,b in [(-np.inf,-n),(-n,n),(n,np.inf)])
        self.assertAlmostEqual(total,0.,places=8)

    def test_source_shape_does_not_change_zero_shift_slope(self):
        p=Parameters(J=400.); offsets=np.array([-6.,4.]); weights=np.array([.4,.6])
        roots=[]; ns=np.array([20.,40.,60.,80.]); a,b=p.lengths
        for n in ns:
            f=lambda x:float(extended_displacement(x+n,offsets,weights,p)-extended_displacement(x-n,offsets,weights,p))
            z=brentq(f,offsets.max()-n,offsets.min()+n)
            roots.append(z)
            self.assertAlmostEqual(z,extended_zero_prediction(n,offsets,weights,p),places=10)
        np.testing.assert_allclose(np.diff(roots)/np.diff(ns),(a-b)/(a+b),atol=1e-12)

    def test_positive_readout_keeps_sign_and_front_length(self):
        p=Parameters(); a,b=p.lengths
        for tau in (.1,2.,b/p.v,12.,40.):
            x=np.linspace(-3000,100,1001)
            self.assertGreaterEqual(memory_response(x,tau,p).min(),0)
            expected=np.exp(-70/a)
            self.assertAlmostEqual(float(memory_response(90.,tau,p)/memory_response(20.,tau,p)),expected,places=13)

    def test_memory_formula_against_independent_quadrature(self):
        p=Parameters(); a,b=p.lengths
        for tau in (2.,b/p.v,12.):
            for x in (-300.,-50.,0.,50.):
                fun=lambda t:np.exp(-t/tau)/tau*float(displacement(x+p.v*t,p))
                split=max(0.,-x/p.v)
                val=quad(fun,0,split,epsabs=1e-13)[0] if split else 0.
                val+=quad(fun,split,np.inf,epsabs=1e-13)[0]
                self.assertAlmostEqual(float(memory_response(x,tau,p)),val,places=10)

    def test_independent_bvp_refines(self):
        p=Parameters(); errors=[]
        for h in (2.,1.,.5):
            x,u=finite_difference_solution(p,dx=h)
            self.assertGreaterEqual(u.min(),-1e-14)
            errors.append(float(np.max(np.abs(u-displacement(x,p)))/(p.J/p.q)))
        self.assertLess(errors[-1],5e-5)
        self.assertLess(errors[1],.3*errors[0])
        self.assertLess(errors[2],.3*errors[1])

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError): Parameters(k=0).validate()
        with self.assertRaises(ValueError): segment_strain(0.,20.,Parameters(J=1e6))
        with self.assertRaises(ValueError): extended_zero_prediction(1.,[-6,4],[.4,.6])

if __name__=='__main__': unittest.main(verbosity=2)
