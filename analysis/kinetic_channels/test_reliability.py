"""Regression tests for root scaling and independently identifiable protocols."""
import unittest
import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
from channels import step, clamped_equilibrium, Parameters, periodic, pulse_response, base
from fast_step import advance
from observation_design import Pulse,match_rising_trace,infer_alpha,most_separated_delay,sensitivities

class RootScalingTests(unittest.TestCase):
    def setUp(self):
        self.B=np.array([.02,.03,.04]);self.C=np.array([.1,.2,.3]);self.F=.1
        self.on=np.array([3.,6.,9.]);self.off=np.array([.03,.02,.01])
    def test_reference_unit_invariance(self):
        ref=step(self.B,self.C,self.F,.5,self.on,self.off)
        for q in (1e-24,1e-18,1e-12,1.,1e12,1e24):
            b,f=step(q*self.B,q*self.C,q*self.F,.5,self.on,self.off,q)
            assert_allclose(b/q,ref[0],rtol=2e-13,atol=0)
            self.assertAlmostEqual(f/q,ref[1],places=13)
            self.assertLess(abs((b.sum()+f)/(q*(self.B.sum()+self.F))-1),5e-14)
    def test_equilibrium_unit_invariance(self):
        ref=clamped_equilibrium(self.C,.3,np.array([1.,3.,7.]),3.,.03)
        for q in (1e-24,1e-12,1.,1e12,1e24):
            b,f=clamped_equilibrium(q*self.C,q*.3,np.array([1.,3.,7.]),3.,.03,q)
            assert_allclose(b/q,ref[0],rtol=2e-13,atol=0)
            self.assertAlmostEqual(f/q,ref[1],places=13)
    def test_fast_unit_invariance(self):
        def run(q):
            return advance(q*self.B,q*self.C,q*self.F,np.zeros(3),3,.5,1.,q,0.,3.,.03,6.,.02,1000.,.08,.4,0.,0.,.5)
        ref=run(1.)
        for q in (1e-24,1e-12,1e12,1e24):
            b,f,*_=run(q);assert_allclose(b/q,ref[0],rtol=2e-13,atol=0)
            self.assertAlmostEqual(f/q,ref[1],places=13)
    def test_zero_time_with_supply_exact(self):
        b,f=step(self.B,self.C,self.F,0.,self.on,self.off,supply=.02)
        assert_allclose(b,self.B,atol=0.,rtol=0.)
        self.assertEqual(f,self.F+.02)
    def test_periodic_invalid_limits(self):
        for m,t in ((0,1e-6),(-1,1e-6),(2,0),(2,np.nan)):
            with self.assertRaises(ValueError):periodic(Parameters(cells=8,length_kb=100.),max_cycles=m,tol=t)
    def test_periodic_nonconvergence_fails_explicitly(self):
        with self.assertRaises(RuntimeError):periodic(Parameters(cells=8,length_kb=100.,fast=True),max_cycles=1,tol=1e-14)
    def test_periodic_diagnostic_opt_out(self):
        r=periodic(Parameters(cells=8,length_kb=100.,fast=True),max_cycles=1,tol=1e-14,require_converged=False)
        self.assertFalse(r['periodic_converged'])

    def test_tiny_capacity_violation_rejected(self):
        with self.assertRaises(ValueError):
            step([2e-20],[1e-20],1e-20,.5,3.,.03,1e-20)
    def test_split_against_coupled_ode(self):
        from verify_release import split_oracle
        for alpha in (0.,.5,1.):
            rows=split_oracle(alpha)
            for old,new in zip(rows[:-1],rows[1:]):
                self.assertLess(new['max_occupancy_error'],.65*old['max_occupancy_error'])
                self.assertLess(new['max_load_error'],.65*old['max_load_error'])
            self.assertLess(max(x['relative_protein_error'] for x in rows),1e-12)

class MeasurementDesignTests(unittest.TestCase):
    def test_rising_trace_exact_degeneracy(self):
        p=Pulse();t=np.linspace(0,p.duration,71)
        for alpha in (0.,.5,1.):
            assert_allclose(match_rising_trace(p,alpha).values(t),p.values(t),atol=2e-16,rtol=0.)
    def test_post_release_separates_candidates(self):
        p=Pulse();q=match_rising_trace(p,0.)
        self.assertGreater(p.values(10.)-q.values(10.),.1)
    def test_recovery_of_alpha(self):
        for alpha in (0.,.25,.5,.75,1.):
            p=Pulse(alpha=alpha)
            self.assertAlmostEqual(infer_alpha(p.initial,p.affinity,p.biased_rate,p.basal_rate),alpha,places=13)
    def test_out_of_family_rates_rejected(self):
        with self.assertRaises(ValueError):infer_alpha(1/3,7.,100.,.045)
    def test_no_affinity_is_nonidentifiable(self):
        with self.assertRaises(ValueError):Pulse(affinity=1.).values([0.,1.])
    def test_best_delay_independent_optimization(self):
        p=Pulse();q=match_rising_trace(p,0.)
        exact=most_separated_delay(p.basal_rate,q.basal_rate)
        fit=minimize_scalar(lambda u: -(p.values(p.duration+u)-q.values(q.duration+u)),bounds=(0,100),method='bounded')
        self.assertAlmostEqual(exact,fit.x,places=5)
    def test_equal_rates_no_design(self):
        with self.assertRaises(ValueError):most_separated_delay(.1,.1)
    def test_two_stage_independent_ode(self):
        for alpha in (0.,.5,1.):
            p=match_rising_trace(Pulse(),alpha)
            on=p.biased_rate*p.biased_equilibrium;off=p.biased_rate-on
            sol=solve_ivp(lambda t,y: on*(1-y)-off*y,(0,p.duration),[p.initial],rtol=1e-11,atol=1e-13)
            on0=p.initial*p.basal_rate;off0=(1-p.initial)*p.basal_rate
            fin=solve_ivp(lambda t,y:on0*(1-y)-off0*y,(p.duration,20),sol.y[:,-1],rtol=1e-11,atol=1e-13)
            self.assertAlmostEqual(fin.y[0,-1],p.values(20.),places=10)
    def test_sensitivities_finite_difference(self):
        from dataclasses import replace
        p=Pulse(alpha=.4);t=np.array([0.,.3,2.,4.,5.,11.]);h=1e-5
        finite=np.column_stack(((replace(p,basal_rate=p.basal_rate*np.exp(h)).values(t)-replace(p,basal_rate=p.basal_rate*np.exp(-h)).values(t))/(2*h),
            (replace(p,alpha=p.alpha+h).values(t)-replace(p,alpha=p.alpha-h).values(t))/(2*h)))
        assert_allclose(sensitivities(p,t),finite,rtol=2e-8,atol=2e-11)
    def test_rise_only_rank_one(self):
        self.assertEqual(np.linalg.matrix_rank(sensitivities(Pulse(),[.5,1.,2.,4.]),tol=1e-12),1)
    def test_on_off_rank_two(self):
        self.assertEqual(np.linalg.matrix_rank(sensitivities(Pulse(),[.5,1.,2.,4.,8.,12.]),tol=1e-12),2)
    def test_invalid_protocol(self):
        for p in (Pulse(initial=0),Pulse(alpha=2),Pulse(duration=-1),Pulse(basal_rate=np.nan)):
            with self.assertRaises(ValueError):p.values([0.,1.])
    def test_negative_times(self):
        with self.assertRaises(ValueError):Pulse().values([-1.])
    def test_extreme_pulse_does_not_evaluate_overflowing_unused_branch(self):
        with np.errstate(over='raise',invalid='raise'):
            for alpha in (0.,.5,1.):
                y=pulse_response(np.array([0.,1e-10,1e5,1e6,2e6]),
                                 alpha=alpha,exposure=1e6)
                self.assertTrue(np.isfinite(y).all())
                self.assertAlmostEqual(y[0],1/3)
                self.assertAlmostEqual(y[2],7/9)
                self.assertAlmostEqual(y[-1],1/3)


if __name__=='__main__':unittest.main()
