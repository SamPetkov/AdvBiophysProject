import unittest
from dataclasses import replace
import numpy as np
from numpy.testing import assert_allclose
from model import (Parameters, speed, length_scale, boundary_load,
                   analytic_equilibrium, discrete_equilibrium, derivative,
                   grid, bernoulli, fluxes, simulate, equivalent_profile_parameters)

class AnalyticTests(unittest.TestCase):
    def test_invalid_parameters(self):
        for kw in ({'diffusion':0},{'removal':-1},{'transfer':1.2},{'load_per_kb':np.nan},
                   {'motor':'unknown'},{'unloaded_speed':0}):
            with self.assertRaises(ValueError): Parameters(**kw)
    def test_invalid_load(self):
        with self.assertRaises(ValueError):speed(-1,Parameters())
    def test_motor_monotone(self):
        for mode in ('exponential','hyperbolic'):
            p=Parameters(motor=mode)
            self.assertTrue(np.all(np.diff([speed(s,p) for s in np.linspace(0,4,41)])<0))
    def test_no_source(self):
        a=analytic_equilibrium(Parameters(load_per_kb=0))
        self.assertEqual(a['speed'],26);self.assertEqual(a['boundary_load'],0)
    def test_zero_speed_length_limit(self):
        p=Parameters();self.assertAlmostEqual(length_scale(0,p),np.sqrt(p.diffusion/p.removal))
    def test_characteristic_equation(self):
        for v in (.1,2,26,100):
            p=Parameters();l=length_scale(v,p)
            self.assertAlmostEqual(p.diffusion,v*l+p.removal*l*l,places=9)
    def test_fixed_point(self):
        for eta in (0,.3,1):
            for mode in ('exponential','hyperbolic'):
                p=Parameters(transfer=eta,motor=mode);a=analytic_equilibrium(p)
                self.assertAlmostEqual(speed(a['boundary_load'],p),a['speed'],places=10)
    def test_boundary_condition(self):
        p=Parameters(transfer=.3);a=analytic_equilibrium(p)
        lhs=(p.diffusion/a['length_kb']-a['speed'])*a['boundary_load']
        rhs=p.load_per_kb*a['speed']-p.transfer*a['speed']*a['boundary_load']
        self.assertAlmostEqual(lhs,rhs,places=10)
    def test_stationary_budget(self):
        for eta in (0,.2,1):
            a=analytic_equilibrium(Parameters(transfer=eta))
            self.assertLess(abs(a['budget_residual']),1e-12)
    def test_lower_removal_slows_broadens(self):
        for mode in ('exponential','hyperbolic'):
            for eta in (0,.5,1):
                states=[analytic_equilibrium(Parameters(removal=k,transfer=eta,motor=mode))
                        for k in np.logspace(-3,1,25)]
                self.assertTrue(np.all(np.diff([s['speed'] for s in states])>0))
                self.assertTrue(np.all(np.diff([s['length_kb'] for s in states])<0))
    def test_more_export_speeds_fork(self):
        v=[analytic_equilibrium(Parameters(transfer=e))['speed'] for e in np.linspace(0,1,11)]
        self.assertTrue(np.all(np.diff(v)>0))
    def test_load_upper_bound_with_export(self):
        for eta in (.2,.5,1):
            p=Parameters(removal=1e-7,transfer=eta)
            self.assertLess(analytic_equilibrium(p)['boundary_load'],p.load_per_kb/eta)
    def test_zero_removal_with_export(self):
        for mode in ('exponential','hyperbolic'):
            p=Parameters(removal=0,motor=mode,transfer=.5);a=analytic_equilibrium(p)
            self.assertAlmostEqual(a['boundary_load'],1.6)
            self.assertAlmostEqual(a['source_rate'],a['transfer_rate'])
            self.assertAlmostEqual(a['length_kb'],p.diffusion/a['speed'])
    def test_no_exit_no_steady_state(self):
        with self.assertRaises(ValueError):analytic_equilibrium(Parameters(removal=0,transfer=0))
    def test_fixed_speed_control_is_matched(self):
        p=Parameters();a=analytic_equilibrium(p)
        b=analytic_equilibrium(p,fixed_speed=a['speed'])
        assert_allclose(list(a.values()),list(b.values()),rtol=1e-13,atol=1e-12)
    def test_exact_profile_ambiguity(self):
        ref=Parameters();a=analytic_equilibrium(ref)
        for eta in (0,.25,.5,.75,1):
            p=equivalent_profile_parameters(ref,eta);b=analytic_equilibrium(p)
            for key in ('speed','length_kb','boundary_load','inventory'):
                self.assertAlmostEqual(a[key],b[key],places=10)
    def test_ambiguity_changes_removal_and_export(self):
        ref=Parameters();p=equivalent_profile_parameters(ref,0)
        self.assertGreater(p.removal,ref.removal)
        self.assertGreater(p.diffusion,ref.diffusion)
        self.assertEqual(analytic_equilibrium(p)['transfer_rate'],0)
    def test_source_is_per_distance(self):
        p=Parameters();a=analytic_equilibrium(p)
        self.assertAlmostEqual(a['source_rate']/a['speed'],p.load_per_kb)

class NumericalTests(unittest.TestCase):
    def test_bernoulli_limits(self):
        self.assertEqual(bernoulli(0),1)
        self.assertAlmostEqual(bernoulli(-100),100)
        self.assertGreaterEqual(bernoulli(1000),0)
    def test_bernoulli_identity(self):
        for z in (1e-8,.5,5,100):
            self.assertAlmostEqual(bernoulli(-z)-bernoulli(z),z,places=12)
    def test_flux_exact_zero_current_exponential(self):
        p=Parameters();h=3.;v=12.;x=np.arange(30)*h;u=np.exp(-v*x/p.diffusion)
        assert_allclose(fluxes(u,v,p,h),0,atol=3e-13)
    def test_grid_weights(self):
        _,w=grid(1234,64);self.assertAlmostEqual(w.sum(),1234)
    def test_exact_semidiscrete_balance(self):
        p=Parameters(transfer=.4);x,w=grid(500,64);u=.2+np.exp(-x/90)
        du,v,inj,tr,rem=derivative(u,p,w)
        self.assertAlmostEqual(np.dot(w,du),inj-tr-rem,places=10)
    def test_discrete_steady_residual(self):
        p=Parameters();x,w,u,v=discrete_equilibrium(p,2000,128)
        du,*_=derivative(u,p,w)
        self.assertLess(np.max(abs(du)),1e-11)
        self.assertGreaterEqual(u.min(),0)
    def test_spatial_convergence(self):
        p=Parameters(transfer=0);a=analytic_equilibrium(p);errors=[]
        for n in (64,128,256):
            x,w,u,v=discrete_equilibrium(p,20*a['length_kb'],n)
            errors.append(abs(u[0]-a['boundary_load']))
        self.assertGreater(errors[0]/errors[1],3.8);self.assertGreater(errors[1]/errors[2],3.8)
    def test_zero_removal_discrete_solution(self):
        p=Parameters(removal=0);a=analytic_equilibrium(p)
        x,w,u,v=discrete_equilibrium(p,2000,64)
        assert_allclose(u,p.load_per_kb*np.exp(-v*x/p.diffusion),rtol=1e-8,atol=1e-9)
    def test_initial_validation(self):
        with self.assertRaises(ValueError):simulate(Parameters(),[1,0])
        with self.assertRaises(ValueError):simulate(Parameters(),[0,1],intervals=8,initial=np.zeros(8))
    def test_zero_source_stays_zero(self):
        s=simulate(Parameters(load_per_kb=0),[0,1,2],intervals=16)
        assert_allclose(s['u'],0,atol=0)
    def test_transient_budget(self):
        s=simulate(Parameters(),np.linspace(0,20,21),intervals=64)
        self.assertLess(np.max(abs(s['budget_residual'])),2e-6)
        assert_allclose(s['injected'],.8*s['distance'],rtol=1e-10,atol=1e-9)
    def test_independent_integrators(self):
        p=Parameters(transfer=.5);t=np.linspace(0,15,31)
        a=simulate(p,t,intervals=32,method='BDF',rtol=1e-9,atol=1e-11)
        b=simulate(p,t,intervals=32,method='Radau',rtol=1e-10,atol=1e-12)
        assert_allclose(a['u'],b['u'],rtol=2e-6,atol=3e-8)
    def test_steady_initial_condition(self):
        p=Parameters();x,w,u,v=discrete_equilibrium(p,2000,64)
        s=simulate(p,[0,10,20],intervals=64,initial=u)
        assert_allclose(s['u'][-1],u,rtol=2e-8,atol=1e-10)
    def test_no_exit_inventory_grows(self):
        p=Parameters(removal=0,transfer=0)
        s=simulate(p,np.linspace(0,20,21),intervals=64)
        self.assertTrue(np.all(np.diff(s['inventory'])>0))
        assert_allclose(s['inventory'],s['injected'],rtol=1e-8,atol=1e-7)

if __name__=='__main__':unittest.main()
