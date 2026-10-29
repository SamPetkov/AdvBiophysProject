import unittest
import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp
from channels import Parameters, base, binding_rates, step, clamped_equilibrium, pulse_response, cycle, periodic

class ChannelTests(unittest.TestCase):
    def test_equal_affinity_ratio(self):
        a=np.array([1.,2.,7.])
        for alpha in [0.,.5,1.]:
            on,off=binding_rates(a,3.,.03,alpha)
            assert_allclose(on/off,100*a)
    def test_unbiased_rates_identical(self):
        for alpha in [0.,.5,1.]:
            on,off=binding_rates(np.ones(4),3.,.03,alpha)
            assert_allclose(on,3.); assert_allclose(off,.03)
    def test_rate_validation(self):
        for a,alpha in [(0.,0.),(-1.,1.),(np.nan,.5),(1.,1.1)]:
            with self.assertRaises(ValueError): binding_rates(a,3.,.03,alpha)
    def test_parameter_validation(self):
        with self.assertRaises(ValueError): Parameters(alpha=-.1).validate()
    def test_update_conservation(self):
        B=np.array([.01,.05,.04]); C=np.array([.1,.1,.2])
        for alpha in [0.,.5,1.]:
            on,off=binding_rates([1.,3.,7.],3.,.03,alpha)
            b,f=step(B,C,.02,10.,on,off,supply=.07)
            self.assertAlmostEqual(b.sum()+f,.19,places=12)
    def test_update_bounds_large_step(self):
        on,off=binding_rates([100.,2.],30.,3.,.5)
        b,f=step([.1,.0],[.1,.2],.02,100.,on,off)
        self.assertTrue(np.all(b>=0) and np.all(b<=np.array([.1,.2])))
        self.assertGreaterEqual(f,0.)
    def test_zero_pool_no_turnover_cannot_recruit(self):
        b,f=step([.04,.02],[.1,.1],0.,100.,[1e5,2e5],[0.,0.])
        assert_allclose(b,[.04,.02]); self.assertEqual(f,0.)
    def test_empty_system(self):
        b,f=step([0.,0.],[1.,1.],0.,1.,[1.,2.],[.1,.1])
        assert_allclose(b,0.); self.assertEqual(f,0.)
    def test_zero_time(self):
        b,f=step([.04,.02],[.1,.1],.02,0.,[2.,2.],[.1,.1])
        assert_allclose(b,[.04,.02]); self.assertAlmostEqual(f,.02)
    def test_invalid_update(self):
        with self.assertRaises(ValueError):step([.2],[.1],.1,1.,1.,.1)
    def test_same_finite_pool_equilibrium(self):
        C=np.array([.1,.3,.6]);a=np.array([7.,2.,1.]);B,F=clamped_equilibrium(C,.3,a,3.,.03)
        for alpha in [0.,.5,1.]:
            on,off=binding_rates(a,3.,.03,alpha)
            assert_allclose(on*F*(C-B)-off*B,0.,atol=1e-14)
            b,f=step(B,C,F,12.,on,off)
            assert_allclose(b,B,atol=1e-13);self.assertAlmostEqual(f,F,places=12)
    def test_equilibrium_conservation(self):
        B,F=clamped_equilibrium([.1,.9],.3,[7.,1.],3.,.03)
        self.assertAlmostEqual(B.sum()+F,.3,places=12)
    def test_shared_pool_against_independent_ode(self):
        C=np.array([.1,.3,.6]);B0=np.array([.01,.04,.08]);F0=.17
        on,off=binding_rates([7.,2.,1.],3.,.03,.5);total=B0.sum()+F0
        def rhs(t,B):return on*(total-B.sum())*(C-B)-off*B
        ref=solve_ivp(rhs,[0.,1.],B0,rtol=1e-11,atol=1e-13).y[:,-1]
        errors=[]
        for dt in [.02,.01,.005]:
            B,F=B0.copy(),F0
            for _ in range(round(1/dt)):B,F=step(B,C,F,dt,on,off)
            errors.append(max(abs(B-ref)))
        self.assertLess(errors[1],.55*errors[0]);self.assertLess(errors[2],.55*errors[1])
    def test_pulse_against_independent_ode(self):
        for alpha in [0.,.5,1.]:
            on,off=binding_rates(7.,.015,.03,alpha)
            sol=solve_ivp(lambda t,y:on*(1-y)-off*y,[0,4],[1/3],rtol=1e-11,atol=1e-13)
            self.assertAlmostEqual(sol.y[0,-1],pulse_response(4.,alpha=alpha),places=10)
    def test_pulse_endpoint_continuity(self):
        self.assertLess(abs(pulse_response(4.-1e-9)-pulse_response(4.+1e-9)),1e-9)
    def test_pulse_channel_ordering(self):
        self.assertGreater(pulse_response(4.,alpha=1.),pulse_response(4.,alpha=.5))
        self.assertGreater(pulse_response(4.,alpha=.5),pulse_response(4.,alpha=0.))
    def test_pulse_equilibrium_limit(self):
        for alpha in [0.,.5,1.]:
            self.assertAlmostEqual(pulse_response(1e5,alpha=alpha,exposure=1e6),7/9,places=12)
    def test_pulse_enhancement_ratio_bound(self):
        for a in [1.1,2.,7.,20.]:
            for T in [.1,1.,10.,100.]:
                d1=float(pulse_response(T,a=a,exposure=T,alpha=1.))-1/3
                d0=float(pulse_response(T,a=a,exposure=T,alpha=0.))-1/3
                self.assertGreaterEqual(d1/d0,1.-1e-10);self.assertLessEqual(d1/d0,a+1e-10)
    def test_baseline_exact_recovery(self):
        p=Parameters(cells=8,length_kb=100.,dt_min=.1)
        a=cycle(p);b=base.cycle(base.Parameters(cells=8,length_kb=100.,dt_min=.1))
        assert_allclose(a['B'],b['B'],atol=1e-14);self.assertAlmostEqual(a['F'],b['F'],places=13)
        for x,y in zip(a['snapshots'],b['snapshots']):assert_allclose(x['occupancy'],y['occupancy'],atol=1e-13)
    def test_cycle_all_channels_accounting(self):
        for alpha in [0.,.5,1.]:
            r=cycle(Parameters(cells=8,length_kb=100.,dt_min=.05,alpha=alpha))
            self.assertLess(r['mass_error'],1e-11);self.assertLess(r['load_budget_error'],1e-10)
            self.assertAlmostEqual(r['B'].sum()+r['F'],.6,places=11)
    def test_common_birth_no_recognition_channels_identical(self):
        kwargs=dict(cells=8,length_kb=100.,dt_min=.05,affinity_gain=0.)
        a=cycle(Parameters(alpha=0.,**kwargs));b=cycle(Parameters(alpha=1.,**kwargs))
        assert_allclose(a['B'],b['B'],atol=0.);self.assertEqual(a['F'],b['F'])
    def test_periodic_small_system(self):
        r=periodic(Parameters(cells=8,length_kb=100.,dt_min=.1),max_cycles=30)
        self.assertTrue(r['periodic_converged']);self.assertAlmostEqual(r['birth_B'].sum()+r['birth_F'],.3,places=11)
    def test_invalid_birth_state(self):
        with self.assertRaises(ValueError):cycle(Parameters(cells=8),np.ones(8),0.)
    def test_no_synthesis_periodic_rejected(self):
        with self.assertRaises(ValueError):periodic(Parameters(synthesis=False))

class FastTests(unittest.TestCase):
    def test_fast_step_matches_reference_random_states(self):
        from fast_step import advance
        rng=np.random.default_rng(31)
        for alpha in [0.,.5,1.]:
            for copied in [0,3,8]:
                p=Parameters(cells=8,alpha=alpha,hopping=.2)
                C=np.ones(8)/8;C[:copied]*=2;B=C*rng.random(8)*.6
                s=rng.random(8)*.1;s[:copied]=0;F=.05;dt=.04;dx=250.;vol=1.4;supply=.001
                st,inj,rem=base.load_step(s[copied:],(B/C)[copied:],dt,dx,p)
                sr=s.copy();sr[copied:]=st;a=1+p.affinity_gain*sr/(p.half_load+sr)
                on,off=binding_rates(a,p.kon,p.koff,alpha)
                br,fr=step(B,C,F,dt,on,off,vol,supply)
                b,f,ss,ii,rr=advance(B,C,F,s,copied,dt,dx,vol,supply,p.kon,p.koff,p.affinity_gain,p.half_load,p.diffusivity,p.basal_removal,p.feedback,p.hopping,p.source_per_kb*p.speed_kb_min,alpha)
                assert_allclose(b,br,atol=1e-13);self.assertAlmostEqual(f,fr,places=12)
                assert_allclose(ss,sr,atol=1e-13);self.assertAlmostEqual(ii,inj,places=12);self.assertAlmostEqual(rr,rem,places=12)
    def test_fast_cycle_matches_reference(self):
        from dataclasses import replace
        for alpha in [0.,.5,1.]:
            p=Parameters(cells=8,length_kb=100.,dt_min=.1,alpha=alpha)
            a=cycle(p);b=cycle(replace(p,fast=True))
            assert_allclose(a['B'],b['B'],atol=1e-12)
            assert_allclose(a['snapshots'][-1]['occupancy'],b['snapshots'][-1]['occupancy'],atol=1e-11)
    def test_fast_fullsize_cycle_matches_reference(self):
        from dataclasses import replace
        p=Parameters(cells=80,dt_min=.05)
        a=cycle(p);b=cycle(replace(p,fast=True))
        assert_allclose(a['B'],b['B'],atol=1e-11)
        self.assertLess(b['mass_error'],1e-10)

if __name__=='__main__': unittest.main()
