import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from bridge_model import equilibrium,mean_norm,isotropic_mean,segment_statistics,released_rank_one,force_control,quench,analytic_unconfined
from reproduce import load_inputs,mask,integral_fit,direct_fit,ideal_estimate,TIMES,run

class ReproductionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows,cls.forks=load_inputs()
        cls.tmp=tempfile.TemporaryDirectory();cls.summary=run(cls.tmp.name)
    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()
    def test_all_published_numbers(self):
        self.assertEqual(self.summary['entries_reproduced'],58)
        self.assertLess(self.summary['max_table_error_min'],1e-9)
    def test_ahead_100kb_reproduction(self):self.assertAlmostEqual(self.summary['ahead_100kb_t30_to75_mean'],-0.05384446899741187,places=13)
    def test_sparse_sampling(self):self.assertEqual(self.summary['counts_by_points'],{'4':46,'5':12})
    def test_direct_status_reproduction(self):
        self.assertEqual(self.summary['fit_status']['published'],{'finite':33,'fast_boundary':22,'slow_boundary':3})
    def test_completion_mask(self):
        self.assertEqual(self.summary['fit_status']['completion'],{'fast_boundary':30,'finite':19,'insufficient':9})
    def test_integral_calibration(self):
        t=np.arange(6)*15.
        for tau in [2.,5.,10.,20.,50.]:
            fit=integral_fit(t,.02+.13*np.exp(-t/tau))
            self.assertAlmostEqual(fit['tau'],float(ideal_estimate(tau,15)),places=9)
    def test_nonuniform_exponential_direct_fit(self):
        t=np.array([0.,10.,25.,40.,60.]);fit=direct_fit(t,.03+.12*np.exp(-t/13.))
        self.assertEqual(fit['status'],'finite');self.assertAlmostEqual(fit['tau'],13,places=5)
    def test_fast_boundary(self):self.assertEqual(direct_fit(np.arange(4)*15.,[.2,.03,.03,.03])['status'],'fast_boundary')
    def test_slow_boundary(self):self.assertEqual(direct_fit(np.arange(4)*15.,[.3,.2,.1,0.])['status'],'slow_boundary')
    def test_insufficient(self):self.assertEqual(direct_fit([0,10,20],[1,.5,.2])['status'],'insufficient')
    def test_negative_entries_have_negative_amplitudes(self):
        for r in self.rows[self.rows.paper_tau_min<0].itertuples():
            y=np.array([getattr(r,f'y{int(t)}') for t in TIMES]);keep=mask(r.center_kb,r.halfwidth_kb)
            fit=integral_fit(TIMES[keep],y[keep]);self.assertLess(fit['amplitude'],0);self.assertGreater(fit['rate'],0)
    def test_published_completion_are_not_assumed_equal(self):
        f=self.forks[['right_fork_bin','left_fork_bin']].to_numpy()
        self.assertTrue(any(not np.array_equal(mask(r.center_kb,r.halfwidth_kb),mask(r.center_kb,r.halfwidth_kb,f,'completion')) for r in self.rows.itertuples()))
    def test_input_contract(self):
        self.assertEqual(len(self.rows),58);self.assertEqual(len(self.forks),6)
        self.assertTrue(np.all(self.rows.y0==0))

class NetworkTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.base=equilibrium();cls.release=equilibrium(strength=0)
    def test_isotropic_formula(self):
        m=np.array([[0,0,x] for x in [0,.01,.1,1,10,30.]])
        s=np.array([1.,.5,.1,1,3,5]);v=np.repeat(s[:,None]**2,3,axis=1)
        np.testing.assert_allclose(mean_norm(m,v,256),isotropic_mean(m[:,2],s),rtol=1e-10,atol=1e-10)
    def test_anisotropic_quadrature_convergence(self):
        m=np.array([[0,0,1.],[0,0,10.],[0,0,0.]])
        v=np.array([[.03,.03,2.],[.02,.02,4.],[1.,.1,5.]])
        np.testing.assert_allclose(mean_norm(m,v,128),mean_norm(m,v,256),rtol=1e-8)
    def test_mean_not_rms(self):
        d=float(mean_norm(np.zeros(3),np.ones(3)))
        self.assertAlmostEqual(d,np.sqrt(8/np.pi),places=10);self.assertLess(d,np.sqrt(3))
    def test_rank_one_fresh_assembly(self):
        updated=released_rank_one(self.base)
        np.testing.assert_allclose(updated.mean,self.release.mean,atol=3e-12)
        np.testing.assert_allclose(updated.cov,self.release.cov,atol=3e-12)
    def test_rank_one_radial(self):
        before=equilibrium(transverse=.05);after=equilibrium(strength=0,transverse=.05)
        np.testing.assert_allclose(released_rank_one(before).cov,after.cov,atol=3e-12)
    def test_covariance_change_psd(self):
        for a in range(3):self.assertGreaterEqual(np.linalg.eigvalsh(self.release.cov[a]-self.base.cov[a]).min(),-1e-11)
    def test_force_balance_and_covariance(self):
        forced=force_control(self.base,.1)
        self.assertAlmostEqual(float((forced.force-self.base.force).sum()),0,places=12)
        np.testing.assert_array_equal(forced.cov,self.base.cov)
    def test_zero_polar_extension_no_compression(self):
        b=segment_statistics(equilibrium(separation=0));a=segment_statistics(equilibrium(separation=0,strength=0))
        self.assertGreaterEqual(float(np.min(a['mean_distance']/b['mean_distance']-1)),-1e-10)
    def test_single_anchor_no_compression(self):
        b=segment_statistics(equilibrium(separation=0,both_ends=False));a=segment_statistics(equilibrium(separation=0,both_ends=False,strength=0))
        self.assertGreaterEqual(float(np.min(a['mean_distance']/b['mean_distance']-1)),-1e-10)
    def test_tension_generates_opposite_signs(self):
        b=segment_statistics(self.base);a=segment_statistics(self.release);e=a['mean_distance']/b['mean_distance']-1
        self.assertGreater(e[b['center']==36][0],.09);self.assertLess(e[b['center']==56][0],-.01)
    def test_compensation_is_broad(self):
        b=segment_statistics(self.base);a=segment_statistics(self.release);e=a['mean_distance']/b['mean_distance']-1
        outside=(b['center']<=20)|(b['center']>=52)
        self.assertLess(np.ptp(e[outside]),1e-9)
    def test_soft_transverse_confinement(self):
        b=segment_statistics(equilibrium(transverse=.05));a=segment_statistics(equilibrium(strength=0,transverse=.05))
        e=a['mean_distance']/b['mean_distance']-1
        self.assertGreater(e[b['center']==36][0],0);self.assertLess(e[b['center']==56][0],0)
    def test_fixed_endpoints(self):
        np.testing.assert_array_equal(self.base.mean[[0,-1],2],[-10,10])
        np.testing.assert_array_equal(self.base.cov[:,[0,-1],:],0)
    def test_quench_initial_state(self):
        q=quench(self.base,self.release,0)
        np.testing.assert_allclose(q.mean,self.base.mean,atol=1e-11);np.testing.assert_allclose(q.cov,self.base.cov,atol=1e-11)
    def test_quench_stationary(self):
        q=quench(self.base,self.base,30)
        np.testing.assert_allclose(q.mean,self.base.mean,atol=1e-11);np.testing.assert_allclose(q.cov,self.base.cov,atol=1e-11)
    def test_quench_long_time(self):
        q=quench(self.base,self.release,10000)
        np.testing.assert_allclose(q.mean,self.release.mean,atol=1e-11);np.testing.assert_allclose(q.cov,self.release.cov,atol=1e-11)
    def test_equilibrium_lyapunov(self):
        for a in range(3):
            H=self.base.hessian[a];C=self.base.cov[a][np.ix_(self.base.free,self.base.free)]
            np.testing.assert_allclose(H@C+C@H,2*np.eye(len(H)),atol=2e-12)
    def test_quench_covariance_positive(self):
        for t in [1.,10.,100.]:
            q=quench(self.base,self.release,t)
            self.assertGreater(np.linalg.eigvalsh(q.cov[2][1:-1,1:-1]).min(),0)
    def test_matched_force_one_scale_not_covariance(self):
        def d(s,h=8):
            x=segment_statistics(s,h);i=np.flatnonzero(x['center']==36)[0]
            return x['mean_distance'][i]
        amp=brentq(lambda f:d(force_control(self.base,f))-d(self.release),0,1,xtol=1e-12)
        f=force_control(self.base,amp)
        self.assertAlmostEqual(d(f),d(self.release),places=10)
        self.assertGreater(abs(d(f,12)-d(self.release,12)),.01)
        self.assertGreater(np.max(abs(f.cov-self.release.cov)),.1)
    def test_independent_brownian_bridge_formula(self):
        for L in [0.,10.,20.,40.]:
            for h in [4,8,12,16]:
                b=segment_statistics(equilibrium(separation=L),h);a=segment_statistics(equilibrium(separation=L,strength=0),h)
                exact=analytic_unconfined(separation=L,halfwidth=h)
                np.testing.assert_allclose(b['mean_distance'],exact['before'],rtol=2e-10)
                np.testing.assert_allclose(a['mean_distance'],exact['after'],rtol=2e-10)
    def test_compensation_transition(self):
        def e(L):
            a=analytic_unconfined(separation=L);return float(a['relative_extension'][a['center']==56][0])
        threshold=brentq(e,0,20)
        self.assertTrue(6.<threshold<6.4)
        self.assertGreater(e(threshold-.1),0);self.assertLess(e(threshold+.1),0)
    def test_bad_inputs(self):
        with self.assertRaises(ValueError):equilibrium(strength=-1)
        with self.assertRaises(ValueError):equilibrium(bridge=(1,80))
        with self.assertRaises(ValueError):segment_statistics(self.base,0)
        with self.assertRaises(ValueError):quench(self.base,self.release,-1)

if __name__=='__main__':unittest.main(verbosity=2)
