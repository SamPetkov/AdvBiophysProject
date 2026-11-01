"""Algebra, conservation and numerical checks with declared coverage."""
import sys, unittest
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0,str(Path(__file__).parent))
from model import (Parameters,parent_length,termination_time,source_turns_per_min,
    initial_turns,density_from_turns,rhs,solve,analytic_no_sink_sigma,
    instantaneous_required_clearance,local_fixed_domain_sigma,sigma_rhs)

class ShrinkingParent(unittest.TestCase):
    def setUp(self):self.t=np.linspace(0,60,121)
    def test_length(self):
        p=Parameters();self.assertEqual(parent_length(60,p),1050.)
        self.assertAlmostEqual(termination_time(p),81.)
    def test_explicit_source(self):
        p=Parameters(retained_fraction=.1)
        self.assertAlmostEqual(source_turns_per_min(p),2*.1*25*1000/10.5)
    def test_invalid(self):
        for p in [Parameters(retained_fraction=-.01),Parameters(sweep_export_fraction=1.01),Parameters(length0_kb=0),Parameters(k_topo_min=-1)]:
            with self.assertRaises(ValueError):p.check()
        with self.assertRaises(ValueError):parent_length(81,Parameters())
    def test_initial_sigma(self):
        p=Parameters(initial_excess_sigma=.03)
        q=solve(p,self.t)
        self.assertAlmostEqual(q['sigma'][0],.03)
    def test_budget(self):
        for eta in (0,.35,1):
            for r in (0,.02,.5):
                p=Parameters(sweep_export_fraction=eta,k_topo_min=r,retained_fraction=.1)
                y=solve(p,self.t)
                self.assertLess(y['highest_budget_error_turns'],1e-7)
                self.assertGreaterEqual(min(y['T']),-1e-12)
                self.assertGreaterEqual(min(y['swept']),-1e-12)
    def test_analytic_nosink(self):
        for eta in (0,.25,.75,1):
            p=Parameters(k_topo_min=0,k_other_export_min=0,sweep_export_fraction=eta,
                         initial_excess_sigma=.02,retained_fraction=.03)
            got=solve(p,self.t)['sigma']
            expected=analytic_no_sink_sigma(parent_length(self.t,p),p)
            np.testing.assert_allclose(got,expected,rtol=3e-10,atol=1e-11)
    def test_sweep_no_source(self):
        for eta in (0,1):
            p=Parameters(retained_fraction=0,k_topo_min=0,sweep_export_fraction=eta,
                         initial_excess_sigma=.01)
            q=solve(p,self.t)['sigma']
            expect=.01*(p.length0_kb/parent_length(self.t,p))**(1-eta)
            np.testing.assert_allclose(q,expect,rtol=1e-10,atol=1e-12)
    def test_total_density_independent_ode(self):
        for eta in (0,.5,1):
            p=Parameters(retained_fraction=.1,sweep_export_fraction=eta,k_topo_min=.12,
                         k_other_export_min=.025,initial_excess_sigma=.025)
            q=solve(p,self.t)
            z=solve_ivp(lambda t,y:[sigma_rhs(t,y[0],p)],(0,60),[.025],
                        method='Radau',t_eval=self.t,rtol=1e-11,atol=1e-13)
            self.assertTrue(z.success)
            np.testing.assert_allclose(q['sigma'],z.y[0],rtol=2e-9,atol=2e-11)
    def test_zero_speed(self):
        p=Parameters(speed_per_fork_kb_min=0,k_topo_min=.1,initial_excess_sigma=.04)
        q=solve(p,self.t)
        np.testing.assert_allclose(q['sigma'],.04*np.exp(-.1*self.t),rtol=1e-10,atol=1e-12)
    def test_plateau_balance(self):
        p=Parameters(retained_fraction=.05,sweep_export_fraction=.7)
        for t in [0,10,30,45,60]:
            k=instantaneous_required_clearance(p,t,.02)
            tmp=Parameters(length0_kb=p.length0_kb,speed_per_fork_kb_min=p.speed_per_fork_kb_min,
                 retained_fraction=p.retained_fraction,sweep_export_fraction=p.sweep_export_fraction,
                 k_topo_min=float(k))
            self.assertAlmostEqual(sigma_rhs(t,.02,tmp),0,places=12)
    def test_plateau_ratio(self):
        p=Parameters()
        self.assertAlmostEqual(instantaneous_required_clearance(p,60,.02)/instantaneous_required_clearance(p,30,.02),2550/1050)
    def test_constant_domain(self):
        p=Parameters(retained_fraction=.001,k_topo_min=.1)
        t=self.t
        expect=(.001*25/(.1*10))*(1-np.exp(-.1*t))
        np.testing.assert_allclose(local_fixed_domain_sigma(t,p),expect,rtol=1e-12)
    def test_different_rate_decomposition_same_sigma(self):
        a=Parameters(k_topo_min=.04,k_other_export_min=.06)
        b=Parameters(k_topo_min=.09,k_other_export_min=.01)
        A=solve(a,self.t);B=solve(b,self.t)
        np.testing.assert_allclose(A['sigma'],B['sigma'],rtol=2e-9,atol=1e-12)
        self.assertNotAlmostEqual(A['removed'][-1],B['removed'][-1])
    def test_numerical_refinement(self):
        p=Parameters(initial_excess_sigma=.025,retained_fraction=.03,k_topo_min=.1)
        a=solve(p,self.t,rtol=1e-8,atol=1e-9)['sigma']
        b=solve(p,self.t,rtol=1e-11,atol=1e-12)['sigma']
        c=solve(p,self.t,rtol=1e-13,atol=1e-14)['sigma']
        self.assertLess(np.max(abs(b-c)),np.max(abs(a-b))+1e-13)
        self.assertLess(np.max(abs(b-c)),1e-9)
    def test_start_at_initial_quasi_steady_monotone(self):
        p0=Parameters(k_topo_min=.1,retained_fraction=.01,sweep_export_fraction=1.)
        starting=2*p0.speed_per_fork_kb_min*p0.retained_fraction/(p0.k_topo_min*p0.length0_kb)
        p=Parameters(k_topo_min=p0.k_topo_min,retained_fraction=p0.retained_fraction,
                     sweep_export_fraction=1.,initial_excess_sigma=starting)
        density=solve(p,self.t)['sigma']
        self.assertTrue(np.all(np.diff(density)>-1e-12))
        self.assertGreater(density[-1],starting)

    def test_invalid_time_vector(self):
        p=Parameters()
        for t in ([0,0,2],[1,2,3],[0,81],[0,float('nan')]):
            with self.assertRaises(ValueError):solve(p,t)

    def test_ratio_normalization(self):
        p=Parameters(retained_fraction=.01,k_topo_min=.1,initial_excess_sigma=0)
        q=solve(p,self.t)['sigma'];p2=Parameters(retained_fraction=.02,k_topo_min=.1,initial_excess_sigma=0)
        q2=solve(p2,self.t)['sigma']
        np.testing.assert_allclose(q2,2*q,rtol=1e-10,atol=1e-12)

if __name__=='__main__': unittest.main()
