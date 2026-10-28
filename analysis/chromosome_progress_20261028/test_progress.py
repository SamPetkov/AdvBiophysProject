import unittest
from dataclasses import replace
import numpy as np
from scipy.integrate import solve_ivp
from kinetics import Parameters,binding_step,load_step,initial,cycle,periodic,band_average
from profile_robustness import load,measure,D

class TestDataMasks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.rows=load()
    def test_input_rows(self):self.assertEqual(len(self.rows),10)
    def test_nominal_target(self):
        self.assertTrue(all(measure(r)['contrast_pp']<0 for r in self.rows if r['time_min'] in (30,45,60)))
    def test_early_contrast(self):
        self.assertTrue(all(measure(r)['contrast_pp']>0 for r in self.rows if r['time_min']==10))
    def test_termination_excluded(self):
        self.assertTrue(all(measure(r)['contrast_pp'] is None for r in self.rows if r['time_min']==75))
    def test_negative_shift_source_boundary(self):
        self.assertEqual(measure(self.rows[2],shift=-20)['status'],'excluded_segment_touches_nominal_or_shifted_fork')
    def test_safe_negative_shift(self):self.assertEqual(measure(self.rows[2],near=(50,100),shift=-20)['status'],'included')
    def test_constant_cancels(self):
        r=self.rows[2].copy();r.update({f'd{d:03d}':.2 for d in D})
        self.assertAlmostEqual(measure(r)['contrast_pp'],0.)
    def test_invalid_band(self):
        with self.assertRaises(ValueError):measure(self.rows[2],near=(30,201))

class TestBinding(unittest.TestCase):
    def setUp(self):self.B=np.array([.1,.2]);self.C=np.array([.4,.6])
    def test_mass_and_bounds(self):
        b,f=binding_step(self.B,self.C,.03,10,3,.02,[2,5],supply=.04)
        self.assertAlmostEqual(b.sum()+f,.37,12);self.assertTrue(np.all((b>=0)&(b<=self.C)));self.assertGreaterEqual(f,0)
    def test_empty(self):
        b,f=binding_step(np.zeros(2),self.C,0,1,3,.02,[1,1]);np.testing.assert_array_equal(b,[0,0]);self.assertEqual(f,0)
    def test_no_free_no_off_no_recruitment(self):
        b,f=binding_step(self.B,self.C,0,10,30,0,[1,100]);np.testing.assert_allclose(b,self.B);self.assertEqual(f,0)
    def test_off_only_exact_implicit(self):
        b,f=binding_step(self.B,self.C,0,2,0,.1,[1,1]);np.testing.assert_allclose(b,self.B/1.2);self.assertAlmostEqual(f,.05)
    def test_fixed_point(self):
        p=Parameters();b,f=initial(p);bn,fn=binding_step(b,np.full(p.cells,1/p.cells),f,3,p.kon,p.koff,1)
        np.testing.assert_allclose(b,bn,atol=1e-12);self.assertAlmostEqual(f,fn,12)
    def test_permutation(self):
        b,f=binding_step(self.B,self.C,.03,.2,3,.02,[2,5]);c,g=binding_step(self.B[::-1],self.C[::-1],.03,.2,3,.02,[5,2])
        np.testing.assert_allclose(b,c[::-1]);self.assertAlmostEqual(f,g)
    def test_independent_ode_small_step(self):
        N=.33;dt=1e-4;a=np.array([2,5]);F=.03
        def rhs(t,b):return 3*a*(N-b.sum())*(self.C-b)-.02*b
        exact=solve_ivp(rhs,[0,dt],self.B,rtol=1e-11,atol=1e-13).y[:,-1]
        b,f=binding_step(self.B,self.C,F,dt,3,.02,a)
        self.assertLess(np.max(abs(exact-b)),1e-8)
    def test_overcapacity_rejected(self):
        with self.assertRaises(ValueError):binding_step([2],[1],0,1,1,1,1)

class TestLoad(unittest.TestCase):
    def test_dense_independent_solve(self):
        p=Parameters(diffusivity=4,basal_removal=.1,feedback=.5);s=np.array([1.,2.,.5]);th=np.array([.1,.3,.8]);dt=.2;dx=2.
        A=np.eye(3)+dt*np.diag(.1+.5*th)+dt*4/dx**2*np.array([[1,-1,0],[-1,2,-1],[0,-1,1]])
        new,inj,removed=load_step(s,th,dt,dx,p,False)
        np.testing.assert_allclose(new,np.linalg.solve(A,s),rtol=1e-12);self.assertAlmostEqual(dx*new.sum()+removed,dx*s.sum(),12)
    def test_constant_diffusion(self):
        p=Parameters(basal_removal=0,feedback=0);new,_,_=load_step(np.ones(4),np.zeros(4),1,2,p,False);np.testing.assert_allclose(new,1)
    def test_nonlocal_conservation(self):
        p=Parameters(diffusivity=0,basal_removal=0,feedback=0,hopping=2)
        s=np.array([2.,0.,0.]);new,_,_=load_step(s,np.zeros(3),.1,1,p,False)
        self.assertAlmostEqual(new.sum(),2);self.assertGreater(new[1],0)
    def test_zero_source_zero_load(self):
        p=Parameters(source_per_kb=0);new,_,_=load_step(np.zeros(4),np.zeros(4),1,2,p);np.testing.assert_array_equal(new,0)
    def test_single_remaining_cell(self):
        p=Parameters(diffusivity=100,basal_removal=.1,feedback=0)
        s,inj,rem=load_step(np.array([1.]),np.array([.2]),.5,2,p,False);self.assertAlmostEqual(s[0],1/1.05)

class TestCycle(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=Parameters(cells=16,length_kb=200,speed_kb_min=20,dt_min=.05)
        cls.r=periodic(cls.p)
    def test_periodic_convergence(self):self.assertTrue(self.r['periodic_converged'])
    def test_protein_balance(self):self.assertLess(self.r['mass_error'],1e-10)
    def test_load_ledger(self):
        r=self.r;self.assertLess(r['load_budget_error'],1e-10)
        self.assertAlmostEqual(r['injected_load'],r['removed_load']+r['transferred_load'],9)
    def test_capacity_and_positivity(self):
        for s in self.r['snapshots']:
            self.assertTrue(np.all((s['occupancy']>=0)&(s['occupancy']<=1)));self.assertGreaterEqual(s['free'],0)
    def test_synthesis_doubling(self):self.assertAlmostEqual(self.r['B'].sum()+self.r['F'],2*self.p.initial_total,9)
    def test_no_synthesis_conservation(self):
        p=replace(self.p,synthesis=False);r=cycle(p);self.assertAlmostEqual(r['B'].sum()+r['F'],p.initial_total,9)
    def test_no_affinity_no_protein_effect(self):
        p=replace(self.p,affinity_gain=0);a=cycle(p);b=cycle(replace(p,source_per_kb=0));np.testing.assert_array_equal(a['B'],b['B'])
    def test_partial_cell_average(self):self.assertAlmostEqual(band_average([.5,1.5],[1,3],.75,1.75),2.5)
    def test_incomplete_band_not_truncated(self):self.assertIsNone(band_average([.5,1.5],[1,3],1,3))
    def test_invalid_parameter(self):
        with self.assertRaises(ValueError):replace(self.p,dt_min=0).validate()

if __name__=='__main__':unittest.main()
