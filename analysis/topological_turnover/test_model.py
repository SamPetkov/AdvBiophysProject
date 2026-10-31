import unittest
import numpy as np
from scipy.integrate import solve_ivp
from model import (Interval, BP_PER_TURN, turns_per_second, stress_inventory,
                   no_sink_build_seconds, depletion_ratio, steady_sigma,
                   propagate, trajectory, normalized_structural_release,
                   source_turns_per_min)

class ExactChecks(unittest.TestCase):
    def test_turns_rate_wt(self):
        self.assertAlmostEqual(turns_per_second(33), 52.38095238095238)
        self.assertAlmostEqual(turns_per_second(12), 19.047619047619047)
    def test_domain_turns(self):
        self.assertAlmostEqual(stress_inventory(.05,10),47.61904761904762)
    def test_build_time(self):
        self.assertAlmostEqual(no_sink_build_seconds(.05,10,33,1),.909090909090909)
        self.assertAlmostEqual(no_sink_build_seconds(.05,100,33,.1),90.9090909090909)
    def test_no_flux_infinite(self):
        self.assertEqual(no_sink_build_seconds(.05,10,0,1),float('inf'))
    def test_steady_identity(self):
        for fraction in [.001,.01,.1,1]:
            self.assertAlmostEqual(steady_sigma(33,10,fraction,6),fraction*33/(10*6))
    def test_steady_divergence(self):
        self.assertEqual(steady_sigma(33,10,1,0),float('inf'))
    def test_stress_ratio_two_routes(self):
        self.assertAlmostEqual(depletion_ratio(33,12,1,.25),48/33)
        self.assertAlmostEqual(depletion_ratio(33,12,1,.5),24/33)
    def test_threshold_criterion(self):
        r=12/33
        self.assertAlmostEqual(depletion_ratio(33,12,1,r),1)
        self.assertGreater(depletion_ratio(33,12,1,r/2),1)
        self.assertLess(depletion_ratio(33,12,1,2*r),1)
    def test_zero_time(self):
        s=(2.,3.,4.,9.)
        self.assertEqual(propagate(s,Interval(0,33,.2,1,2)),s)
    def test_pure_generation(self):
        j=source_turns_per_min(32,.01)
        s=propagate((1.,0.,0.,1.),Interval(2,32,.01,0,0))
        self.assertAlmostEqual(s[0],1+2*j)
        self.assertAlmostEqual(s[3],1+2*j)
    def test_pure_decay_routing(self):
        s=propagate((10.,0.,0.,10.),Interval(1,0,0,2,3))
        self.assertAlmostEqual(s[0],10*np.exp(-5))
        self.assertAlmostEqual(s[1],4*(1-np.exp(-5)))
        self.assertAlmostEqual(s[2],6*(1-np.exp(-5)))
    def test_ledger(self):
        blocks=[Interval(.1,33,.15,6,2),Interval(.12,12,.1,1.5,3),Interval(.1,30,.05,12,0)]
        for s in trajectory(blocks):
            self.assertAlmostEqual(s[0]+s[1]+s[2],s[3],places=10)
    def test_ledger_with_preloaded(self):
        s=propagate((12.,0.,0.,12.),Interval(.5,33,.2,3,2))
        self.assertAlmostEqual(s[0]+s[1]+s[2],s[3],places=11)
    def test_independent_ivp(self):
        x=Interval(.6,33,.15,3,1)
        J=source_turns_per_min(x.speed_kb_min,x.retention)
        def f(t,y):
            return [J-(x.k_topo_min+x.k_export_min)*y[0],x.k_topo_min*y[0],x.k_export_min*y[0],J]
        out=solve_ivp(f,(0,x.duration_min),[7,0,0,7],rtol=1e-11,atol=1e-12)
        self.assertTrue(out.success)
        self.assertTrue(np.allclose(propagate((7,0,0,7),x),out.y[:,-1],rtol=3e-10,atol=2e-9))
    def test_positivity_many(self):
        rng=np.random.default_rng(123)
        state=(0.,0.,0.,0.)
        for _ in range(300):
            x=Interval(float(rng.uniform(0,.1)),float(rng.uniform(0,35)),float(rng.uniform(0,1)),float(rng.uniform(0,60)),float(rng.uniform(0,60)))
            state=propagate(state,x)
            self.assertGreaterEqual(min(state),0)
            self.assertAlmostEqual(state[0]+state[1]+state[2],state[3],delta=1e-8)
    def test_chemical_removal_export_ambiguity(self):
        a=Interval(1.,33.,.1,5.,1.)
        b=Interval(1.,33.,.1,1.,5.)
        x=propagate((0.,0.,0.,0.),a)
        y=propagate((0.,0.,0.,0.),b)
        self.assertAlmostEqual(x[0],y[0])
        self.assertAlmostEqual(x[3],y[3])
        self.assertNotAlmostEqual(x[1],y[1])
        self.assertNotAlmostEqual(x[2],y[2])

    def test_retained_input_fraction_changes_threshold(self):
        # General ratio has an additional retention factor. A 3x
        # change in retention reverses a speed/clearance inference.
        ratio=(.1/.3)*(12/33)/(.25)
        self.assertLess(ratio,1.)
        self.assertGreater(depletion_ratio(33,12,1,.25),1.)

    def test_piecewise_vs_partitioning(self):
        block=Interval(1.,33.,.3,2.,4.)
        x=propagate((0.,0.,0.,0.),block)
        y=trajectory([Interval(.4,33.,.3,2.,4.),Interval(.6,33.,.3,2.,4.)])[-1]
        self.assertTrue(np.allclose(x,y,rtol=2e-14,atol=1e-12))

    def test_two_stage_symmetry(self):
        t=np.linspace(0,3600,90)
        self.assertTrue(np.allclose(normalized_structural_release(t,2,900),normalized_structural_release(t,900,2)))
    def test_two_stage_zero_and_limit(self):
        t=np.array([0.,900.,3000.]); y=normalized_structural_release(t,2,900)
        self.assertAlmostEqual(y[0],1)
        self.assertLess(y[-1],y[1])
    def test_two_stage_equal_rate_limit(self):
        t=np.linspace(0,200,40)
        y=normalized_structural_release(t,10,10)
        self.assertTrue(np.allclose(y,(1+t/10)*np.exp(-t/10)))
    def test_initially_balanced_steady(self):
        J=source_turns_per_min(33,.1);k=6.
        T=J/k
        state=(T,0,0,T)
        s=propagate(state,Interval(1,33,.1,6,0))
        self.assertAlmostEqual(s[0],T)
        self.assertAlmostEqual(s[3]-state[3],s[1])

if __name__=='__main__':unittest.main()
