"""Small deterministic checks of retained results and analytical identities."""
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
D=Path(__file__).resolve().parent/'results'

class ReleaseChecks(unittest.TestCase):
    def test_fork_characteristic_equation(self):
        v=np.linspace(1,100,100);a=2000.;k=.3
        ell=2*a/(v+np.sqrt(v*v+4*a*k))
        self.assertTrue(np.allclose(a/ell**2-v/ell-k,0,atol=1e-12))
        self.assertTrue(np.all(np.diff(ell)<0))
    def test_coupled_speed_and_refinement(self):
        base=pd.read_csv(D/'coupled_speed_sweep.csv').query("variant=='full'").sort_values('speed_kb_min')
        fine=pd.read_csv(D/'speed_refinement.csv').sort_values('speed_kb_min')
        self.assertTrue(np.all(np.diff(base.estimated_ahead_decay_kb)<0))
        self.assertLess(np.max(np.abs(fine.estimated_ahead_decay_kb.to_numpy()/base.estimated_ahead_decay_kb.to_numpy()-1)),.01)
        self.assertLess(base.max_protein_error.max(),1e-12)
    def test_chain_actual_mean_and_sampling(self):
        d=pd.read_csv(D/'free_chain_mechanics.csv')
        self.assertTrue(np.allclose(d.mean_distance_ratio,d.bound_mean_distance_nm/d.bare_mean_distance_nm))
        self.assertLess(d.iloc[0].mean_distance_ratio,1)
        self.assertGreater(d.iloc[-1].mean_distance_ratio,1)
        self.assertLess(abs(d[['bare_r2_zscore','bound_r2_zscore']].to_numpy()).max(),5)
    def test_feedback_unique_root_and_stability(self):
        d=pd.read_csv(D/'feedback_titration.csv')
        self.assertTrue((d.maximum_eigenvalue_real<0).all())
        for n in (.02,.2,1,10):
            q=np.linspace(0,min(n,1),101)
            f=(n-q)*(1-q)*np.exp(2*.3/(.1+.8*q))-q
            self.assertTrue((np.diff(f)<0).all())
            self.assertGreater(f[0],0);self.assertLess(f[-1],0)
    def test_two_clock_symmetry(self):
        t=np.linspace(0,70,400)
        f=lambda b,m,A:A*b/(b-m)*(np.exp(-t/b)-np.exp(-t/m))
        self.assertTrue(np.allclose(f(2,12,1),f(12,2,1/6),atol=1e-14))
    def test_contact_geometry_example(self):
        r=np.array([1.,2.,10.]);f=np.array([1.,0.,0.]);p=np.array([.2,.4,.4])
        mr=p@r;mf=p@f
        susceptibility=p@(r-mr)**2-(p@((r-mr)*(f-mf)))**2/(p@(f-mf)**2)
        self.assertAlmostEqual(mr,5);self.assertAlmostEqual(susceptibility,12.8)
    def test_signed_baseline(self):
        d=pd.read_csv(D/'signed_load_toy.csv');x=d.iloc[:,0].to_numpy();y=d.iloc[:,1].to_numpy()
        self.assertTrue(np.allclose(y,x*(x-2)))
        self.assertTrue(np.all(y[(x>0)&(x<2)]<0))
    def test_sister_separation(self):
        d=pd.read_csv(D/'harmonic_separation_counterexample.csv')
        self.assertTrue((np.diff(d.mean_sister_separation)>0).all())

if __name__=='__main__':unittest.main(verbosity=2)
