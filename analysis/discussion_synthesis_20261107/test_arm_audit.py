import unittest
import numpy as np
from scipy.optimize import minimize
from arm_audit import decompose, run

class ArmAudit(unittest.TestCase):
    def test_identity_random(self):
        rng=np.random.default_rng(61)
        for n in (1,4,13,100):
            r,l,m=rng.normal(size=(3,n));a=decompose(r,l,m)
            self.assertLess(a['identity_error'],2e-14)
    def test_weighted_identity(self):
        a=decompose([1,3,6],[4,2,-1],[0,2,1],[1,2,0])
        self.assertLess(a['identity_error'],1e-14)
    def test_oracle_attains_bound(self):
        r=np.array([-2.,-7.,3.]);l=np.array([1.,-3.,2.])
        a=decompose(r,l,(r+l)/2)
        self.assertEqual(a['shared_mismatch_mse'],0)
        self.assertAlmostEqual(a['total_mse'],a['asymmetry_mse'])
    def test_independent_minimization(self):
        r=np.array([-5.,-6.,-2.]);l=np.array([-3.,-2.,-1.])
        f=lambda m:np.mean(((m-r)**2+(m-l)**2)/2)
        res=minimize(f,np.zeros(3),method='BFGS',tol=1e-8)
        np.testing.assert_allclose(res.x,(r+l)/2,atol=1e-5)
        self.assertAlmostEqual(res.fun,decompose(r,l)['asymmetry_mse'],places=10)
    def test_identical_arms(self):
        self.assertEqual(decompose([1,2],[1,2])['asymmetry_mse'],0)
    def test_arm_exchange(self):
        self.assertEqual(decompose([1,3],[4,7],[2,2]),decompose([4,7],[1,3],[2,2]))
    def test_common_shift(self):
        a=decompose([1,3],[4,7],[2,2]);b=decompose([11,13],[14,17],[12,12])
        self.assertEqual(a,b)
    def test_unit_scaling(self):
        a=decompose([1,3],[4,7],[2,2]);b=decompose([10,30],[40,70],[20,20])
        self.assertAlmostEqual(b['total_mse'],100*a['total_mse'])
        self.assertAlmostEqual(b['model_rmse'],10*a['model_rmse'])
    def test_zero_error(self):
        a=decompose([0,0],[0,0]);self.assertEqual(a['model_rmse'],0)
        self.assertEqual(a['asymmetry_fraction_of_error'],0)
    def test_shapes(self):
        for r,l in [([],[]),([1],[1,2]),([[1]],[[1]])]:
            with self.assertRaises(ValueError):decompose(r,l)
    def test_nonfinite(self):
        with self.assertRaises(ValueError):decompose([np.nan],[0])
        with self.assertRaises(ValueError):decompose([0],[0],[np.inf])
    def test_weights(self):
        for w in ([0,0],[-1,1],[1],[np.nan,2]):
            with self.assertRaises(ValueError):decompose([1,2],[3,4],weights=w)
    def test_regression_source_result(self):
        records=run()['records']
        a=next(r for r in records if r['time_min']==60 and r['predictor']=='flat')
        self.assertAlmostEqual(a['symmetric_oracle_rmse'],1.7466712433289724,places=11)
        self.assertAlmostEqual(a['asymmetry_fraction_of_error'],.1390723207092548,places=12)
        self.assertTrue(all(r['identity_error']<1e-12 for r in records))

if __name__=='__main__':unittest.main()
