import unittest
import numpy as np
from model import relax, cycle, series, long_chain_ratio

class SourceGroundedChecks(unittest.TestCase):
    def test_exact_supply_ledger(self):
        b=np.array([1.,4.,2.]);m=np.array([1.,2.,1.])
        new=relax(b,m,.37,2.,1.7)
        self.assertAlmostEqual(float(new@m),float(b@m)+.74)
    def test_inherited_difference_decay(self):
        b=np.array([1.,4.,2.]);m=np.array([1.,2.,1.])
        new=relax(b,m,.37,2.,1.7)
        self.assertAlmostEqual(new[0]-new[1],(b[0]-b[1])*np.exp(-1.7*.37))
    def test_uniform_stays_uniform(self):
        self.assertLess(np.ptp(relax(np.ones(8),np.arange(1,9),.4,10.,3.)),1e-14)
    def test_cycle_conservation(self):
        r=cycle(np.linspace(.1,3.,200))
        self.assertLess(r.max_ledger_error,1e-9)
    def test_division_inherits_density(self):
        b=np.ones(200);r=cycle(b)
        self.assertAlmostEqual(r.daughter.sum(),b.sum(),places=9)
    def test_flat_first_round_ahead(self):
        r=series(200,2)
        self.assertLess(abs(r[0]['contrast']),1e-12)
    def test_history_contrast(self):
        r=series(200,3)
        self.assertGreater(r[1]['contrast'],.1)
    def test_erasure_control(self):
        self.assertLess(max(abs(r['contrast']) for r in series(200,4,erase_history=True)),1e-12)
    def test_exchange_reduces_history(self):
        self.assertLess(series(200,5,exchange=10)[-1]['contrast'],series(200,5)[-1]['contrast'])
    def test_refinement(self):
        a=series(200,5)[-1]['contrast'];b=series(400,5)[-1]['contrast']
        self.assertLess(abs(a-b),.01)
    def test_nonnegative(self):
        self.assertTrue(np.all(cycle(np.linspace(0,2,120),5).daughter>=0))
    def test_bad_rate(self):
        with self.assertRaises(ValueError):relax([1],[1],1.,1.,-1.)
    def test_mechanical_sign(self):
        ratio=long_chain_ratio(39.4409602354,3.29094274714,65.5752820996,3.13795609571)
        self.assertGreater(ratio,1.25);self.assertLess(ratio,1.27)
    def test_mechanical_identity(self):
        self.assertEqual(long_chain_ratio(40,3,40,3),1)

if __name__=='__main__':unittest.main()
