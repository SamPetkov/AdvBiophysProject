import unittest,csv
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose
from reproduce import integral_exponential,nonlinear_exponential

class ReproductionTests(unittest.TestCase):
    def setUp(self):
        a=np.genfromtxt(Path(__file__).parent/'figure4c_digitised.csv',delimiter=',',names=True)
        self.t=a['time_min'][2:];self.y=a['relative_extension'][2:]
    def test_published_rounded_timescale(self):
        f=integral_exponential(self.t,self.y);self.assertEqual(round(f['tau_min']),16)
    def test_versioned_result(self):
        self.assertAlmostEqual(integral_exponential(self.t,self.y)['tau_min'],15.9631910425,places=8)
    def test_exact_uniform_grid_trapezoidal_identity(self):
        tau=13.;h=15.;x=30+np.arange(4)*h;y=.01+.1*np.exp(-(x-30)/tau)
        f=integral_exponential(x,y);expected=h/(2*np.tanh(h/(2*tau)))
        self.assertAlmostEqual(f['tau_min'],expected,places=10)
    def test_amplitude_and_offset_invariance_of_rate(self):
        a=integral_exponential(self.t,self.y);b=integral_exponential(self.t,2*self.y+.2)
        self.assertAlmostEqual(a['tau_min'],b['tau_min'],places=9)
    def test_nonlinear_method_distinct_objective(self):
        f=nonlinear_exponential(self.t,self.y);i=integral_exponential(self.t,self.y)
        self.assertLess(f['tau_min'],i['tau_min'])
        sse=sum((i['offset']+i['amplitude']*np.exp(i['rate_per_min']*self.t)-self.y)**2)
        self.assertLessEqual(f['SSE'],sse)
    def test_offset_changes_estimate(self):
        a=nonlinear_exponential(self.t,self.y);b=nonlinear_exponential(self.t,self.y,False)
        self.assertGreater(b['tau_min'],a['tau_min'])
    def test_four_values_only(self):
        self.assertEqual(len(self.t),4);assert_allclose(self.t,[30,45,60,75])
    def test_input_validation(self):
        with self.assertRaises(ValueError):integral_exponential([1,2,3],[1,2,3])

if __name__=='__main__':unittest.main()
