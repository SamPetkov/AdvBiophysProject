import unittest
from decimal import Decimal, localcontext
import numpy as np
from model import Parameters,analytic_no_sink_sigma
class StableLimit(unittest.TestCase):
 def test_near_complete_export(self):
  for q in [1e-4,1e-8,1e-12,1e-14,0.]:
   p=Parameters(k_topo_min=0,sweep_export_fraction=1-q,initial_excess_sigma=.02,retained_fraction=.03)
   L=[4050.,4049.999999,3000.,1050.];expected=[]
   with localcontext() as ctx:
    ctx.prec=65;Q=Decimal.from_float(1-p.sweep_export_fraction);S=Decimal.from_float(.02);A=Decimal.from_float(.03)
    for x in L:
     z=(Decimal(4050)/Decimal.from_float(x)).ln()
     val=S+A*z if Q==0 else S*(Q*z).exp()+A*((Q*z).exp()-1)/Q
     expected.append(float(val))
   np.testing.assert_allclose(analytic_no_sink_sigma(L,p),expected,rtol=2e-14,atol=1e-16)
 def test_initial_length(self):
  p=Parameters(k_topo_min=0,sweep_export_fraction=1-1e-12,initial_excess_sigma=.02)
  self.assertEqual(analytic_no_sink_sigma(4050.,p),.02)
 def test_nan(self):
  with self.assertRaises(ValueError):analytic_no_sink_sigma(float('nan'),Parameters(k_topo_min=0))
if __name__=='__main__':unittest.main()
