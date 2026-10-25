import unittest
import numpy as np
from localisation import redistribute,drive,mechanical_profile,band_statistics,Network

class PoolChecks(unittest.TestCase):
    def setUp(self):
        self.b=np.array([.2,1.,3.,2.]);self.m=np.array([2.,2.,1.,1.]);self.a=np.array([1.,1.,3.,2.])
    def test_weighted_accounting(self):
        w=np.array([.1,.2,.3,.4])
        out=redistribute(self.b,self.m,self.a,.7,w)
        self.assertAlmostEqual(np.dot(w*self.m,out),np.dot(w*self.m,self.b),14)
    def test_independent_allocation_formula(self):
        out=redistribute(self.b,self.m,self.a,1.)
        expected=self.b*self.a*np.sum(self.b*self.m)/np.sum(self.b*self.m*self.a)
        np.testing.assert_allclose(out,expected,rtol=1e-14)
    def test_uniform_preference(self):
        np.testing.assert_allclose(redistribute(self.b,self.m,np.full(4,7.)),self.b,rtol=1e-14)
    def test_immobile_pool(self):
        np.testing.assert_array_equal(redistribute(self.b,self.m,self.a,0.),self.b)
    def test_scale_invariance(self):
        np.testing.assert_allclose(redistribute(self.b,self.m,self.a,.4),redistribute(self.b,self.m,13*self.a,.4),rtol=1e-14)
    def test_random_positivity_and_accounting(self):
        rng=np.random.default_rng(1742)
        for _ in range(30):
            b=rng.random(17);m=rng.integers(1,3,17);a=np.exp(rng.normal(size=17));f=rng.random()
            out=redistribute(b,m,a,f)
            self.assertGreaterEqual(out.min(),0.)
            self.assertAlmostEqual(float(m@out),float(m@b),12)
    def test_zero_population(self):
        np.testing.assert_array_equal(redistribute(np.zeros(4),self.m,self.a),np.zeros(4))
    def test_invalid_input(self):
        for f in [-.1,1.1,np.nan]:
            with self.assertRaises(ValueError):redistribute(self.b,self.m,self.a,f)
        with self.assertRaises(ValueError):redistribute(self.b,self.m,np.array([0.,1.,2.,3.]))
        with self.assertRaises(ValueError):redistribute(self.b,self.m,self.a,weights=np.ones(3))

class GeometryChecks(unittest.TestCase):
    def test_snapshot_conservation(self):
        for r in [.25,.5,.75]:
            d=drive(r=r,bias=4.,mobile=.5)
            self.assertAlmostEqual(float(d['multiplicity']@d['baseline']),float(d['multiplicity']@d['recruited']),10)
    def test_no_bias(self):
        d=drive(bias=0.);np.testing.assert_array_equal(d['baseline'],d['recruited'])
    def test_uniform_affinity_no_geometric_change(self):
        _,p=mechanical_profile(capture='uniform',bias=4.)
        np.testing.assert_allclose(p['before'],p['after'],atol=3e-14)
    def test_no_mobile_fraction_no_geometric_change(self):
        _,p=mechanical_profile(mobile=0.,bias=4.)
        np.testing.assert_allclose(p['before'],p['after'],atol=3e-14)
    def test_no_bridges_no_effect(self):
        _,p=mechanical_profile(Network(bridge_strength=0.),bias=4.)
        np.testing.assert_allclose(p['after'],0.,atol=3e-14)
    def test_declared_example_improves_localisation(self):
        _,base=mechanical_profile(bias=0.)
        _,new=mechanical_profile(width=.05,bias=2.,mobile=.5)
        a=band_statistics(base);b=band_statistics(new)
        self.assertGreater(a['localisation_contrast'],0.)
        self.assertLess(b['localisation_contrast'],0.)
        self.assertGreater(b['behind'],0.);self.assertLess(b['ahead'],0.)
    def test_recruitment_is_spatial_not_extra_protein(self):
        d=drive(width=.05,bias=2.,mobile=.5)
        close=(d['x']>.5)&(d['x']<.53);far=d['x']>.9
        self.assertGreater(np.mean(d['recruited'][close]-d['baseline'][close]),0.)
        self.assertLess(np.mean(d['recruited'][far]-d['baseline'][far]),0.)
    def test_allocation_grid_refinement(self):
        _,a=mechanical_profile(width=.05,bias=2.,mobile=.5,cells=1600)
        _,b=mechanical_profile(width=.05,bias=2.,mobile=.5,cells=3200)
        self.assertLess(np.max(np.abs(a['after']-b['after'])),5e-6)

if __name__=='__main__':unittest.main()
