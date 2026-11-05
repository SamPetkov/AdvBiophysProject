import unittest
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from audit import response,contrast,fit,load_input

class CaptureAudit(unittest.TestCase):
    def test_zero_action(self):np.testing.assert_array_equal(response([0,1],[3,4],0),[0,0])
    def test_same_counts(self):np.testing.assert_array_equal(response([1,2],[1,2],3),[0,0])
    def test_sign(self):
        self.assertLess(response(2,3,1),0);self.assertGreater(response(3,2,1),0)
    def test_invalid(self):
        for a,b,c,L in [(1,2,-1,40),(-1,1,0,40),(1,np.nan,1,40),(1,2,20,40),(1,1,1,0)]:
            with self.assertRaises(ValueError):response(a,b,c,L)
    def test_radial_integral(self):
        def norm(v):return quad(lambda r:np.sqrt(2/np.pi)*r**3*np.exp(-r*r/(2*v))/v**1.5,0,np.inf)[0]
        self.assertAlmostEqual(response(3.2,4.,3.4),norm(40-3.4*4)/norm(40-3.4*3.2)-1,places=11)
    def test_count_action_degeneracy(self):np.testing.assert_allclose(response([1,2],[2,4],3),response([2,4],[4,8],1.5))
    def test_units(self):self.assertAlmostEqual(response(2,3,4,40),response(2,3,4000,40000))
    def test_dilute_limit(self):self.assertAlmostEqual(response(3,4,1e-4)/1e-4,-1/80,delta=2e-7)
    def test_centering(self):self.assertAlmostEqual(contrast([2,2,2],[5,4,3],3,[0,1,1])[1:].mean(),0)
    def test_mask(self):
        with self.assertRaises(ValueError):contrast([1,2],[2,3],1,[0,0])
    def test_synthetic_fit(self):
        a=np.full(4,2.);b=np.array([3,2.8,2.3,2.2]);near=np.array([1,1,0,0],bool)
        target=contrast(a,b,3.4,~near)[near][None,:]
        c,_,_=fit(a,b,target,near,~near);self.assertAlmostEqual(c,3.4,places=5)
    def test_opposite_sign(self):
        a=np.ones(4);b=np.array([1.1,1.1,1.5,1.5]);near=np.array([1,1,0,0],bool)
        c,_,_=fit(a,b,np.array([[-.1,-.1]]),near,~near);self.assertEqual(c,0)
    def test_input(self):
        p,t=load_input(Path(__file__).parent/'inputs/profiles.csv');self.assertEqual(len(p),4)
        self.assertEqual(t[60].shape,(2,30));self.assertAlmostEqual(100*t[60][0,:13].mean(),-5.546246368294435)
    def test_search_refinement(self):
        p,t=load_input(Path(__file__).parent/'inputs/profiles.csv');D,a,b=p['recognition_only'][45];near=D<=150;far=(D>=200)&(D<=300)
        c,_,_=fit(a,b,t[45][:,near],near,far,ngrid=513);d,_,_=fit(a,b,t[45][:,near],near,far,ngrid=4097)
        self.assertAlmostEqual(c,d,places=5)
    def test_floor(self):
        a=np.ones(4);b=np.array([3,3,2,2]);near=np.array([1,1,0,0],bool)
        c,_,_=fit(a,b,np.array([[-.9,-.9]]),near,~near,floor=.5);self.assertGreaterEqual(1-c*b.max()/40,.5-1e-14)
    def test_empty_pool(self):
        c,_,_=fit(np.zeros(4),np.zeros(4),np.zeros((1,2)),[1,1,0,0],[0,0,1,1]);self.assertEqual(c,0)

if __name__=='__main__':unittest.main()
