import unittest
import numpy as np
from finite_bends import bend_chain, sample_fixed, angle_for_rms_removal
from geometry import slot_mask, second_moment
class TestFiniteBends(unittest.TestCase):
    def test_no_bend_is_bare(self):
        c,ct,st,cb,sb=bend_chain(slot_mask(segment_bp=1000,count=10),0)
        np.testing.assert_array_equal(cb,1);np.testing.assert_array_equal(sb,0)
        self.assertTrue(np.all(c[1]>0))
    def test_zero_count_all_angles_identical(self):
        s,_=sample_fixed(slot_mask(segment_bp=1000,count=0),[0,30,90],100)
        np.testing.assert_array_equal(s[:,0],s[:,1]);np.testing.assert_array_equal(s[:,0],s[:,2])
    def test_first_moment_multiplier(self):
        m=slot_mask(segment_bp=1000,count=10);r=bend_chain(m,60)[0][1]/bend_chain(m,0)[0][1]
        self.assertEqual(np.sum(np.isclose(r,.5)),10)
        self.assertTrue(np.all(np.isclose(r,1)|np.isclose(r,.5)))
    def test_dense_covariance_independent(self):
        c=bend_chain(slot_mask(segment_bp=100,count=4),110)[0];ds,rho=c[:2];ans=np.sum(ds**2)
        for i in range(len(ds)):
            for j in range(i+1,len(ds)):ans+=2*ds[i]*ds[j]*np.prod(rho[i:j])
        self.assertAlmostEqual(ans,second_moment(ds,rho),places=9)
    def test_no_count_target_unreachable(self):
        with self.assertRaises(ValueError):angle_for_rms_removal(slot_mask(count=0))
    def test_target_bracket(self):
        m=slot_mask(count=100);a=angle_for_rms_removal(m)
        c0=bend_chain(m,0)[0];c=bend_chain(m,a)[0]
        self.assertAlmostEqual(np.sqrt(second_moment(*c0[:2])/second_moment(*c[:2]))-1,.1,places=10)
        self.assertGreater(a,0);self.assertLess(a,180)
    def test_fixed90_cuts_first_moment(self):
        c=bend_chain(slot_mask(segment_bp=1000,count=10),90)[0]
        self.assertEqual(np.sum(abs(c[1])<1e-14),10)
    def test_angle_validation(self):
        for a in [-1,181,np.nan,np.inf]:
            with self.assertRaises(ValueError):bend_chain(slot_mask(),a)
    def test_resolution_keeps_bend_count(self):
        for dx in [10,5,2.5]:
            _,_,_,cb,_=bend_chain(slot_mask(count=100),60,dx)
            self.assertEqual(np.sum(cb<.9),100)
    def test_deterministic_sample(self):
        m=slot_mask(segment_bp=1000,count=10)
        a,_=sample_fixed(m,[0,30,90],64,77);b,_=sample_fixed(m,[0,30,90],64,77)
        np.testing.assert_array_equal(a,b)
    def test_sampling_moment_agreement(self):
        s,c=sample_fixed(slot_mask(segment_bp=1000,count=10),[0,30,60,90],20000,791)
        for i,cc in enumerate(c):
            v=s[:,i]**2;se=v.std(ddof=1)/np.sqrt(len(v))
            self.assertLess(abs(v.mean()-second_moment(*cc[:2])),6*se)
    def test_invalid_sample_count(self):
        with self.assertRaises(ValueError):sample_fixed(slot_mask(),[0,30],1)
if __name__=='__main__':unittest.main()
