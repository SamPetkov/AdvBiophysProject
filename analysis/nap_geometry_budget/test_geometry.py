import unittest
import numpy as np
from geometry import (Material,coverage_budget,physical_counts,slot_mask,chain,
                      second_moment,continuous_second_moment,sample,summarize)

class GeometryTests(unittest.TestCase):
    def test_budget_reference(self):
        self.assertAlmostEqual(coverage_budget(500),.025)
    def test_budget_alternative(self):
        self.assertAlmostEqual(coverage_budget(750),.0375)
    def test_budget_invalid(self):
        for kwargs in [dict(complexes=-1),dict(complexes=2,share=2),
                       dict(complexes=2,target_bp=0)]:
            with self.assertRaises(ValueError):coverage_budget(**kwargs)
    def test_disperse_exact_count(self):
        self.assertEqual(slot_mask(count=100).sum(),100)
    def test_cluster_exact_count(self):
        m=slot_mask(count=101,placement="clustered")
        self.assertEqual(m.sum(),101)
        self.assertEqual(np.diff(np.flatnonzero(m)).min(),1)
    def test_random_is_repeatable(self):
        self.assertTrue(np.array_equal(slot_mask(count=30,placement="random"),
                                       slot_mask(count=30,placement="random")))
    def test_invalid_count(self):
        with self.assertRaises(ValueError):slot_mask(count=4001)
    def test_count_adapter_conserves(self):
        c,f,d=physical_counts([.1,.2],.1,[1,2],1000,500)
        self.assertAlmostEqual(c.sum()+f,500)
        self.assertTrue(np.allclose(d,[.125,.125]))
    def test_adapter_unit_scaling(self):
        a=physical_counts([.1,.2],.1,[1,2],1000,500)
        b=physical_counts([1e-31,2e-31],1e-31,[1,2],1000,500)
        for x,y in zip(a,b):self.assertTrue(np.allclose(x,y))
    def test_adapter_requires_nonempty(self):
        with self.assertRaises(ValueError):physical_counts([0],0,[1],1000,5)
    def test_rod(self):
        self.assertAlmostEqual(second_moment([1,2,3],[1,1]),36)
    def test_freely_jointed(self):
        self.assertAlmostEqual(second_moment([1,2,3],[0,0]),14)
    def test_dense_covariance_identity(self):
        rng=np.random.default_rng(4);l=rng.uniform(.1,3,10);r=rng.uniform(0,1,9)
        mat=np.eye(10)
        for i in range(10):
            for j in range(i+1,10):mat[i,j]=mat[j,i]=r[i:j].prod()
        self.assertAlmostEqual(second_moment(l,r),float(l@mat@l),places=12)
    def test_uniform_continuum_formula(self):
        L,p=13600.,40.
        exact=2*p*(L-p*(1-np.exp(-L/p)))
        self.assertAlmostEqual(continuous_second_moment([L],[p]),exact,places=8)
    def test_continuum_partition_invariance(self):
        self.assertAlmostEqual(continuous_second_moment([100]*40,[40]*40),
                               continuous_second_moment([4000],[40]),places=8)
    def test_continuum_small_piece(self):
        self.assertAlmostEqual(continuous_second_moment([1e-7],[40])/1e-14,1.,places=8)
    def test_shortening_conserved_footprint(self):
        mask=slot_mask(count=100)
        a=chain(mask,10);b=chain(mask,5)
        self.assertAlmostEqual(a[0].sum(),b[0].sum(),places=8)
    def test_hinge_number_under_refinement(self):
        mask=slot_mask(count=100)
        self.assertEqual(chain(mask,10,action="hinge")[2].sum(),100)
        self.assertEqual(chain(mask,5,action="hinge")[2].sum(),100)
    def test_hinge_is_not_stiffener(self):
        mask=slot_mask(count=100)
        b=chain(mask,action="bare");h=chain(mask,action="hinge")
        self.assertLess(second_moment(*h[:2]),second_moment(*b[:2]))
    def test_pure_stiffening_second_moment(self):
        mask=slot_mask(count=100)
        b=chain(mask,action="bare");s=chain(mask,action="stiffening")
        self.assertGreater(second_moment(*s[:2]),second_moment(*b[:2]))
    def test_discrete_refinement(self):
        mask=slot_mask(count=100)
        material=Material()
        phys=np.where(mask,10*.34*material.contour_ratio,10*.34)
        per=np.where(mask,material.occupied_lp_nm,material.bare_lp_nm)
        ref=continuous_second_moment(phys,per)
        errors=[abs(second_moment(*chain(mask,dx)[:2])-ref) for dx in [10,5,2.5]]
        self.assertLess(errors[1],errors[0]/3)
        self.assertLess(errors[2],errors[1]/3)
    def test_empty_effect_identical_paths(self):
        c=chain(slot_mask(segment_bp=1000,count=0))
        s=sample([c,c],100,2)
        self.assertTrue(np.array_equal(s[:,0],s[:,1]))
    def test_sampler_second_moment(self):
        c=chain(slot_mask(segment_bp=1000,count=0))
        s=sample([c],12000,8)[:,0]**2
        se=s.std(ddof=1)/np.sqrt(len(s))
        self.assertLess(abs(s.mean()-second_moment(*c[:2])),5*se)
    def test_sample_reproducibility(self):
        c=chain(slot_mask(segment_bp=1000,count=0))
        self.assertTrue(np.array_equal(sample([c],10,3),sample([c],10,3)))
    def test_summary_identity(self):
        c=chain(slot_mask(segment_bp=1000,count=0))
        r=sample([c,c],100,2)
        out=summarize(r,[c,c],["base","same"])
        self.assertEqual(out[1]["relative_change_percent"],0)
        self.assertEqual(out[1]["change_sampling_se_percent"],0)
    def test_invalid_step(self):
        with self.assertRaises(ValueError):chain(slot_mask(count=2),3.)
    def test_invalid_moments(self):
        with self.assertRaises(ValueError):second_moment([1,2],[2])
    def test_material_validation(self):
        with self.assertRaises(ValueError):Material(bare_lp_nm=0).validate()

if __name__=="__main__":unittest.main()
