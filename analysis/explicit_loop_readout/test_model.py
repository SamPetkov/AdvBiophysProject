import unittest
import numpy as np
from scipy.stats import poisson
from model import (effective_length, discrete_laplacian_length, count_weights,
                   mixture, relative_distance, invalid_linear_probability,
                   conditional_samples)

class ExactGaussianControls(unittest.TestCase):
    def test_free_chain(self):
        self.assertEqual(effective_length(40.,np.array([]),np.array([])),40.)

    def test_one_soft_loop(self):
        for c in (0.,.01,.5,10.):
            self.assertAlmostEqual(effective_length(40.,[3.],[8.],c),40.-25/(5+c))

    def test_disjoint_hard_loops(self):
        self.assertAlmostEqual(effective_length(40.,[1.,12.],[6.,18.]),29.)

    def test_nested_hard_loops(self):
        self.assertAlmostEqual(effective_length(40.,[2.,5.],[20.,10.]),22.)

    def test_redundant_hard_loops(self):
        self.assertAlmostEqual(effective_length(40.,[2.,2.],[9.,9.]),33.)

    def test_redundant_soft_loops(self):
        # Two equal springs are one spring with half the compliance.
        x=effective_length(40.,[2.,2.],[9.,9.],.5)
        y=effective_length(40.,[2.],[9.],.25)
        self.assertAlmostEqual(x,y)

    def test_reordering_and_translation(self):
        a=np.array([1.,5.,14.]);b=np.array([8.,11.,26.])
        x=effective_length(40.,a,b,.2)
        self.assertAlmostEqual(x,effective_length(40.,a[::-1],b[::-1],.2))
        self.assertAlmostEqual(x,effective_length(40.,a+2,b+2,.2))

    def test_contour_rescaling(self):
        a=np.array([2.,7.,13.]);b=a+5
        x=effective_length(40.,a,b,.3)
        self.assertAlmostEqual(effective_length(280.,7*a,7*b,2.1),7*x)

    def test_independent_laplacian(self):
        rng=np.random.default_rng(128)
        for n in (1,2,4,7):
            for c in (.05,1.,8.):
                a=rng.uniform(0,30,n);b=a+rng.uniform(.5,8,n)
                self.assertAlmostEqual(effective_length(40.,a,b,c),
                                       discrete_laplacian_length(40.,a,b,c),places=8)

    def test_more_crosslinks_never_increase_variance(self):
        rng=np.random.default_rng(444)
        a=rng.uniform(0,33,(60,12));b=a+7
        prev=np.full(60,40.)
        for n in range(1,13):
            val=effective_length(40.,a[:,:n],b[:,:n],.05)
            self.assertTrue(np.all(val<=prev+1e-9));prev=val

    def test_stiffer_links_never_increase_variance(self):
        a=np.array([2.,5.,9.]);b=a+8
        vals=[effective_length(40.,a,b,c) for c in (0.,.01,.1,1.,10.)]
        self.assertTrue(np.all(np.diff(vals)>0))

    def test_overlapping_loops_do_not_subtract_twice(self):
        # Identical hard loops remove seven, not fourteen contour units.
        self.assertAlmostEqual(effective_length(40.,[1.,1.],[8.,8.]),33.)

    def test_full_endpoint_closure(self):
        self.assertAlmostEqual(effective_length(40.,[0.],[40.]),0.)

    def test_invalid_graphs_rejected(self):
        for a,b in [([-1.],[3.]),([2.],[1.]),([1.],[41.]),([np.nan],[3.])]:
            with self.assertRaises(ValueError):effective_length(40.,a,b)
        with self.assertRaises(ValueError):effective_length(40.,[1.],[2.],-1.)

    def test_mean_norm_from_independent_gaussian_samples(self):
        r=float(effective_length(40.,[2.,7.],[9.,16.],.05))
        rng=np.random.default_rng(9001)
        y=np.linalg.norm(rng.normal(size=(200000,3))*np.sqrt(r),axis=1)
        exact=2*np.sqrt(2/np.pi)*np.sqrt(r)
        self.assertLess(abs(y.mean()-exact),5*y.std(ddof=1)/np.sqrt(len(y)))

class CountAndObservationControls(unittest.TestCase):
    def test_count_weights_conserve_probability(self):
        for fam in ('poisson','binomial'):
            w,t=count_weights(np.array([0.,1.,5.]),20,fam)
            np.testing.assert_allclose(w.sum(-1)+t,1,atol=2e-14)

    def test_zero_count_reference(self):
        c=np.array([[np.sqrt(40),5.,4.,3.]])
        h,tail=mixture(0.,c)
        self.assertEqual(h[0],np.sqrt(40));self.assertEqual(tail,0)

    def test_mean_norm_not_rms_mixture(self):
        # Two equally probable Gaussian components with variance 1 and 9.
        norms=np.array([[1.,3.]])
        m,_=mixture(.5,norms,span=40,family='binomial',total=1)
        self.assertAlmostEqual(m[0],2.)
        self.assertNotAlmostEqual(m[0],np.sqrt(5.))

    def test_constant_geometry_has_no_response_in_full_binomial(self):
        c=np.full((2,6),np.sqrt(40))
        x,lo,hi=relative_distance(.5,3.5,c,family='binomial',total=5)
        np.testing.assert_allclose(x,0,atol=2e-15)
        np.testing.assert_allclose(lo,hi,atol=1e-15)

    def test_initial_state_reference(self):
        c=np.sqrt(40/(1+np.arange(29)))[None,:]
        x,_,_=relative_distance([2.,4.],[2.,4.],c)
        np.testing.assert_array_equal(x,0)

    def test_count_tail_enclosure(self):
        c=np.array([[np.sqrt(40),5.,4.]])
        x,lo,hi=relative_distance(1.,2.,c)
        # Complete distribution with a legal, nonzero tail norm.
        cc=np.r_[c[0],np.full(90,3.)][None,:]
        truth,_,_=relative_distance(1.,2.,cc)
        self.assertTrue(np.all(truth>=lo));self.assertTrue(np.all(truth<=hi))

    def test_original_law_invalid_probability(self):
        self.assertAlmostEqual(invalid_linear_probability(4.4,6.77411145),poisson.sf(5,4.4))
        self.assertEqual(invalid_linear_probability(4.4,0.),0.)

    def test_integer_threshold_is_nonpositive(self):
        self.assertAlmostEqual(invalid_linear_probability(3.,10.),poisson.sf(3,3.))

    def test_binomial_poisson_limit(self):
        a,_=count_weights(4.,28)
        b,_=count_weights(4.,28,'binomial',1000000)
        self.assertLess(np.max(abs(a-b)),1e-6)

    def test_reproducible_topology_sampling(self):
        a,b=conditional_samples(40.,5.,nmax=5,per_batch=40,seeds=(112,223))
        c,d=conditional_samples(40.,5.,nmax=5,per_batch=40,seeds=(112,223))
        np.testing.assert_array_equal(a,c);np.testing.assert_array_equal(b,d)
        self.assertTrue(np.all(a*a<=b+1e-12))

    def test_invalid_distributions(self):
        for mu in [-1.,np.nan]:
            with self.assertRaises(ValueError):count_weights(mu,10)
        with self.assertRaises(ValueError):count_weights(501.,10,'binomial',500)
        with self.assertRaises(ValueError):mixture(1.,[[-2.]])
        with self.assertRaises(ValueError):conditional_samples(40.,41.)

if __name__=='__main__':unittest.main()
