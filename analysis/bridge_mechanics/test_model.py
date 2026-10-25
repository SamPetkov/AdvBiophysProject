import unittest
from dataclasses import replace
import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm
from scipy.integrate import quad
from model import *

class MeanDistanceTests(unittest.TestCase):
    def test_maxwell_mean_not_rms(self):
        v=np.array([1.,2.,4.]);m=np.zeros((3,3));var=np.repeat(v[:,None],3,axis=1)
        assert_allclose(mean_norm(m,var),2*np.sqrt(2*v/np.pi),rtol=2e-11)
        self.assertTrue(np.all(mean_norm(m,var)<np.sqrt(3*v)))
    def test_deterministic_limit(self):
        m=np.array([[0.,0.,2.],[3.,4.,0.],[0.,0.,0.]])
        assert_allclose(mean_norm(m,np.zeros_like(m)),[2.,5.,0.],atol=2e-10)
    def test_isotropic_noncentral_independent_formula(self):
        from scipy.special import erf
        m=np.array([.2,1.,3.,10.]);sigma=.7;a=m/sigma
        expected=sigma*np.sqrt(2/np.pi)*np.exp(-a*a/2)+(m+sigma*sigma/m)*erf(a/np.sqrt(2))
        mu=np.column_stack([np.zeros(len(m)),np.zeros(len(m)),m]);var=np.full_like(mu,sigma*sigma)
        assert_allclose(mean_norm(mu,var),expected,rtol=2e-10)
    def test_gauss_order(self):
        mu=np.array([[1.,2.,3.],[0.,0.,0.],[12.,.1,.2]])
        var=np.array([[.2,1.,4.],[.01,8.,.05],[.1,.2,6.]])
        assert_allclose(mean_norm(mu,var,64),mean_norm(mu,var,192),rtol=3e-7)
    def test_monte_carlo_anisotropic(self):
        rng=np.random.default_rng(127);mu=np.array([.3,-.2,1.5]);v=np.array([.4,1.2,.8])
        r=np.linalg.norm(mu+rng.normal(size=(200000,3))*np.sqrt(v),axis=1)
        self.assertLess(abs(r.mean()-mean_norm(mu,v)),4*r.std(ddof=1)/np.sqrt(len(r)))
    def test_bad_variance(self):
        with self.assertRaises(ValueError):mean_norm(np.zeros(3),np.array([-1.,0.,1.]))

class NetworkTests(unittest.TestCase):
    def setUp(self):
        self.p=Network(n=25,bridge_span=4,bridge_stride=2,bridge_strength=.1)
        self.H,self.f=assemble(self.p);self.m,self.c=equilibrium(self.H,self.f)
    def test_force_balance_of_internal_links(self):
        E=edge_matrix(10,[(0,4),(3,8)],[2.,3.]);assert_allclose(E@np.ones(10),0,atol=1e-15)
    def test_positive_definiteness(self):
        for H in self.H:self.assertGreater(np.linalg.eigvalsh(H).min(),0)
    def test_equilibrium_lyapunov(self):
        for h,c in zip(self.H,self.c):assert_allclose(h@c+c@h,2*np.eye(len(h)),atol=2e-12)
    def test_equilibrium_fixed_point(self):
        m,c=propagate(self.H,self.f,self.m,self.c,7)
        assert_allclose(m,self.m,atol=2e-12);assert_allclose(c,self.c,atol=2e-12)
    def test_semigroup(self):
        m0=self.m*1.4;c0=self.c*1.7
        m1,c1=propagate(self.H,self.f,m0,c0,.7)
        m2,c2=propagate(self.H,self.f,m1,c1,.3)
        m,c=propagate(self.H,self.f,m0,c0,1.)
        assert_allclose(m,m2,atol=2e-12);assert_allclose(c,c2,atol=2e-12)
    def test_independent_matrix_exponential(self):
        m0=self.m*1.4;c0=self.c*1.7;dt=.4
        m,c=propagate(self.H,self.f,m0,c0,dt)
        for k,h in enumerate(self.H):
            A=expm(-h*dt)
            assert_allclose(m[k],self.m[k]+A@(m0[k]-self.m[k]),atol=2e-12)
            assert_allclose(c[k],self.c[k]+A@(c0[k]-self.c[k])@A.T,atol=2e-12)
    def test_no_effect_control(self):
        p=replace(self.p,bridge_strength=0);h,f=assemble(p,0);h1,f1=assemble(p,3.)
        assert_allclose(h,h1);assert_allclose(f,f1)
    def test_centered_bridge_removal_monotonic_norm(self):
        p=replace(self.p,endpoint_separation=0);h,f=assemble(p,1);hb,fb=assemble(p,.2)
        m,c=equilibrium(h,f);mb,cb=equilibrium(hb,fb)
        for i in range(3):self.assertGreaterEqual(np.linalg.eigvalsh(cb[i]-c[i]).min(),-1e-12)
        _,d,_,_=distances(m,c,3);_,db,_,_=distances(mb,cb,3);self.assertTrue(np.all(db>=d-1e-12))
    def test_mobility_rescales_time(self):
        m1,c1=propagate(self.H,self.f,self.m*2,self.c*2,1,mobility=3)
        m2,c2=propagate(self.H,self.f,self.m*2,self.c*2,3,mobility=1)
        assert_allclose(m1,m2,atol=1e-12);assert_allclose(c1,c2,atol=1e-12)
    def test_segment_variance(self):
        centers,_,mu,var=distances(self.m,self.c,3);i=centers[0]-3;j=centers[0]+3;q=np.zeros(self.p.n);q[j]=1;q[i]=-1
        assert_allclose(var[0],[q@a@q for a in self.c],atol=1e-12)

class SourceDriveTests(unittest.TestCase):
    def test_periodic_mass(self):
        self.assertAlmostEqual(quad(lambda x:re_periodic(x),0,1)[0],1.,places=12)
    def test_deposition_ode(self):
        for r in [.1,.4,.9]:
            h=1e-6;num=(re_deposition(r+h)-re_deposition(r-h))/(2*h)
            self.assertAlmostEqual(num,(re_periodic(r)+.9+re_deposition(r))/(1+r),places=8)
    def test_percopy_accounting_during_replication(self):
        for r in [.1,.5,.9]:
            t=.3+.6*r
            mass=2*quad(lambda x:re_density(x,t),0,r)[0]+quad(lambda x:re_density(x,t),r,1)[0]
            self.assertAlmostEqual(mass,1+t,places=10)
    def test_cycle_closure(self):
        x=np.linspace(0,1,101);assert_allclose(re_density(x,1),re_periodic(x),atol=2e-15)
    def test_fork_eviction_zero(self):
        for r in [.25,.5,.75]:self.assertAlmostEqual(re_density(np.array([r]),.3+.6*r)[0],0,places=12)
    def test_g1_synthesis(self):
        x=np.linspace(.1,.9,5);assert_allclose(re_density(x,.2)-re_density(x,0),.2)

if __name__=='__main__':unittest.main()
