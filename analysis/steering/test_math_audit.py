"""Independent analytic checks; not reproduction of Harju's experimental data."""
import unittest
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def two_clock(t,binding,mechanics,gain=1.):
    t=np.asarray(t,dtype=float)
    if min(binding,mechanics)<=0:raise ValueError('Times must be positive')
    if binding==mechanics:return gain*(t/mechanics)*np.exp(-t/mechanics)
    d=1/mechanics-1/binding
    return gain*np.exp(-t/mechanics)*np.expm1(t*d)/(mechanics*d)

class MathematicalAudit(unittest.TestCase):
    def test_finite_pool_jump_and_growth_supply(self):
        for evict in (0,.2,1):
            S,B,F=4.,1.6,.7
            Sp,Bp,Fp=2*S,(1-evict)*B,F+evict*B
            self.assertAlmostEqual(Bp+Fp,B+F)
            self.assertAlmostEqual(Bp/Sp,(1-evict)*B/S/2)
        c0,theta0=.8,.3
        S0,V0,dS,dV=2.,1.,.4,.2
        N0=c0*V0+theta0*S0
        self.assertAlmostEqual(N0+theta0*dS+c0*dV,c0*(V0+dV)+theta0*(S0+dS))
    def test_front_lengths_derivatives_and_identifiability(self):
        D,kappa,tau=2000.,.3,10.
        v=np.array([13.,26.,52.]);q=np.sqrt(v*v+4*D*kappa)
        ell=2*D/(v+q);dell=(v/q-1)/(2*kappa)
        self.assertTrue(np.allclose(D/ell**2-v/ell-kappa,0,atol=1e-12))
        self.assertTrue(np.all(dell<0));self.assertTrue(np.all(np.diff(v*tau)>0))
        est=np.linalg.lstsq(np.column_stack([np.ones(3),-ell**2]),v*ell,rcond=None)[0]
        np.testing.assert_allclose(est,[D,kappa],rtol=1e-12)
    def test_feedback_unique_equilibrium_over_parameter_grid(self):
        for n in (.1,.8,1.,3.):
            for gamma in (0.,.3,2.):
                a,b,J,k0,kG=1.,.7,.2,.15,.8
                f=lambda g:a*(n-g)*(1-g)*np.exp(gamma*J/(k0+kG*g))-b*g
                grid=np.linspace(0,min(n,1),501)
                self.assertGreater(f(grid[0]),0);self.assertLess(f(grid[-1]),0)
                self.assertTrue(np.all(np.diff(f(grid))<0))
                g=brentq(f,0,min(n,1));s=J/(k0+kG*g)
                fg=a*np.exp(gamma*s)*(2*g-n-1)-b
                fs=gamma*a*(n-g)*(1-g)*np.exp(gamma*s)
                jac=np.array([[fg,fs],[-kG*s,-(k0+kG*g)]])
                self.assertLess(np.trace(jac),0);self.assertGreater(np.linalg.det(jac),0)
                self.assertLess(np.max(np.linalg.eigvals(jac).real),0)
    def test_two_clock_formula_symmetry_and_equal_rate_limit(self):
        t=np.linspace(0,60,301)
        np.testing.assert_allclose(two_clock(t,2,12),two_clock(t,12,2,1/6),rtol=1e-12,atol=1e-14)
        exact=(t/5)*np.exp(-t/5)
        np.testing.assert_allclose(two_clock(t,5,5),exact)
        np.testing.assert_allclose(two_clock(t,5+1e-7,5),exact,atol=2e-8)
        sol=solve_ivp(lambda _,y:[-y[0]/2,(y[0]-y[1])/12],[0,60],[1,0],t_eval=t,rtol=1e-10,atol=1e-12)
        np.testing.assert_allclose(sol.y[1],two_clock(t,2,12),atol=2e-11)
    def test_fixed_contacts_allow_different_geometry(self):
        p=np.array([.2,.4,.4]);F=np.array([1.,0.,0.]);G=np.array([1.,2.,10.])
        Fc=F-p@F;Gc=G-p@G
        r=Gc-(p@(Gc*Fc))/(p@(Fc*Fc))*Fc
        self.assertAlmostEqual(p@r,0);self.assertAlmostEqual(p@(r*F),0)
        self.assertAlmostEqual(p@(r*r),12.8)
        for eps in (-.2,0,.2):
            pe=p*(1+eps*r)
            self.assertTrue((pe>=0).all());self.assertAlmostEqual(pe.sum(),1)
            self.assertAlmostEqual(pe@F,.2);self.assertAlmostEqual(pe@G,5+eps*12.8)
    def test_harmonic_statistic_is_separation_of_means(self):
        N,m,j,L=100,20,10,1.;vals=[]
        for alpha in (1.,1.5,2.,3.):
            var=np.ones(N);var[:m]=alpha
            delta=2*L*var[:j].sum()/var.sum()
            self.assertAlmostEqual(delta,2*L*alpha*j/(alpha*m+N-m));vals.append(delta)
        self.assertTrue(np.all(np.diff(vals)>0))
    def test_discrete_chain_and_continuum_limit_are_distinct(self):
        b=np.array([5.,4.5]);lp=np.array([40.,70.]);rho=np.exp(-b/lp)
        discrete=np.sqrt((b[1]**2*(1+rho[1])/(1-rho[1]))/(b[0]**2*(1+rho[0])/(1-rho[0])))
        continuum=np.sqrt(.9*70/40)
        self.assertLess(abs(discrete/continuum-1),.001);self.assertNotEqual(discrete,continuum)
    def test_printed_mass_rescaling_is_not_mass_conservation(self):
        N,Np,m=100,200,3.
        self.assertNotEqual(Np*(m*Np/N),N*m);self.assertEqual(Np*(m*N/Np),N*m)

if __name__=='__main__':unittest.main(verbosity=2)
