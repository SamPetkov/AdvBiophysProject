"""Executable checks supporting, not replacing, the derivations in DECISION.md."""
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_banded
from null_models import lengths, green, delayed_unit_profile, remove_global_scale, window_means, recover_length, adjacent_from_cumulative

class NullModelChecks(unittest.TestCase):
    def test_01_ode_and_source_jump(self):
        D,k,v,J = 2000.,.3,26.,4.
        a,b=lengths(D,k,v); s0=green(0,D,k,v,J)
        self.assertAlmostEqual(D/a**2-v/a-k,0,places=14)
        self.assertAlmostEqual(D/b**2+v/b-k,0,places=14)
        self.assertAlmostEqual(D*(-s0/a-s0/b),-J,places=13)

    def test_02_one_field_has_both_speed_trends(self):
        ls=np.array([lengths(2000,.3,v) for v in [6.5,13,26,52,104]])
        self.assertTrue(np.all(np.diff(ls[:,0])<0))
        self.assertTrue(np.all(np.diff(ls[:,1])>0))

    def test_03_tail_invariants_random_parameters(self):
        rng=np.random.default_rng(20261025)
        for _ in range(200):
            D,k,v=np.exp(rng.uniform(-3,3,3))
            a,b=lengths(D,k,v)
            np.testing.assert_allclose(a*b,D/k,rtol=1e-12)
            np.testing.assert_allclose(b-a,v/k,rtol=2e-10)

    def test_04_independent_finite_difference_boundary_value_solver(self):
        D,k,v,J=2000.,.3,26.,1.
        x=np.linspace(-2000,2000,8001);h=x[1]-x[0];m=len(x)-2
        ab=np.zeros((3,m));ab[1]=2*D/h**2+k
        ab[0,1:]=-D/h**2-v/(2*h);ab[2,:-1]=-D/h**2+v/(2*h)
        rhs=np.zeros(m);rhs[len(x)//2-1]=J/h
        rhs[0]+=(D/h**2-v/(2*h))*green(x[0],D,k,v,J)
        rhs[-1]+=(D/h**2+v/(2*h))*green(x[-1],D,k,v,J)
        num=solve_banded((1,1),ab,rhs)
        exact=green(x[1:-1],D,k,v,J)
        err=np.max(np.abs(num-exact))/green(0,D,k,v,J)
        self.assertLess(err,2e-5)

    def test_05_mechanical_filter_against_independent_quadrature(self):
        a,b=lengths(2000,.3,26)
        for c in [30.,b,260.]:
            for x in [-400.,-100.,0.,50.]:
                def integrand(u):
                    y=x+u
                    return np.exp(-u/c)/c*np.exp(-max(y,0)/a+min(y,0)/b)
                cut=max(0.,-x)
                val=quad(integrand,0,cut,epsabs=1e-12)[0] if cut else 0.
                val+=quad(integrand,cut,np.inf,epsabs=1e-12)[0]
                self.assertAlmostEqual(float(delayed_unit_profile(x,a,b,c)),val,places=10)

    def test_06_positive_filter_cannot_create_sign_change(self):
        a,b=lengths(2000,.3,26)
        x=np.linspace(-3000,1000,10001)
        for c in [1.,30.,b,260.,500.]:
            self.assertGreaterEqual(float(delayed_unit_profile(x,a,b,c).min()),-1e-14)

    def test_07_initial_baseline_can_create_apparent_two_sided_signs(self):
        a,b=lengths(2000,.3,26);G,A,c=.9,.6,260.
        def E(x):return G*(1+A*delayed_unit_profile(x,a,b,c))-1
        front=quad(E,0,100)[0]/100;rear=quad(E,-100,0)[0]/100
        self.assertLess(front,0);self.assertGreater(rear,0)
        for x in [-100.,0.,100.]:
            self.assertGreater(float(remove_global_scale(E(x),G-1)),0)

    def test_08_double_ratio_removes_only_shared_scale(self):
        rng=np.random.default_rng(123)
        for _ in range(100):
            G=rng.uniform(.5,1.5);h=rng.uniform(-.4,.4,8)
            E=G*(1+h)-1
            np.testing.assert_allclose(remove_global_scale(E,G-1),h,atol=1e-14)
        # A locally perturbed reference produces a known bias, not exact recovery.
        np.testing.assert_allclose(remove_global_scale(.8*(1+.2)-1,.8*(1+.1)-1),(1+.2)/(1+.1)-1)

    def test_09_length_recovery_without_background_or_gain(self):
        for ell in [25.,50.,100.,300.]:
            for B,A in [(-.1,.2),(.3,-.08),(.0,2.)]:
                m=window_means(B,A,ell,50.,5,30.)
                self.assertAlmostEqual(recover_length(m,50),ell,places=9)
                r=np.exp(-50/ell)
                for j in [2,3]:
                    self.assertAlmostEqual(m[j+1]-m[j],r*(m[j]-m[j-1]),places=13)

    def test_10_cumulative_conversion_and_unidentifiable_limits(self):
        m=window_means(-.04,-.1,70.,50.,5)
        cumulative=np.cumsum(m)/np.arange(1,6)
        np.testing.assert_allclose(adjacent_from_cumulative(cumulative),m,atol=1e-14)
        with self.assertRaises(ValueError):recover_length([1.,1.,1.],50)
        with self.assertRaises(ValueError):recover_length([1.,2.,1.],50)

    def test_11_positive_mixture_gives_log_convex_differences(self):
        rng=np.random.default_rng(987)
        for _ in range(100):
            decay=np.exp(rng.uniform(np.log(20),np.log(400),3));amp=rng.uniform(.1,2,3)
            m=.3+sum(window_means(0,A,ell,50,6) for A,ell in zip(amp,decay))
            d=m[:-1]-m[1:];ratios=d[1:]/d[:-1]
            self.assertTrue(np.all(np.diff(ratios)>=-1e-12))
            self.assertTrue(np.all(d[:-2]*d[2:]-d[1:-1]**2>=-1e-12))

    def test_12_mechanical_delay_changes_rear_not_ahead_tail(self):
        a,b=lengths(2000,.3,26);c=260.
        yp=delayed_unit_profile(np.array([100.,200.]),a,b,c)
        observed_a=-100/np.log(yp[1]/yp[0])
        ym=delayed_unit_profile(np.array([-10000.,-9900.]),a,b,c)
        observed_b=100/np.log(ym[1]/ym[0])
        self.assertAlmostEqual(observed_a,a,places=10)
        self.assertAlmostEqual(observed_b,c,places=8)
        self.assertGreater(abs(observed_a*observed_b-2000/.3),1000)

if __name__=='__main__':unittest.main(verbosity=2)
