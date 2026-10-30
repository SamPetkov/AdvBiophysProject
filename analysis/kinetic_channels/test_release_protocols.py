"""Independent exact, accounting and protocol-boundary checks."""
import unittest
from dataclasses import replace
import numpy as np
from scipy.integrate import solve_ivp
from release_protocols import Experiment,matching_multiplier,rate_arrays,rhs,simulate,homogeneous_exact
from channels import step,clamped_equilibrium

class TestReleaseProtocols(unittest.TestCase):
    def setUp(self): self.p=Experiment(); self.t=np.linspace(0,40,161)

    def test_baseline_is_equilibrium_for_every_channel(self):
        for alpha in (0,.3,1):
            on,off=rate_arrays(self.p,alpha,1.)
            np.testing.assert_allclose(rhs(self.p.initial_state,self.p.capacities,on,off),0,atol=1e-16)

    def test_matching_preserves_both_plateau_rates(self):
        for alpha in (0,.3,1):
            on,off=rate_arrays(self.p,alpha,self.p.affinity)
            np.testing.assert_allclose(on,self.p.basal_on*self.p.affinity,atol=1e-15)
            np.testing.assert_allclose(off,self.p.basal_off_per_min,atol=1e-16)

    def test_exact_closed_pool_solution(self):
        r=simulate(self.p,1,'sustained',self.t)
        expected=homogeneous_exact(self.t,self.p.initial_occupancy,self.p.initial_state.sum(),
                                    self.p.basal_on*self.p.affinity,self.p.basal_off_per_min)
        np.testing.assert_allclose(r['occupancy'][:,0],expected,atol=2e-9,rtol=0)

    def test_exact_reset_solution(self):
        r=simulate(self.p,0,'affinity_reset',self.t)
        post=self.t>=4; initial=r['switch_before'][0];q=self.p.affinity
        expected=homogeneous_exact(self.t[post]-4,initial,self.p.initial_state.sum(),
                                    self.p.basal_on*q,self.p.basal_off_per_min*q)
        np.testing.assert_allclose(r['occupancy'][post,0],expected,atol=2e-9,rtol=0)

    def test_homogeneous_rise_matches_at_several_pool_sizes(self):
        for ratio in (.1,1.,10.):
            p=replace(self.p,free_to_bound=ratio)
            a=simulate(p,0,'affinity_reset',self.t);b=simulate(p,1,'affinity_reset',self.t)
            np.testing.assert_allclose(a['state'][self.t<4],b['state'][self.t<4],atol=1e-12,rtol=0)

    def test_high_affinity_washout_identical(self):
        a=simulate(self.p,0,'protein_washout',self.t);b=simulate(self.p,1,'protein_washout',self.t)
        np.testing.assert_allclose(a['state'],b['state'],atol=1e-12,rtol=0)

    def test_washout_analytic_exponential(self):
        r=simulate(self.p,.5,'protein_washout',self.t);post=self.t>=4
        expected=r['switch_before'][0]*np.exp(-self.p.basal_off_per_min*(self.t[post]-4))
        np.testing.assert_allclose(r['occupancy'][post,0],expected,atol=1e-9,rtol=0)

    def test_combined_reset_off_rate_scaling(self):
        r=simulate(self.p,0,'combined_reset',self.t);post=self.t>=4
        expected=r['switch_before'][0]*np.exp(-7*self.p.basal_off_per_min*(self.t[post]-4))
        np.testing.assert_allclose(r['occupancy'][post,0],expected,atol=1e-9,rtol=0)

    def test_closed_affinity_reset_retains_protein(self):
        r=simulate(self.p,0,'affinity_reset',self.t)
        np.testing.assert_allclose(r['state'].sum(axis=1),self.p.initial_state.sum(),atol=1e-12,rtol=0)
        self.assertTrue(np.all(r['exported']==0));self.assertTrue(np.all(r['free']>0))

    def test_washout_ledger_includes_initial_free_flush(self):
        r=simulate(self.p,1,'protein_washout',self.t)
        self.assertAlmostEqual(r['switch_after'][-1],r['switch_before'][-2])
        self.assertEqual(r['switch_after'][-2],0.)
        self.assertGreater(r['exported'][-1],r['exported'][self.t==4][0])
        np.testing.assert_allclose(r['state'].sum(axis=1),self.p.initial_state.sum(),atol=1e-12,rtol=0)

    def test_closed_reset_is_exact_time_rescaling(self):
        z=np.linspace(0,30,31)
        a=simulate(self.p,0,'affinity_reset',4+z/7)
        b=simulate(self.p,1,'affinity_reset',4+z)
        np.testing.assert_allclose(a['state'],b['state'],atol=3e-9,rtol=0)

    def test_heterogeneous_background_can_break_rise_match(self):
        p=replace(self.p,target_fraction=.25,free_to_bound=.1)
        a=simulate(p,0,'sustained',np.linspace(0,4,41));b=simulate(p,1,'sustained',np.linspace(0,4,41))
        self.assertGreater(np.max(np.abs(a['occupancy'][:,0]-b['occupancy'][:,0])),.01)

    def test_heterogeneous_normalized_washout_survival_still_matches(self):
        p=replace(self.p,target_fraction=.25,free_to_bound=.1)
        t=4+np.linspace(0,30,31)
        a=simulate(p,0,'protein_washout',t);b=simulate(p,1,'protein_washout',t)
        np.testing.assert_allclose(a['occupancy'][:,0]/a['occupancy'][0,0],
                                   b['occupancy'][:,0]/b['occupancy'][0,0],atol=2e-9,rtol=0)

    def test_independent_radau_with_smooth_affinity(self):
        p=replace(self.p,target_fraction=.25)
        a=simulate(p,.3,'affinity_decay',self.t)
        b=simulate(p,.3,'affinity_decay',self.t,method='Radau',rtol=2e-11,atol=2e-13)
        np.testing.assert_allclose(a['state'],b['state'],atol=3e-9,rtol=0)

    def test_existing_implicit_binding_step_converges_to_ode(self):
        p=replace(self.p,target_fraction=.25)
        on,off=rate_arrays(p,0,p.affinity);cap=p.capacities;initial=p.initial_state
        sol=solve_ivp(lambda t,y:rhs(y,cap,on,off),(0,4),initial,rtol=1e-11,atol=1e-13,method='DOP853')
        errors=[]
        for n in (40,80,160):
            B=initial[:-2].copy();F=initial[-2]
            for _ in range(n): B,F=step(B,cap,F,4/n,on,off)
            errors.append(np.max(np.abs(B-sol.y[:-2,-1])))
        self.assertGreater(errors[0]/errors[1],1.8);self.assertGreater(errors[1]/errors[2],1.8)

    def test_channel_equilibria_match_for_fixed_nonuniform_affinity(self):
        p=replace(self.p,target_fraction=.25);a=np.array([7.,1.]);N=p.initial_state.sum()
        for alpha in (0,.5,1):
            q=matching_multiplier(7,alpha)
            B,F=clamped_equilibrium(p.capacities,N,a,p.basal_on*q,p.basal_off_per_min*q)
            on,off=rate_arrays(p,alpha,7)
            np.testing.assert_allclose(rhs(np.r_[B,F,0],p.capacities,on,off),0,atol=1e-14,rtol=0)

    def test_no_affinity_change_no_channel_difference(self):
        p=replace(self.p,affinity=1.)
        a=simulate(p,0,'affinity_reset',self.t);b=simulate(p,1,'affinity_reset',self.t)
        np.testing.assert_allclose(a['occupancy'],p.initial_occupancy,atol=1e-10)
        np.testing.assert_array_equal(a['state'],b['state'])

    def test_reject_invalid_physical_parameters(self):
        for field,value in [('free_to_bound',0),('target_fraction',0),('initial_occupancy',1),
                            ('affinity',.5),('duration_min',41),('end_min',np.nan)]:
            with self.subTest(field=field):
                with self.assertRaises(ValueError):replace(self.p,**{field:value}).validate()

    def test_reject_invalid_times(self):
        for t in ([],[-1],[41],[1,0],[np.inf],[[1,2]]):
            with self.assertRaises(ValueError):simulate(self.p,0,'affinity_reset',np.array(t))

    def test_reject_unknown_protocol_and_alpha(self):
        with self.assertRaises(ValueError):simulate(self.p,0,'magic',self.t)
        with self.assertRaises(ValueError):simulate(self.p,2,'affinity_reset',self.t)
        with self.assertRaises(ValueError):simulate(self.p,0,'affinity_reset',self.t,multiplier=-1)

    def test_bound_continuity_at_washout(self):
        r=simulate(self.p,1,'combined_reset',np.array([4.]))
        np.testing.assert_array_equal(r['switch_before'][:-2],r['switch_after'][:-2])
        np.testing.assert_array_equal(r['state'][0],r['switch_after'])

    def test_exact_solution_long_time_equilibrium(self):
        p=self.p;T=p.initial_state.sum()
        B,F=clamped_equilibrium(np.array([1.]),T,np.array([7.]),p.basal_on,p.basal_off_per_min)
        expected=homogeneous_exact([1e6],p.initial_occupancy,T,p.basal_on*7,p.basal_off_per_min)
        np.testing.assert_allclose(expected,B,atol=2e-14)

if __name__=='__main__':unittest.main()
