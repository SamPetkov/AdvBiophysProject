"""Independent conservation, transport, kinetic and Gaussian-readout tests."""
from __future__ import annotations

import unittest
from math import pi, sqrt

import numpy as np

from geometry import (GeometryParameters, gaussian_laplacian,
                      mean_segment_distance, observe)
from model import (BP_PER_TURN, Parameters, binding_equilibrium, face_flux,
                   fork_input_turns_per_min, head_position,
                   plectoneme_proxy, simulate)


class TorsionTests(unittest.TestCase):
    def setUp(self):
        self.p = Parameters(duration_min=4., sample_every_min=.5)

    def test_source_has_one_fork_and_correct_units(self):
        p = self.p.with_changes(retained_fraction=1.)
        self.assertAlmostEqual(fork_input_turns_per_min(p),25_000/BP_PER_TURN)

    def test_zero_source_and_initial_stress_stays_zero(self):
        t=simulate(self.p.with_changes(fork_speed_kb_min=0.))
        self.assertTrue(np.array_equal(t.sigma, np.zeros_like(t.sigma)))
        self.assertTrue(np.array_equal(t.generated_turns, np.zeros(len(t.time_min))))

    def test_source_only_exact_total_turn_inventory(self):
        p=self.p.with_changes(smc_enabled=False,diffusion_kb2_min=0.,basal_topo_per_min=0.)
        t=simulate(p)
        expected=fork_input_turns_per_min(p)*p.duration_min
        self.assertAlmostEqual(t.stored_turns[-1],expected,places=10)
        self.assertAlmostEqual(t.topo_removed_turns[-1],0)
        self.assertTrue(np.array_equal(t.sigma[-1,1:], np.zeros(p.n_cells-1)))

    def test_reflecting_fluxes_are_zero(self):
        p=self.p.with_changes(smc_enabled=False)
        q=np.arange(p.n_cells,dtype=float)
        f=face_flux(q,.2,p)
        self.assertEqual(f[0],0.)
        self.assertEqual(f[-1],0.)
        self.assertAlmostEqual(f.sum(),-p.diffusion_kb2_min*(p.n_cells-1)/p.dx_kb)

    def test_diffusion_constant_field_exactly_stationary(self):
        p=self.p.with_changes(smc_enabled=False, fork_speed_kb_min=0.,
                              basal_topo_per_min=0., initial_sigma=.03)
        t=simulate(p)
        self.assertLess(np.max(abs(t.sigma-.03)),1e-14)

    def test_no_motor_equals_perfectly_transparent_zero_push(self):
        off=self.p.with_changes(smc_enabled=False)
        on=self.p.with_changes(smc_head_permeability=1.,smc_push_speed_kb_min=0.)
        np.testing.assert_allclose(simulate(on).sigma,simulate(off).sigma,atol=2e-15)

    def test_barrier_attenuates_flux_but_does_not_inject_turns(self):
        p=self.p.with_changes(smc_head_initial_kb=24.,smc_head_speed_kb_min=0.,
                              smc_push_speed_kb_min=0.,smc_head_permeability=0.1)
        q=np.linspace(1,2,p.n_cells)
        f=face_flux(q,.5,p)
        g=face_flux(q,.5,p.with_changes(smc_head_permeability=1.))
        gate=round(24/p.dx_kb)
        self.assertAlmostEqual(f[gate],0.1*g[gate])
        self.assertTrue(np.allclose(np.delete(f,gate),np.delete(g,gate)))

    def test_transport_motor_with_no_topo_preserves_ledger(self):
        p=self.p.with_changes(basal_topo_per_min=0.)
        t=simulate(p)
        self.assertLess(max(abs(t.ledger_error_turns)),1e-8)
        self.assertAlmostEqual(t.stored_turns[-1],t.generated_turns[-1],places=9)

    def test_gapr_topo_reduces_stored_load(self):
        p=self.p.with_changes(duration_min=12.,smc_head_speed_kb_min=1.)
        active=simulate(p)
        passive=simulate(p.with_changes(gapr_enabled=False))
        self.assertLess(active.stored_turns[-1],passive.stored_turns[-1])
        self.assertGreater(active.topo_removed_turns[-1],passive.topo_removed_turns[-1])
        self.assertLess(abs(active.ledger_error_turns).max(),1e-8)

    def test_gapr_without_topo_coupling_does_not_change_turn_transport(self):
        passive=simulate(self.p.with_changes(gapr_topo_stimulation=0.))
        bare=simulate(self.p.with_changes(gapr_enabled=False))
        np.testing.assert_allclose(passive.sigma,bare.sigma,atol=0,rtol=0)
        self.assertGreater(passive.occupancy[-1].max(),0.)

    def test_binding_prefers_positive_load(self):
        s=np.array([-.10,0.,.02,.08])
        theta=binding_equilibrium(s,self.p)
        self.assertEqual(theta[0],0.)
        self.assertEqual(theta[1],0.)
        self.assertAlmostEqual(theta[2],self.p.gapr_max_occupancy/2)
        self.assertTrue(np.all(np.diff(theta)>=0))

    def test_theta_bounded_in_full_trajectory(self):
        t=simulate(self.p)
        self.assertGreaterEqual(t.occupancy.min(),0)
        self.assertLessEqual(t.occupancy.max(),self.p.gapr_max_occupancy)

    def test_plectoneme_allocation_exact_energy_stationarity(self):
        s=np.array([0.,.04,.08,-.02]); theta=np.array([0.,.3,.6,0.])
        twist,w=plectoneme_proxy(s,theta,self.p)
        np.testing.assert_allclose(twist+w,s,atol=1e-15)
        self.assertTrue(np.all(w>=0))
        K=1+self.p.gapr_twist_stiffening*theta
        eps=self.p.sigma_buckle*(1+self.p.gapr_buckle_stiffening*theta)
        preferred=self.p.gapr_preferred_overtwist*theta
        derivative=-K*(s-w-preferred)+eps+self.p.writhe_quadratic_modulus*w
        np.testing.assert_allclose(derivative[w>0],0.,atol=1e-14)
        self.assertTrue(np.all(derivative[w==0]>=-1e-14))

    def test_gapr_stiffening_and_overtwist_raise_illustrative_buckling_threshold(self):
        s=np.array([.07])
        bare=plectoneme_proxy(s,np.array([0.]),self.p)[1]
        bound=plectoneme_proxy(s,np.array([.8]),self.p)[1]
        self.assertLess(bound[0],bare[0])

    def test_time_refinement(self):
        coarse=simulate(self.p)
        fine=simulate(self.p.with_changes(dt_min=.01))
        finer=simulate(self.p.with_changes(dt_min=.005))
        first=abs(coarse.stored_turns[-1]-fine.stored_turns[-1])
        second=abs(fine.stored_turns[-1]-finer.stored_turns[-1])
        # First-order time convergence is expected for the operator split.
        self.assertGreater(first/second,1.7)
        self.assertLess(first/second,2.3)
        self.assertLess(first,.2)
        self.assertLess(abs(coarse.sigma[-1].max()-fine.sigma[-1].max()),.002)

    def test_signed_negative_initial_perturbation_relaxes_without_gapr(self):
        p=self.p.with_changes(fork_speed_kb_min=0., initial_sigma=-.025,
                              smc_enabled=False, gapr_enabled=False)
        t=simulate(p)
        self.assertTrue((t.sigma[-1]<0).all())
        self.assertLess(abs(t.sigma[-1].mean()),abs(p.initial_sigma))
        self.assertLess(abs(t.ledger_error_turns).max(),1e-8)

    def test_invalid_cfl_rejected(self):
        with self.assertRaisesRegex(ValueError,"CFL"):
            self.p.with_changes(dt_min=.5,sample_every_min=.5).validate()

    def test_motor_never_exits_domain(self):
        with self.assertRaises(ValueError):
            self.p.with_changes(smc_head_speed_kb_min=100.).validate()

    def test_snapshot_and_timestep_integrity(self):
        with self.assertRaises(ValueError):
            self.p.with_changes(sample_every_min=.55).validate()
        t=simulate(self.p)
        self.assertEqual(len(t.time_min),9)
        self.assertEqual(t.time_min[-1],4.)
        self.assertAlmostEqual(head_position(4.,self.p),28.)


class GaussianReadoutTests(unittest.TestCase):
    def setUp(self):
        self.p=Parameters(duration_min=2.,sample_every_min=.5)
        self.g=GeometryParameters()

    def test_unconstrained_chain_has_exact_segment_mean(self):
        p=self.p.with_changes(smc_enabled=False)
        g=GeometryParameters(plectoneme_spring=0.,smc_spring=0.)
        a=gaussian_laplacian(p,g,np.zeros(p.n_cells),float("nan"))
        pairs=np.array([[0,10],[10,20],[0,30]])
        observed=mean_segment_distance(a,pairs)
        expected=np.sqrt(8/pi)*np.sqrt(np.array([10.,10.,30.]))
        np.testing.assert_allclose(observed,expected,rtol=1e-12)

    def test_single_extra_spring_has_known_effective_resistance(self):
        p=self.p.with_changes(smc_enabled=False)
        g=self.g
        a=gaussian_laplacian(p,g,np.zeros(p.n_cells),float("nan"))
        i,j=8,20
        stiffness=1.5
        a[i,i]+=stiffness;a[j,j]+=stiffness;a[i,j]-=stiffness;a[j,i]-=stiffness
        observed=mean_segment_distance(a,np.array([[i,j]]))[0]
        expected=sqrt(8/pi)*sqrt((j-i)/(1+stiffness*(j-i)))
        self.assertAlmostEqual(observed,expected,places=12)

    def test_zero_contact_model_has_zero_relative_extension(self):
        p=self.p.with_changes(smc_enabled=False)
        g=self.g.__class__(plectoneme_spring=0.,smc_spring=0.)
        t=simulate(p)
        x=observe(t,p,g)
        self.assertLess(abs(x.relative_extension).max(),1e-13)
        self.assertLess(abs(x.near_minus_far_pp).max(),1e-11)

    def test_own_baseline_and_finite_means(self):
        t=simulate(self.p)
        x=observe(t,self.p,self.g)
        self.assertTrue(np.isfinite(x.mean_distance).all())
        self.assertTrue(np.all(x.mean_distance>0))
        np.testing.assert_allclose(x.relative_extension[0],0.,atol=1e-15)

    def test_plectoneme_contacts_decrease_segment_distances(self):
        p=self.p.with_changes(smc_enabled=False)
        bare=gaussian_laplacian(p,GeometryParameters(plectoneme_spring=0.),
                                np.full(p.n_cells,.04),float("nan"))
        linked=gaussian_laplacian(p,self.g,np.full(p.n_cells,.04),float("nan"))
        a=mean_segment_distance(bare,np.array([[0,10]]))[0]
        b=mean_segment_distance(linked,np.array([[0,10]]))[0]
        self.assertLess(b,a)

    def test_chemical_topo_cannot_change_geometry_without_contacts(self):
        g=GeometryParameters(plectoneme_spring=0.)
        t1=simulate(self.p.with_changes(gapr_topo_stimulation=0.))
        t2=simulate(self.p.with_changes(gapr_topo_stimulation=4.))
        self.assertFalse(np.allclose(t1.sigma,t2.sigma))
        e1=observe(t1,self.p,g).relative_extension
        e2=observe(t2,self.p,g).relative_extension
        np.testing.assert_allclose(e1,e2,atol=1e-14)


if __name__=="__main__":
    unittest.main()
