"""Conservation and dissipation tests for the explicit loop-gate hypothesis."""

from dataclasses import replace
from math import pi
import unittest

import numpy as np

try:
    from .two_phase import Material, coefficients, equilibrium, gapr_material
    from .loop_gate import exchange_step, positive_relaxation_step
except ImportError:
    from two_phase import Material, coefficients, equilibrium, gapr_material
    from loop_gate import exchange_step, positive_relaxation_step


class GateTests(unittest.TestCase):
    def setUp(self):
        self.bare = Material()
        self.bound = gapr_material(800)

    def test_closed_gate_and_zero_dt_are_identity(self):
        for h, gamma in ((1.0, 0.0), (0.0, 0.1)):
            s = exchange_step(20, -3, self.bare, self.bound, .25, h, gamma)
            self.assertEqual((s.left_turns,s.right_turns), (20,-3))

    def test_conservation_and_discrete_energy_inequality(self):
        rng = np.random.default_rng(84)
        for _ in range(80):
            a,b = rng.uniform(-35,35,2)
            h,gamma = 10**rng.uniform(-2,2,2)
            s = exchange_step(a,b,self.bare,self.bound,.25,h,gamma)
            self.assertAlmostEqual(s.left_turns+s.right_turns, a+b, places=12)
            self.assertLessEqual(s.energy_after_pnnm+s.dissipation_bound_pnnm,
                                 s.energy_before_pnnm+1e-8)
            self.assertAlmostEqual(s.residual_turns,0.0,places=8)

    def test_flow_is_down_torque_not_bare_turn_gradient(self):
        # Equal bare excess turns are NOT equilibrium for different preferred Lk.
        s = exchange_step(3,3,self.bare,self.bound,.25,1,.01)
        self.assertGreater(s.transferred_left_to_right,0)
        self.assertLess(s.energy_after_pnnm,s.energy_before_pnnm)

    def test_zero_torque_does_not_equalize_bare_counts(self):
        s = exchange_step(0,self.bound.relaxed_shift_turns,
                          self.bare,self.bound,.25,30,10)
        self.assertAlmostEqual(s.transferred_left_to_right,0.0,places=12)

    def test_identical_domain_plateau_has_nonunique_equilibrium(self):
        a = equilibrium(20,self.bare,.25)
        b = equilibrium(30,self.bare,.25)
        self.assertEqual(a.phase,b.phase)
        self.assertEqual(a.phase,"coexistence")
        self.assertAlmostEqual(a.torque_pnnm,b.torque_pnnm)
        s=exchange_step(20,30,self.bare,self.bare,.25,1,1)
        self.assertAlmostEqual(s.transferred_left_to_right,0.0,places=11)

    def test_small_stretched_limit_matches_implicit_linear_formula(self):
        h,gamma=.7,.01
        a=coefficients(self.bare,.25).a_pnnm2
        k=4*pi*pi*a/self.bare.contour_nm
        s=exchange_step(2,0,self.bare,self.bare,.25,h,gamma)
        expected_difference=2/(1+2*h*gamma*k)
        self.assertAlmostEqual(s.left_turns-s.right_turns,expected_difference,places=11)

    def test_first_order_time_convergence_against_linear_exact_solution(self):
        a=coefficients(self.bare,.25).a_pnnm2
        k=4*pi*pi*a/self.bare.contour_nm
        gamma=.01
        exact=2*np.exp(-2*gamma*k*5)
        errors=[]
        for dt in (.5,.25,.125):
            left,right=2.,0.
            for _ in range(round(5/dt)):
                s=exchange_step(left,right,self.bare,self.bare,.25,dt,gamma)
                left,right=s.left_turns,s.right_turns
            errors.append(abs(left-right-exact))
        self.assertGreater(errors[0]/errors[1],1.9)
        self.assertGreater(errors[1]/errors[2],1.9)

    def test_topo_targets_shifted_reference_without_overshoot(self):
        s=positive_relaxation_step(25,self.bound,.25,1000,100)
        self.assertGreaterEqual(s.final_turns,self.bound.relaxed_shift_turns)
        self.assertLess(s.final_turns,self.bound.relaxed_shift_turns+.001)
        self.assertLessEqual(s.energy_after_pnnm+s.dissipation_bound_pnnm,
                             s.energy_before_pnnm+1e-8)

    def test_positive_relaxation_does_not_remove_negative_stress(self):
        s=positive_relaxation_step(0,self.bound,.25,1,1)
        self.assertEqual(s.removed_turns,0)

    def test_topo_analytic_implicit_small_stress(self):
        m=replace(self.bare,relaxed_shift_turns=3)
        h,gamma=.7,.01
        a=coefficients(m,.25).a_pnnm2
        k=4*pi*pi*a/m.contour_nm
        s=positive_relaxation_step(5,m,.25,h,gamma)
        self.assertAlmostEqual(s.final_turns,3+2/(1+h*gamma*k),places=11)

    def test_exchange_then_topo_ledger_and_energy(self):
        left,right,removed=25.,0.,0.
        energy=[]
        for _ in range(150):
            s=exchange_step(left,right,self.bound,self.bare,.25,.2,.02)
            a=positive_relaxation_step(s.left_turns,self.bound,.25,.2,.008)
            b=positive_relaxation_step(s.right_turns,self.bare,.25,.2,.002)
            left,right=a.final_turns,b.final_turns
            removed+=a.removed_turns+b.removed_turns
            energy.append(a.energy_after_pnnm+b.energy_after_pnnm)
            self.assertAlmostEqual(left+right+removed,25.,places=10)
        self.assertTrue(np.all(np.diff(energy)<=1e-9))

    def test_bad_step_parameters_rejected(self):
        for h,gamma in ((-1,1),(1,-1),(float("nan"),1),(1,float("inf"))):
            with self.assertRaises(ValueError):
                exchange_step(1,2,self.bare,self.bare,.25,h,gamma)
            with self.assertRaises(ValueError):
                positive_relaxation_step(1,self.bare,.25,h,gamma)

    def test_product_underflow_and_overflow_handled_explicitly(self):
        s=exchange_step(1,2,self.bare,self.bare,.25,1e-200,1e-200)
        self.assertEqual((s.left_turns,s.right_turns),(1,2))
        r=positive_relaxation_step(1,self.bare,.25,1e-200,1e-200)
        self.assertEqual(r.final_turns,1)
        with self.assertRaises(ValueError):
            exchange_step(1,2,self.bare,self.bare,.25,1e200,1e200)
        with self.assertRaises(ValueError):
            positive_relaxation_step(1,self.bare,.25,1e200,1e200)


if __name__ == "__main__":
    unittest.main()
