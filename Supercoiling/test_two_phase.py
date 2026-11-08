"""Independent thermodynamic checks for the reduced two-phase DNA model.

These are tests of the specified fixed-linking free energy, not validation
against an experimental curve and not a calculation of three-dimensional
writhe. The numerical oracle minimizes over phase fraction independently of
the implementation's common-tangent and lever-rule formulas.
"""
from __future__ import annotations

from dataclasses import replace
from math import isfinite, pi, sqrt
import unittest

import numpy as np
from scipy.optimize import minimize_scalar

try:
    from .two_phase import (
        Material, coefficients, equilibrium, gapr_material,
        infer_plectoneme_stiffness, response_fraction,
    )
except ImportError:  # Also support unittest discovery with -s Supercoiling.
    from two_phase import (
        Material, coefficients, equilibrium, gapr_material,
        infer_plectoneme_stiffness, response_fraction,
    )


def independent_coefficients(m: Material, force: float) -> tuple[float, float, float]:
    """Direct dimensioned branch coefficients; do not use the production API."""
    g = force - sqrt(m.kbt_pnnm * force / m.bending_nm)
    cs = m.twist_nm * (
        1.0 - m.twist_nm / (4.0 * m.bending_nm)
        * sqrt(m.kbt_pnnm / (m.bending_nm * force))
    )
    return g, m.kbt_pnnm * cs, m.kbt_pnnm * m.plectoneme_nm


def fraction_minimum(n: float, m: Material, force: float) -> tuple[float, float]:
    """Eliminate phase densities, then minimize over stretched fraction x.

    At a trial x, common torque gives the series-compliance expression
    e(x) = -x*g + omega**2/[2*(x/a + (1-x)/b)]. Include exact endpoints
    because a bounded numerical minimizer approaches but does not attain
    them. Return (minimum total free energy, minimizing fraction).
    """
    g, a, b = independent_coefficients(m, force)
    omega = 2.0 * pi * n / m.contour_nm

    def objective(x: float) -> float:
        return m.contour_nm * (
            -x * g + 0.5 * omega * omega / (x / a + (1.0 - x) / b)
        )

    result = minimize_scalar(
        objective, bounds=(0.0, 1.0), method="bounded",
        options={"xatol": 1e-13},
    )
    if not result.success:
        raise AssertionError(result.message)
    return min(
        (objective(0.0), 0.0),
        (objective(1.0), 1.0),
        (float(result.fun), float(result.x)),
    )


class TwoPhaseThermodynamicsTests(unittest.TestCase):
    def setUp(self) -> None:
        self.m = Material()
        self.force = 0.25
        self.c = coefficients(self.m, self.force)
        self.ns = self.m.contour_nm * self.c.omega_s_per_nm / (2.0 * pi)
        self.np = self.m.contour_nm * self.c.omega_p_per_nm / (2.0 * pi)

    def test_coefficients_have_correct_first_order_force_dependence(self) -> None:
        g, a, b = independent_coefficients(self.m, self.force)
        self.assertAlmostEqual(self.c.g_pn, g, places=14)
        self.assertAlmostEqual(self.c.a_pnnm2, a, places=12)
        self.assertAlmostEqual(self.c.b_pnnm2, b, places=12)
        h = 1e-6
        gm, am, _ = independent_coefficients(self.m, self.force - h)
        gp, ap, _ = independent_coefficients(self.m, self.force + h)
        self.assertAlmostEqual(self.c.gprime, (gp - gm) / (2.0 * h), places=9)
        self.assertAlmostEqual(self.c.aprime, (ap - am) / (2.0 * h), places=6)

    def test_relaxed_reference_is_torque_free_and_fully_stretched(self) -> None:
        m = replace(self.m, relaxed_shift_turns=6.0)
        state = equilibrium(6.0, m, self.force)
        self.assertEqual(state.phase, "stretched")
        self.assertEqual(state.excess_turns, 0.0)
        self.assertEqual(state.torque_pnnm, 0.0)
        self.assertEqual(state.stretched_fraction, 1.0)
        self.assertAlmostEqual(state.free_energy_pnnm, -m.contour_nm * self.c.g_pn)
        self.assertAlmostEqual(state.extension_nm, m.contour_nm * self.c.gprime)

    def test_common_tangent_matches_equal_torques_and_intercepts(self) -> None:
        g, a, b = independent_coefficients(self.m, self.force)
        ws, wp = self.c.omega_s_per_nm, self.c.omega_p_per_nm
        tau = self.c.torque_b_pnnm
        self.assertAlmostEqual(a * ws, tau, places=13)
        self.assertAlmostEqual(b * wp, tau, places=13)
        self.assertAlmostEqual(
            -g + 0.5 * a * ws * ws - tau * ws,
            0.5 * b * wp * wp - tau * wp,
            places=14,
        )
        self.assertGreater(wp, ws)

    def test_closed_form_agrees_with_independent_fraction_minimization(self) -> None:
        materials = (
            self.m,
            Material(bp=7400.0, bending_nm=60.0, twist_nm=110.0,
                     plectoneme_nm=16.0, contour_ratio=0.92, relaxed_shift_turns=3.0),
            Material(bp=16000.0, bending_nm=85.0, twist_nm=135.0,
                     plectoneme_nm=20.0, relaxed_shift_turns=-2.5),
        )
        for m in materials:
            for force in (0.25, 0.4):
                c = coefficients(m, force)
                ns = m.contour_nm * c.omega_s_per_nm / (2.0 * pi)
                np_ = m.contour_nm * c.omega_p_per_nm / (2.0 * pi)
                samples = (0.0, 0.45 * ns, ns, 0.5 * (ns + np_), np_, 1.2 * np_)
                for absolute_n in samples:
                    for sign in (-1.0, 1.0):
                        n = sign * absolute_n
                        with self.subTest(material=m, force=force, n=n):
                            state = equilibrium(n + m.relaxed_shift_turns, m, force)
                            energy, fraction = fraction_minimum(n, m, force)
                            self.assertAlmostEqual(state.free_energy_pnnm, energy, places=8)
                            self.assertAlmostEqual(state.stretched_fraction, fraction, delta=2e-7)

    def test_linking_ledger_includes_natural_shift_and_both_signed_phases(self) -> None:
        m = replace(self.m, relaxed_shift_turns=7.25)
        for n in (-1.2 * self.np, -0.5 * (self.ns + self.np), -0.5 * self.ns,
                  0.0, 0.5 * self.ns, 0.5 * (self.ns + self.np), 1.2 * self.np):
            state = equilibrium(n + m.relaxed_shift_turns, m, self.force)
            self.assertAlmostEqual(state.excess_turns, n, places=13)
            self.assertAlmostEqual(
                state.stretched_excess_turns + state.plectonemic_excess_turns,
                state.excess_turns, places=12,
            )
            self.assertAlmostEqual(
                state.relaxed_shift_turns + state.stretched_excess_turns
                + state.plectonemic_excess_turns,
                state.delta_lk_bare, places=12,
            )
            if n:
                self.assertGreaterEqual(state.stretched_excess_turns * n, 0.0)
                self.assertGreaterEqual(state.plectonemic_excess_turns * n, 0.0)

    def test_natural_overtwist_at_fixed_bare_linking_creates_negative_stress(self) -> None:
        m = replace(self.m, relaxed_shift_turns=2.0 * self.ns)
        state = equilibrium(0.0, m, self.force)
        self.assertLess(state.excess_turns, 0.0)
        self.assertLess(state.torque_pnnm, 0.0)
        self.assertLess(state.plectonemic_excess_turns, 0.0)
        self.assertEqual(state.delta_lk_bare, 0.0)

    def test_both_branches_are_symmetric_about_occupied_natural_reference(self) -> None:
        m = replace(self.m, relaxed_shift_turns=8.75)
        for n in (0.3 * self.ns, 1.6 * self.ns, 1.1 * self.np):
            plus = equilibrium(m.relaxed_shift_turns + n, m, self.force)
            minus = equilibrium(m.relaxed_shift_turns - n, m, self.force)
            self.assertAlmostEqual(plus.free_energy_pnnm, minus.free_energy_pnnm, places=10)
            self.assertAlmostEqual(plus.extension_nm, minus.extension_nm, places=10)
            self.assertAlmostEqual(plus.stretched_fraction, minus.stretched_fraction, places=13)
            self.assertAlmostEqual(plus.torque_pnnm, -minus.torque_pnnm, places=12)
            self.assertAlmostEqual(
                plus.plectonemic_excess_turns, -minus.plectonemic_excess_turns, places=12,
            )

    def test_reference_translation_does_not_change_mechanical_state(self) -> None:
        m2 = replace(self.m, relaxed_shift_turns=11.5)
        for n in (0.0, 0.5 * self.ns, 1.5 * self.ns, 1.2 * self.np):
            s1 = equilibrium(n, self.m, self.force)
            s2 = equilibrium(n + 11.5, m2, self.force)
            for key in ("excess_turns", "free_energy_pnnm", "torque_pnnm", "extension_nm",
                        "stretched_fraction", "stretched_excess_turns", "plectonemic_excess_turns"):
                self.assertAlmostEqual(getattr(s1, key), getattr(s2, key), places=10)

    def test_torque_is_free_energy_derivative_in_turns_including_two_pi(self) -> None:
        m = replace(self.m, relaxed_shift_turns=4.5)
        h = 1e-4
        for n in (-1.2 * self.np, -1.5 * self.ns, -0.4 * self.ns,
                  0.0, 0.4 * self.ns, 1.5 * self.ns, 1.2 * self.np):
            center = n + m.relaxed_shift_turns
            state = equilibrium(center, m, self.force)
            plus = equilibrium(center + h, m, self.force).free_energy_pnnm
            minus = equilibrium(center - h, m, self.force).free_energy_pnnm
            self.assertAlmostEqual((plus - minus) / (4.0 * pi * h), state.torque_pnnm, delta=2e-8)

    def test_extension_is_minus_force_derivative_at_fixed_linking(self) -> None:
        m = replace(self.m, relaxed_shift_turns=3.75)
        h = 1e-6
        for n in (-1.2 * self.np, -1.5 * self.ns, -0.4 * self.ns,
                  0.0, 0.4 * self.ns, 1.5 * self.ns, 1.2 * self.np):
            delta = n + m.relaxed_shift_turns
            state = equilibrium(delta, m, self.force)
            plus = equilibrium(delta, m, self.force + h).free_energy_pnnm
            minus = equilibrium(delta, m, self.force - h).free_energy_pnnm
            self.assertAlmostEqual(-(plus - minus) / (2.0 * h), state.extension_nm, delta=2e-5)

    def test_maxwell_cross_derivative(self) -> None:
        hn, hf = 1e-4, 1e-6
        for n in (0.5 * self.ns, 1.5 * self.ns, 1.2 * self.np):
            d_tau_df = (
                equilibrium(n, self.m, self.force + hf).torque_pnnm
                - equilibrium(n, self.m, self.force - hf).torque_pnnm
            ) / (2.0 * hf)
            d_z_dn = (
                equilibrium(n + hn, self.m, self.force).extension_nm
                - equilibrium(n - hn, self.m, self.force).extension_nm
            ) / (2.0 * hn)
            self.assertAlmostEqual(d_tau_df, -d_z_dn / (2.0 * pi), delta=2e-6)

    def test_continuity_at_both_phase_boundaries(self) -> None:
        h = 1e-7
        for boundary in (-self.np, -self.ns, self.ns, self.np):
            left = equilibrium(boundary - h, self.m, self.force)
            right = equilibrium(boundary + h, self.m, self.force)
            self.assertAlmostEqual(left.free_energy_pnnm, right.free_energy_pnnm, delta=2e-5)
            self.assertAlmostEqual(left.torque_pnnm, right.torque_pnnm, delta=2e-7)
            self.assertAlmostEqual(left.extension_nm, right.extension_nm, delta=2e-4)
            self.assertAlmostEqual(left.stretched_fraction, right.stretched_fraction, delta=1e-7)

    def test_convex_energy_monotone_torque_and_bounded_extension(self) -> None:
        ns = np.linspace(-1.3 * self.np, 1.3 * self.np, 401)
        states = [equilibrium(float(n), self.m, self.force) for n in ns]
        energies = np.array([s.free_energy_pnnm for s in states])
        torques = np.array([s.torque_pnnm for s in states])
        extensions = np.array([s.extension_nm for s in states])
        self.assertGreaterEqual(np.diff(energies, n=2).min(), -1e-10)
        self.assertGreaterEqual(np.diff(torques).min(), -1e-12)
        self.assertGreaterEqual(extensions.min(), 0.0)
        self.assertLessEqual(extensions.max(), self.m.contour_nm)

    def test_torque_plateau_and_linear_postbuckling_extension(self) -> None:
        ns = np.linspace(self.ns, self.np, 9)
        states = [equilibrium(float(n), self.m, self.force) for n in ns]
        np.testing.assert_allclose([s.torque_pnnm for s in states], self.c.torque_b_pnnm, atol=1e-13)
        z = np.array([s.extension_nm for s in states])
        np.testing.assert_allclose(np.diff(z, n=2), 0.0, atol=1e-11)
        self.assertAlmostEqual(z[-1], 0.0, delta=1e-10)

    def test_extensive_scaling_at_fixed_turn_density(self) -> None:
        m = replace(self.m, relaxed_shift_turns=3.0)
        double = replace(m, bp=2.0 * m.bp, relaxed_shift_turns=6.0)
        for n in (0.3 * self.ns, 1.5 * self.ns, 1.1 * self.np):
            s1 = equilibrium(n + 3.0, m, self.force)
            s2 = equilibrium(2.0 * n + 6.0, double, self.force)
            self.assertAlmostEqual(s2.free_energy_pnnm, 2.0 * s1.free_energy_pnnm)
            self.assertAlmostEqual(s2.extension_nm, 2.0 * s1.extension_nm)
            self.assertAlmostEqual(s2.torque_pnnm, s1.torque_pnnm)
            self.assertAlmostEqual(s2.stretched_fraction, s1.stretched_fraction)

    def test_contour_shortening_preserves_basepair_linking_reference(self) -> None:
        shorter = replace(self.m, contour_ratio=0.85)
        self.assertEqual(shorter.bp, self.m.bp)
        self.assertEqual(shorter.bare_lk0, self.m.bp / 10.5)
        self.assertAlmostEqual(shorter.contour_nm, 0.85 * self.m.contour_nm)
        state = equilibrium(0.0, shorter, self.force)
        bare = equilibrium(0.0, self.m, self.force)
        self.assertAlmostEqual(state.extension_nm, 0.85 * bare.extension_nm)
        self.assertAlmostEqual(state.buckling_turns, 0.85 * bare.buckling_turns)


class TwoPhaseValidityTests(unittest.TestCase):
    def test_material_rejects_nonpositive_and_nonfinite_inputs(self) -> None:
        m = Material()
        positive_fields = (
            "bp", "rise_nm_per_bp", "bending_nm", "twist_nm",
            "plectoneme_nm", "contour_ratio", "kbt_pnnm",
        )
        for field in positive_fields:
            for value in (0.0, -1.0, float("nan"), float("inf")):
                with self.subTest(field=field, value=value), self.assertRaises(ValueError):
                    coefficients(replace(m, **{field: value}), 0.25)
        for value in (float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                equilibrium(0.0, replace(m, relaxed_shift_turns=value), 0.25)

    def test_force_and_elastic_regime_are_validated(self) -> None:
        for force in (0.0, -0.1, 0.001, float("nan"), float("inf")):
            with self.subTest(force=force), self.assertRaises(ValueError):
                coefficients(Material(), force)
        with self.assertRaises(ValueError):
            coefficients(Material(plectoneme_nm=1000.0), 0.25)
        for value in (float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                equilibrium(value, Material(), 0.25)

    def test_melting_guard_uses_stress_relative_to_material_not_bare_sign(self) -> None:
        m = Material(relaxed_shift_turns=10.0)
        with self.assertRaisesRegex(ValueError, "melting"):
            equilibrium(5.0, m, 0.5)
        mathematical = equilibrium(5.0, m, 0.5, allow_melting_extrapolation=True)
        self.assertLess(mathematical.torque_pnnm, 0.0)
        self.assertEqual(equilibrium(10.0, m, 0.5).torque_pnnm, 0.0)
        self.assertGreater(equilibrium(15.0, m, 0.5).torque_pnnm, 0.0)
        # A negative number relative to a different bare reference can still
        # be positive mechanical excess; sign alone must not trigger a guard.
        m2 = Material(relaxed_shift_turns=-10.0)
        self.assertGreater(equilibrium(-5.0, m2, 0.5).torque_pnnm, 0.0)


class GapRMaterialTests(unittest.TestCase):
    def test_concentration_response_midpoint_limits_and_numeric_stability(self) -> None:
        self.assertEqual(response_fraction(0.0), 0.0)
        self.assertEqual(response_fraction(475.0), 0.5)
        self.assertAlmostEqual(response_fraction(1e308), 1.0)
        self.assertGreaterEqual(response_fraction(1e-308), 0.0)
        samples = [response_fraction(c) for c in (0.0, 1.0, 100.0, 475.0, 1000.0, 1e308)]
        self.assertTrue(all(isfinite(h) and 0.0 <= h <= 1.0 for h in samples))
        self.assertTrue(all(b >= a for a, b in zip(samples, samples[1:])))
        for bad in (-1.0, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                response_fraction(bad)

    def test_material_midpoint_and_separable_ablations(self) -> None:
        bare = gapr_material(0.0)
        half = gapr_material(475.0, contour_loss_fraction=0.1)
        self.assertEqual(bare.bending_nm, 40.0)
        self.assertEqual(bare.twist_nm, 90.0)
        self.assertEqual(bare.relaxed_shift_turns, 0.0)
        self.assertEqual(half.bending_nm, 55.0)
        self.assertEqual(half.twist_nm, 105.0)
        self.assertAlmostEqual(half.relaxed_shift_turns, 0.0075 * half.bare_lk0)
        self.assertAlmostEqual(half.contour_ratio, 0.95)
        no_shift = gapr_material(475.0, shift_enabled=False)
        no_stiffness = gapr_material(475.0, stiffness_enabled=False)
        self.assertEqual(no_shift.relaxed_shift_turns, 0.0)
        self.assertEqual(no_shift.bending_nm, half.bending_nm)
        self.assertEqual(no_stiffness.bending_nm, bare.bending_nm)
        self.assertEqual(no_stiffness.twist_nm, bare.twist_nm)
        self.assertEqual(no_stiffness.relaxed_shift_turns, half.relaxed_shift_turns)

    def test_width_inversion_is_independently_algebraically_correct(self) -> None:
        for concentration in (0.0, 475.0, 1000.0):
            material = gapr_material(concentration)
            for width in (5.0, 8.0, 11.0):
                g, a, _ = independent_coefficients(material, 0.25)
                ws = 2.0 * pi * width / material.contour_nm
                expected = a * a * ws * ws / (
                    material.kbt_pnnm * (2.0 * g + a * ws * ws)
                )
                inferred = infer_plectoneme_stiffness(material, 0.25, width)
                self.assertAlmostEqual(inferred, expected, places=12)
                calibrated = replace(material, plectoneme_nm=inferred)
                state = equilibrium(material.relaxed_shift_turns, calibrated, 0.25)
                self.assertAlmostEqual(state.buckling_turns, width, places=11)

    def test_width_constrained_mode_is_a_calibration_not_an_extra_fit(self) -> None:
        for concentration in (0.0, 475.0, 1000.0, 1e308):
            material = gapr_material(concentration, plectoneme_mode="width_constrained")
            state = equilibrium(material.relaxed_shift_turns, material, 0.25)
            self.assertAlmostEqual(state.buckling_turns, 8.0, places=11)
            self.assertGreater(material.plectoneme_nm, 0.0)
        # A width fixed at the calibration force is not imposed at other forces.
        material = gapr_material(475.0, plectoneme_mode="width_constrained")
        other = equilibrium(material.relaxed_shift_turns, material, 0.4)
        self.assertGreater(abs(other.buckling_turns - 8.0), 0.1)

    def test_inference_and_material_options_reject_invalid_values(self) -> None:
        for width in (0.0, -1.0, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                infer_plectoneme_stiffness(Material(), 0.25, width)
        for force in (0.0, -1.0, 0.001, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                infer_plectoneme_stiffness(Material(), force, 8.0)
        for loss in (-0.1, 1.0, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                gapr_material(475.0, contour_loss_fraction=loss)
        with self.assertRaises(ValueError):
            gapr_material(475.0, plectoneme_mode="unspecified")


if __name__ == "__main__":
    unittest.main()
