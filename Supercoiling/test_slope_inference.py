"""Turn/radian normalization regression for the data-ready inverse module."""

import unittest

from two_phase import equilibrium, gapr_material, infer_plectoneme_from_slope


class SlopeInferenceTests(unittest.TestCase):
    def test_finite_difference_forward_slope_recovers_P(self):
        for concentration in (0,400,1400):
            for force in (.25,.4,.7):
                m=gapr_material(concentration)
                s=equilibrium(m.relaxed_shift_turns,m,force)
                onset=equilibrium(m.relaxed_shift_turns+s.buckling_turns,m,force)
                n=m.relaxed_shift_turns+.5*(s.buckling_turns+s.full_plectoneme_turns)
                dx=1e-3
                slope=(equilibrium(n+dx,m,force).extension_nm-
                       equilibrium(n-dx,m,force).extension_nm)/(2*dx)
                P=infer_plectoneme_from_slope(m,force,slope,onset.extension_nm)
                self.assertAlmostEqual(P,m.plectoneme_nm,places=8)

    def test_invalid_measurement_inputs_rejected(self):
        m=gapr_material(0)
        for slope,z in ((0,1000),(-10,0),(float("nan"),1000),(-10,float("inf"))):
            with self.assertRaises(ValueError):
                infer_plectoneme_from_slope(m,.25,slope,z)


if __name__ == "__main__":
    unittest.main()
