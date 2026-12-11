"""Fixed-protocol mesh controls, without treating bead springs as continuum."""
import unittest
from refinement import study


class RefinementTests(unittest.TestCase):
    def test_refines_and_closed_turn_ledgers(self):
        result=study()
        self.assertEqual(set(result["cases"]),{"transparent_no_smc","smc_push"})
        for case in result["cases"].values():
            self.assertLess(case["max_abs_ledger_error_turns"],1e-8)
            self.assertLess(case["L2_sigma_160_vs_320"],case["L2_sigma_80_vs_160"])
        self.assertGreater(result["cases"]["smc_push"]["L2_sigma_160_vs_320"],
                           result["cases"]["transparent_no_smc"]["L2_sigma_160_vs_320"])


if __name__=="__main__":
    unittest.main()
