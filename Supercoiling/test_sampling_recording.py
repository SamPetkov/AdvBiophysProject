"""The original wrapper must record rejection holds on its exact schedule."""
import time
import unittest
import numpy as np
from run_closed_domain import sample


class Recording(unittest.TestCase):
    def test_scheduled_draws_include_null_proposals(self):
        # Small n deliberately makes null adjacent-endpoint choices frequent.
        for seed in [17, 37]:
            result = sample(16, 2, seed, 400, time.perf_counter() + 30., .25)
            self.assertEqual([r["step"] for r in result["rows"]], list(range(0, 401, 50)))
            self.assertTrue(np.isfinite([r["energy_kbt"] for r in result["rows"]]).all())


if __name__ == "__main__":
    unittest.main()
