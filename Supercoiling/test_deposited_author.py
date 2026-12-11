"""Regression on an exact slice of real deposited SMC/fork output."""

import json
from pathlib import Path
import unittest

import numpy as np

from author_adapter import convert_arrays
from run_deposited_head_control import run


class DepositedAuthorTests(unittest.TestCase):
    def setUp(self):
        root=Path(__file__).resolve().parent
        self.f=json.loads((root/"author_baseline/results/zenodo_adapter_fixture.json").read_text())
        self.a=[np.asarray(self.f["arrays"][k]) for k in ("ts","l_sites","r_sites","forks")]

    def test_authentic_slice_converts_with_checked_units_and_origin(self):
        p=convert_arrays(*self.a,**self.f["adapter_options"])
        self.assertAlmostEqual(p.time_min[0],0.)
        self.assertEqual(float(p.head_kb.min()),45.)
        self.assertEqual(float(p.head_kb.max()),65.)
        self.assertEqual(self.f["binding_episode_identity"],"unknown_not_emitted_by_upstream")

    def test_source_has_no_zero_time_frame(self):
        opts=dict(self.f["adapter_options"],time_zero_min=0.)
        with self.assertRaisesRegex(ValueError,"does not span"):
            convert_arrays(*self.a,**opts)

    def test_fractional_bead_indices_rejected(self):
        a=[x.astype(float).copy() for x in self.a]
        a[2][0,0]+=.5
        with self.assertRaisesRegex(ValueError,"integers"):
            convert_arrays(*a,**self.f["adapter_options"])

    def test_deposited_head_drives_pilot_with_conservative_ledger(self):
        result=run()
        self.assertLess(result["max_ledger_error_turns"],1e-10)
        self.assertEqual(len(result["time_min"]),11)
        self.assertEqual(result["source_slot"],2)


if __name__ == "__main__":
    unittest.main()
