"""Synthetic format tests; do not claim to have acquired author HDF5."""
import unittest
import numpy as np

from author_adapter import convert_arrays
from model import HeadPath, Parameters, simulate


class AdapterTests(unittest.TestCase):
    def setUp(self):
        self.times=np.arange(5,dtype=float)
        self.forks=np.column_stack((20+self.times,100-self.times))
        self.left=np.column_stack((30+2*self.times,60+self.times)).astype(int)
        self.right=self.left+3

    def convert(self,**kw):
        return convert_arrays(self.times,self.left,self.right,self.forks,
                              smc_index=0,leg="left",fork_side="left",
                              n_parent_beads=120,genome_kb=120,
                              duration_min=4.,**kw)

    def test_known_fork_relative_positions(self):
        path=self.convert()
        np.testing.assert_array_equal(path.head_kb,[10,11,12,13,14])
        self.assertAlmostEqual(path.at(1.5),11.5)

    def test_right_fork_alignment_is_reverse(self):
        path=convert_arrays(self.times,self.left,self.right,self.forks,
                            smc_index=0,leg="right",fork_side="right",
                            n_parent_beads=120,genome_kb=120,duration_min=4.)
        np.testing.assert_array_equal(path.head_kb,[67,64,61,58,55])

    def test_missing_or_daughter_site_is_rejected(self):
        self.left[2,0]=-1
        with self.assertRaisesRegex(ValueError,"Unbound"):
            self.convert()
        self.left[2,0]=125
        with self.assertRaisesRegex(ValueError,"daughter"):
            self.convert()

    def test_reject_missing_time_coverage_and_unphysical_jump(self):
        with self.assertRaisesRegex(ValueError,"span"):
            self.convert(time_zero_min=1.)
        with self.assertRaisesRegex(ValueError,"jump"):
            self.convert(max_step_speed_kb_min=.5)

    def test_external_path_reproduces_same_linear_head(self):
        p=Parameters(duration_min=4.,sample_every_min=.5)
        path=HeadPath(np.array([0.,4.]),np.array([24.,28.]))
        reference=simulate(p)
        substituted=simulate(p,head_path=path)
        np.testing.assert_allclose(substituted.sigma,reference.sigma,atol=1e-14)
        np.testing.assert_allclose(substituted.smc_head_kb,reference.smc_head_kb,atol=1e-14)

    def test_invalid_head_path_stops_before_simulation(self):
        p=Parameters(duration_min=4.,sample_every_min=.5)
        with self.assertRaisesRegex(ValueError,"interior"):
            simulate(p,head_path=HeadPath(np.array([0.,4.]),np.array([2.,28.])))
        with self.assertRaisesRegex(ValueError,"smc_enabled"):
            simulate(p.with_changes(smc_enabled=False),
                     head_path=HeadPath(np.array([0.,4.]),np.array([24.,28.])))


if __name__=="__main__":
    unittest.main()
