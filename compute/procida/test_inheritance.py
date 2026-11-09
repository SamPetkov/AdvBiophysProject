"""Boundary and source-fidelity checks for inheritance instrumentation."""
import unittest
import numpy as np
from run_inheritance import preceding_index, source_tools, validate_arrays
from analyze_inheritance import check_selection, frame_metrics


class InheritanceChecks(unittest.TestCase):
    def test_strict_predecessor_and_first_frame_fallback(self):
        ts = np.array([.02, .04, .07])
        self.assertEqual([preceding_index(ts, t) for t in [0, .02, .04, .05, 80]],
                         [0, 0, 0, 1, 2])

    def test_exact_author_picker_majority_copy_and_padding(self):
        _, picker, _ = source_tools()
        left = np.array([1, 2, 13, -1, -1, -1])
        right = np.array([4, 5, 16, -1, -1, -1])
        a, b = picker(left, right, 3, 10)
        np.testing.assert_array_equal(a, [1, 2, -1])
        np.testing.assert_array_equal(b, [4, 5, -1])
        shift = np.array([10, 10, -10, 0, 0, 0])
        a, b = picker(left+shift, right+shift, 3, 10)
        np.testing.assert_array_equal(a, [1, 2, -1])
        np.testing.assert_array_equal(b, [4, 5, -1])

    def test_source_parameters(self):
        helper, _, _ = source_tools()
        p = helper.parameters(1620, 40, 340, 80, 1)
        self.assertEqual(p['N_SNAPSHOTS'], 4800)
        self.assertEqual(p['R_EXTEND'], 7.2)
        self.assertEqual(p['ACTIVATION_TIMES'][39], 85)

    def test_invalid_mask_and_cross_copy_are_rejected(self):
        left = np.zeros((4800, 80), dtype=np.int64)
        right = left.copy()
        forks = np.tile([1619, 0], (4800, 1))
        ts = np.arange(1, 4801) / 60
        validate_arrays(left, right, forks, ts)
        right[0, 0] = -1
        with self.assertRaisesRegex(ValueError, 'Unpaired'):
            validate_arrays(left, right, forks, ts)
        right[0, 0] = 1620
        with self.assertRaisesRegex(ValueError, 'same copy'):
            validate_arrays(left, right, forks, ts)

    def test_physical_readout_wraps_origin_and_projects_copy(self):
        metrics, sep, heads = frame_metrics(np.array([1610, 1620, -1]), np.array([10, 1624, -1]))
        self.assertEqual(metrics['mean_separation_kb'], 30)  # 50 kb across origin, 10 kb on copy 2
        self.assertEqual(metrics['origin_head_fraction'], 1)
        self.assertEqual(metrics['bound_pairs'], 2)
        self.assertEqual(sep.sum(), 1)
        self.assertEqual(heads.sum(), 1)

    def test_forged_inheritance_and_wrong_majority_are_rejected(self):
        a = np.r_[np.arange(41), 1620+np.arange(39)]
        b = a+1
        check_selection(a,b,np.arange(40),np.arange(1,41))
        with self.assertRaisesRegex(ValueError, 'majority-copy'):
            check_selection(a,b,np.r_[np.arange(39),90],np.r_[np.arange(1,40),91])
        with self.assertRaisesRegex(ValueError, 'majority-copy'):
            check_selection(a,b,np.r_[np.arange(39),-1],np.r_[np.arange(1,40),-1])


if __name__ == '__main__':
    unittest.main()
