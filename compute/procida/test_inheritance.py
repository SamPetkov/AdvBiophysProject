"""Boundary and source-fidelity checks for inheritance instrumentation."""
import unittest
import numpy as np
from run_inheritance import preceding_index, source_tools, validate_arrays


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


if __name__ == '__main__':
    unittest.main()
