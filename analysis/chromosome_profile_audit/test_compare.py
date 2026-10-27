import csv
import tempfile
import unittest
from pathlib import Path
import numpy as np
from compare import ROOT, DISTANCES, contrast, load_profiles, run

class TestProfiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = load_profiles(ROOT / 'inputs/fork_profiles.csv')

    def test_source_dimensions(self):
        self.assertEqual(len(self.rows), 10)
        self.assertEqual({int(r['time_min']) for r in self.rows}, {10,30,45,60,75})

    def test_constant_field_has_zero_contrast(self):
        row = self.rows[0].copy()
        row.update({f'd{d:03d}': -.05 for d in DISTANCES})
        self.assertAlmostEqual(contrast(row)['contrast_pp'], 0)

    def test_linear_field_independent_expected_contrast(self):
        row = self.rows[0].copy()
        row.update({f'd{d:03d}': d/10000 for d in DISTANCES})
        self.assertAlmostEqual(contrast(row)['contrast_pp'], (65-250)/100)

    def test_uniform_offset_cancels(self):
        row = self.rows[2].copy(); original=contrast(row)
        row.update({f'd{d:03d}': row[f'd{d:03d}'] + .2 for d in DISTANCES})
        self.assertAlmostEqual(contrast(row)['contrast_pp'], original['contrast_pp'])

    def test_75_minutes_excluded_not_truncated(self):
        late = [contrast(r) for r in self.rows if r['time_min']==75]
        self.assertEqual(len(late), 2)
        self.assertTrue(all(r['contrast_pp'] is None for r in late))

    def test_non_grid_shift_rejected(self):
        with self.assertRaises(ValueError): contrast(self.rows[0], 1)

    def test_incomplete_band_rejected(self):
        with self.assertRaises(ValueError): contrast(self.rows[0], 120)

    def test_straddling_band_rejected(self):
        with self.assertRaises(ValueError): contrast(self.rows[0], near=(10,100))

    def test_results_from_independent_slice_means(self):
        row=self.rows[2]
        near=np.mean([row[f'd{d:03d}'] for d in range(30,101,10)])
        far=np.mean([row[f'd{d:03d}'] for d in range(200,301,10)])
        self.assertAlmostEqual(contrast(row)['contrast_pp'], 100*(near-far))

    def test_executed_summary(self):
        with tempfile.TemporaryDirectory() as d:
            s=run(ROOT/'inputs/fork_profiles.csv',Path(d))
        self.assertEqual(s['nominal_near_more_compressed'], 6)
        self.assertEqual(s['registration_cases_with_negative_contrast'],30)
        self.assertEqual(len(s['excluded_nominal_profiles']),2)

if __name__=='__main__': unittest.main()
