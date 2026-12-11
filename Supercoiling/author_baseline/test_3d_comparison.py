"""Small numerical tests for the independent 3D observation operator."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

spec = importlib.util.spec_from_file_location("analyze_3d_comparison", Path(__file__).with_name("analyze_3d_comparison.py"))
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class ObservationTests(unittest.TestCase):
    def test_exact_circle_chords_and_rigid_motion(self):
        n, radius = 1620, 3.7
        theta = np.arange(n)*2*np.pi/n
        p = np.column_stack([radius*np.cos(theta), radius*np.sin(theta), np.zeros(n)])
        q = p[:,[2,0,1]] + np.array([17., -8., 3.])
        for separation in [20,40,80]:
            expected = 2*radius*np.sin(np.pi*(separation/2.5)/n)*50
            np.testing.assert_allclose(module.distances_by_center(p,separation), expected, rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(module.distances_by_center(q,separation), expected, rtol=1e-12, atol=1e-12)

    def test_ensemble_is_mean_norm_not_norm_mean_or_rms(self):
        rng = np.random.default_rng(712)
        p = rng.normal(size=(4,40,3))
        actual = module.distances_by_center(p,20).mean(axis=0)
        manual = np.array([np.mean([np.linalg.norm(x[(i+4)%40]-x[(i-4)%40])*50 for x in p]) for i in range(40)])
        np.testing.assert_allclose(actual,manual,rtol=1e-14)
        self.assertFalse(np.allclose(actual,module.distances_by_center(p.mean(axis=0),20)))
        self.assertFalse(np.allclose(actual,np.sqrt((module.distances_by_center(p,20)**2).mean(axis=0))))

    def test_saved_schedule_edge_count(self):
        np.testing.assert_allclose(module.expected_schedule(62,10),(2+np.arange(0,60,10))/60)
        self.assertEqual(len(module.expected_schedule(63,10)),7)
        self.assertEqual(len(module.expected_schedule(3,10)),1)

    def test_reject_invalid_geometric_request(self):
        for separation in [0,21,400]:
            with self.assertRaises(ValueError):
                module.distances_by_center(np.zeros((40,3)),separation)
        with self.assertRaises(ValueError):
            module.distances_by_center(np.full((40,3),np.nan),20)

    def test_archive_corruption_and_metadata_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            z = root/"frames.npz"
            np.savez_compressed(z, positions=np.zeros((1,3240,3)),
                nominal_time_min=np.array([2/60]), source_lookup_time_min=np.array([.02]),
                forks=np.array([[1,1618]]), md_time_ps=np.array([1.]),
                energy_kbt_per_particle=np.array([[1.,1.5]]))
            receipt = dict(status="completed_test_fixture", source_commit=module.SOURCE_PIN,
                condition="generation_01",lineage=1,seed=9,steps_per_sample=20,
                monomers_per_copy=1620,kb_per_monomer=2.5,monomer_size_nm=50,
                input_frames=3,save_every=5)
            (root/"run_receipt.json").write_text(json.dumps(receipt))
            row = dict(condition="generation_01",lineage=1,seed=9,steps_per_sample=20,
                receipt="run_receipt.json",npz="frames.npz",npz_sha256=module.digest(z))
            campaign = dict(runs=[row])
            (root/"receipt.json").write_text(json.dumps(campaign))
            self.assertEqual(len(module.load_campaign(root)[1]),1)
            row["lineage"] = 2
            (root/"receipt.json").write_text(json.dumps(campaign))
            with self.assertRaisesRegex(ValueError,"metadata mismatch"):
                module.load_campaign(root)
            row["lineage"] = 1
            (root/"receipt.json").write_text(json.dumps(campaign))
            z.write_bytes(z.read_bytes()+b"corrupt")
            with self.assertRaisesRegex(ValueError,"digest"):
                module.load_campaign(root)


if __name__ == "__main__":
    unittest.main()
