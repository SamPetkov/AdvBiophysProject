"""Checks on exact source provenance, parameters, and retained authentic slices."""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("author_baseline_run", ROOT / "run.py")
run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run)


class BaselineTests(unittest.TestCase):
    def test_upstream_files_match_git_objects(self):
        verified = run.verify_source()
        self.assertEqual(len(verified), 11)
        self.assertIn('forces.py', {entry['path'] for entry in verified})

    def test_original_rates(self):
        p = run.parameters(1620, 40, 340., 80., 1.)
        self.assertEqual(p["L"], 1620)
        self.assertEqual(p["N"], 40)
        self.assertEqual(p["N_SNAPSHOTS"], 4800)
        self.assertAlmostEqual(p["R_EXTEND"], 7.2)
        self.assertAlmostEqual(p["R_FORK"], 1620 / 170)
        self.assertAlmostEqual(p["R_BYPASS"], 1 / (7 / 60 + 1 / 7.2))
        self.assertAlmostEqual(p["R_OFF"][0], .03)
        self.assertAlmostEqual(p["R_OFF"][780], 3.)
        self.assertEqual(p["R_ON"][0], 1620)
        self.assertEqual(p["R_ON"][780], 0.)

    def test_exact_receipt_roundtrip(self):
        for relative in ("results/source_run_receipt.json", "results/driver_default/source_run_receipt.json"):
            receipt = json.loads((ROOT / relative).read_text())
            params = receipt["parameters"]
            expected = run.parameters(params["L"], params["N"], params["BURNIN_TIME"], params["T_MAX"], 1.)
            for key, target in expected.items():
                restored = run.decode_parameter(params[key])
                if isinstance(target, np.ndarray):
                    np.testing.assert_array_equal(restored, target)
                else:
                    self.assertEqual(restored, target.decode() if isinstance(target, bytes) else target)

    def test_zenodo_acquisition_boundary(self):
        receipt = json.loads((ROOT / "results/zenodo_acquisition.json").read_text())
        self.assertFalse(receipt["published_archive_md5_verified"])
        self.assertEqual(receipt["retrieved_prefix_size_bytes"], 10 * 1024**2)
        self.assertEqual(receipt["extracted_member"]["size_bytes"], 6263296)
        self.assertEqual(receipt["extracted_member"]["sha256"],
                         "e96a5797c03cef89f1fe623198d06c6b99beb524e13501efa73c8d25d77b5555")

    def test_retained_fixture_hashes_and_identity_scope(self):
        for report_path in ("results/zenodo_audit.json", "results/source_run_audit.json",
                            "results/driver_default/source_default_audit.json"):
            audit_path = ROOT / report_path
            audit = json.loads(audit_path.read_text())
            fixture_path = audit_path.parent / audit["fixture"]["filename"]
            self.assertEqual(hashlib.sha256(fixture_path.read_bytes()).hexdigest(), audit["fixture"]["sha256"])
            fixture = json.loads(fixture_path.read_text())
            self.assertEqual(fixture["binding_episode_identity"], "unknown_not_emitted_by_upstream")
            self.assertEqual(fixture["continuity_claim"], "observed_positions_only")
            self.assertEqual(np.asarray(fixture["arrays"]["l_sites"]).shape, (60, 1))
            self.assertTrue(np.all(np.diff(fixture["arrays"]["ts"]) > 0))


if __name__ == "__main__":
    unittest.main()
