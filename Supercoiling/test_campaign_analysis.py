"""Corruption, regular-grid and incomplete-campaign rejection controls.

All fixtures are explicitly synthetic statistics/receipt fixtures, not rod
trajectories or scientific results. They live only in temporary directories.
"""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from analyze_sampling_campaign import (FIELDS, GEOMETRY_FIELDS, IntegrityError,
                                       verify_campaign, analyze_verified)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n")


def fixture(root):
    source = root / "source"; source.mkdir()
    (source / "synthetic.py").write_text("# synthetic receipt fixture only\n")
    campaign = root / "campaign"; campaign.mkdir()
    args = dict(chains=4, stride=10, chunk=100, prepare=100, warmup=200, production=4000)
    receipt = dict(source_sha256={"synthetic.py": hashlib.sha256((source / "synthetic.py").read_bytes()).hexdigest()},
                   parameters=args, vertices=[16, 32], conditions=["baseline", "preferred_twist"],
                   runs=[], all_completed=True, all_invariants_passed=True)
    for n in receipt["vertices"]:
        for condition_index, condition in enumerate(receipt["conditions"]):
            for chain in range(4):
                directory = campaign / f"n{n}_{condition}_chain{chain}"; directory.mkdir()
                seed = n * 10000 + condition_index * 100 + chain
                rng = np.random.default_rng(seed)
                draws = rng.normal(size=(400, len(FIELDS)))
                angles = np.arange(n) * 2 * np.pi / n
                points = np.column_stack((np.cos(angles), np.sin(angles), np.zeros(n)))
                points /= np.linalg.norm(np.roll(points, -1, axis=0) - points, axis=1).sum()
                arrays = dict(draws=draws, steps=np.arange(10, 4001, 10, dtype=np.int64),
                              warmup=rng.normal(size=(20, len(FIELDS))), warmup_steps=np.arange(10, 201, 10, dtype=np.int64),
                              circle=points, dispersed=points, postwarm=points, final=points,
                              frames=np.repeat(points[None], 40, axis=0), frame_steps=np.arange(100, 4001, 100, dtype=np.int64))
                np.savez_compressed(directory / "chain.npz", **arrays)
                child = dict(vertices=n, condition=condition, chain=chain,
                             material=dict(A=.1, C=.2, actual_link=2, natural_shift=float(2 * condition_index)),
                             initial_seed=n * 10 + chain, production_seed=seed,
                             initial_preparation_load=[-2., 0., 2., 4.][chain], fields=FIELDS,
                             prepare_completed=100, warmup_completed=200, production_completed=4000,
                             retained_draws=400, production_counters=[2000, 400],
                             geometry=dict(final_reference_writhe=0.), invariant_pass=True, completed=True,
                             npz_sha256=hashlib.sha256((directory / "chain.npz").read_bytes()).hexdigest())
                write_json(directory / "receipt.json", child)
                receipt["runs"].append(child)
    write_json(campaign / "receipt.json", receipt)
    return campaign, source, receipt


def rewrite_arrays(campaign, receipt, index, mutate):
    child = receipt["runs"][index]
    directory = campaign / f"n{child['vertices']}_{child['condition']}_chain{child['chain']}"
    with np.load(directory / "chain.npz", allow_pickle=False) as archive:
        arrays = {k: archive[k].copy() for k in archive.files}
    mutate(arrays)
    np.savez_compressed(directory / "chain.npz", **arrays)
    child["npz_sha256"] = hashlib.sha256((directory / "chain.npz").read_bytes()).hexdigest()
    write_json(directory / "receipt.json", child)
    write_json(campaign / "receipt.json", receipt)


class CampaignAnalysis(unittest.TestCase):
    def test_valid_authentication_and_geometry_only_mesh_contrasts(self):
        with tempfile.TemporaryDirectory() as temp:
            campaign, source, _ = fixture(Path(temp))
            loaded = verify_campaign(campaign, source)
            report = analyze_verified(*loaded)
            self.assertTrue(report["all_groups_eligible"])
            self.assertEqual(len(report["groups"]), 4)
            self.assertEqual(len(report["input_verification"]["verified_files"]), 34)
            self.assertEqual({x["observable"] for x in report["mesh_comparisons"]}, set(GEOMETRY_FIELDS))
            self.assertEqual(len(report["baseline_comparisons"]), 10)
            self.assertTrue(all(len(g["observables"]["writhe"]["chain_means"]) == 4 for g in report["groups"]))
            json.dumps(report, allow_nan=False)

    def test_npz_corruption_rejected_before_statistics(self):
        with tempfile.TemporaryDirectory() as temp:
            campaign, source, _ = fixture(Path(temp))
            path = campaign / "n16_baseline_chain0" / "chain.npz"
            path.write_bytes(path.read_bytes() + b"CORRUPTED")
            with self.assertRaisesRegex(IntegrityError, "SHA-256 mismatch"):
                verify_campaign(campaign, source)

    def test_source_version_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            campaign, source, _ = fixture(Path(temp))
            (source / "synthetic.py").write_text("# altered source\n")
            with self.assertRaisesRegex(IntegrityError, "SHA-256 mismatch"):
                verify_campaign(campaign, source)

    def test_rehashed_irregular_steps_still_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            campaign, source, receipt = fixture(Path(temp))
            rewrite_arrays(campaign, receipt, 0, lambda arrays: arrays["steps"].__setitem__(8, 89))
            with self.assertRaisesRegex(IntegrityError, "exact declared regular grid"):
                verify_campaign(campaign, source)

    def test_missing_chain_is_not_truncated_or_imputed(self):
        with tempfile.TemporaryDirectory() as temp:
            campaign, source, receipt = fixture(Path(temp))
            receipt["runs"].pop(0); receipt["all_completed"] = False
            write_json(campaign / "receipt.json", receipt)
            report = analyze_verified(*verify_campaign(campaign, source))
            group = next(g for g in report["groups"] if g["vertices"] == 16 and g["condition"] == "baseline")
            self.assertFalse(group["eligible"])
            self.assertEqual(group["observables"], {})
            self.assertFalse(report["all_groups_eligible"])
            comparisons = [r for r in report["baseline_comparisons"] if r["vertices"] == 16]
            self.assertTrue(all(not r["available"] and r["difference"] is None for r in comparisons))

    def test_duplicate_seed_does_not_count_as_independent_chain(self):
        with tempfile.TemporaryDirectory() as temp:
            campaign, source, receipt = fixture(Path(temp))
            receipt["runs"][1]["production_seed"] = receipt["runs"][0]["production_seed"]
            write_json(campaign / "n16_baseline_chain1" / "receipt.json", receipt["runs"][1])
            write_json(campaign / "receipt.json", receipt)
            report = analyze_verified(*verify_campaign(campaign, source))
            group = report["groups"][0]
            self.assertFalse(group["eligible"])
            self.assertTrue(any("independence" in reason for reason in group["reasons"]))

    def test_live_receipt_is_not_finalized(self):
        with tempfile.TemporaryDirectory() as temp:
            campaign, source, receipt = fixture(Path(temp))
            del receipt["all_completed"]
            write_json(campaign / "receipt.json", receipt)
            report = analyze_verified(*verify_campaign(campaign, source))
            self.assertFalse(report["campaign_finalized"])
            self.assertTrue(all(not g["eligible"] and not g["observables"] for g in report["groups"]))

    def test_energy_failure_blocks_chord_contrast_even_when_chord_passes(self):
        with tempfile.TemporaryDirectory() as temp:
            campaign, source, receipt = fixture(Path(temp))
            def displace_energy(arrays):
                arrays["draws"][:, FIELDS.index("energy_kbt")] += 100.
            rewrite_arrays(campaign, receipt, 0, displace_energy)
            report = analyze_verified(*verify_campaign(campaign, source))
            group = next(g for g in report["groups"] if g["vertices"] == 16 and g["condition"] == "baseline")
            self.assertTrue(group["observables"]["mean_chord_quarter"]["diagnostic_pass"])
            self.assertFalse(group["observables"]["energy_kbt"]["diagnostic_pass"])
            self.assertFalse(group["all_scalar_diagnostics_pass"])
            contrast = next(r for r in report["baseline_comparisons"] if r["vertices"] == 16 and r["observable"] == "mean_chord_quarter")
            self.assertTrue(contrast["selected_scalar_diagnostics_pass"])
            self.assertIsNotNone(contrast["combined_mcse"])
            self.assertFalse(contrast["eligible_for_mc_interpretation"])
            self.assertIsNone(contrast["interval_two_mcse"])
            self.assertIsNone(contrast["standardized_difference"])
            self.assertTrue(any("other tracked observable" in reason for reason in contrast["interpretation_blockers"]))
            mesh = next(r for r in report["mesh_comparisons"] if r["condition"] == "baseline" and r["observable"] == "mean_chord_quarter")
            self.assertTrue(mesh["selected_scalar_diagnostics_pass"])
            self.assertFalse(mesh["eligible_for_mc_interpretation"])
            self.assertIsNone(mesh["interval_two_mcse"])


if __name__ == "__main__":
    unittest.main()
