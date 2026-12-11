"""Synthetic integrity fixtures for disjoint, nonduplicating analysis merges."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import unittest
import numpy as np

from analyze_sampling_campaign import IntegrityError, analyze_verified, verify_campaign
from combine_sampling_campaigns import KERNEL_FILES, merge_campaigns
from test_campaign_analysis import fixture, write_json


def prepared_fixture(root):
    full, source, receipt = fixture(root)
    receipt["parameters"].update(radius=.0015, angle_scale=1., max_depth=6, workers=4, max_seconds=600.)
    for name in KERNEL_FILES:
        (source / name).write_text("# Synthetic frozen-kernel identity fixture only: " + name + "\n")
        receipt["source_sha256"][name] = hashlib.sha256((source / name).read_bytes()).hexdigest()
    shutil.copytree(source, full / "source_snapshot")
    write_json(full / "receipt.json", receipt)
    return full, receipt


def subset(full, receipt, destination, vertices, conditions, workers=1):
    destination.mkdir()
    record = deepcopy(receipt)
    record["vertices"], record["conditions"] = vertices, conditions
    record["parameters"]["workers"] = workers
    record["runs"] = [r for r in record["runs"] if r["vertices"] in vertices and r["condition"] in conditions]
    for row in record["runs"]:
        name = f"n{row['vertices']}_{row['condition']}_chain{row['chain']}"
        shutil.copytree(full / name, destination / name)
    shutil.copytree(full / "source_snapshot", destination / "source_snapshot")
    write_json(destination / "receipt.json", record)
    return destination, record


def three_parts(root):
    full, receipt = prepared_fixture(root)
    first, _ = subset(full, receipt, root / "n16_all", [16], receipt["conditions"], workers=4)
    second, _ = subset(full, receipt, root / "n32_baseline", [32], ["baseline"], workers=2)
    third, _ = subset(full, receipt, root / "n32_twist", [32], ["preferred_twist"], workers=1)
    return full, [first, second, third]


class CombineCampaigns(unittest.TestCase):
    def test_unequal_group_budget_requires_explicit_opt_in_without_truncation(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp); _,parts=three_parts(root)
            short=parts[2]; record=json.loads((short/'receipt.json').read_text())
            record['parameters']['production']=3000
            for row in record['runs']:
                directory=short/f"n{row['vertices']}_{row['condition']}_chain{row['chain']}"
                with np.load(directory/'chain.npz') as f: arrays={k:f[k] for k in f.files}
                arrays['draws']=arrays['draws'][:300];arrays['steps']=arrays['steps'][:300]
                arrays['frames']=arrays['frames'][:30];arrays['frame_steps']=arrays['frame_steps'][:30]
                np.savez_compressed(directory/'chain.npz',**arrays)
                row.update(production_completed=3000,retained_draws=300,
                           npz_sha256=hashlib.sha256((directory/'chain.npz').read_bytes()).hexdigest())
                write_json(directory/'receipt.json',row)
            write_json(short/'receipt.json',record)
            with self.assertRaisesRegex(IntegrityError,'Conflicting frozen sampling parameters'):
                merge_campaigns(parts)
            virtual,cases,_,_=merge_campaigns(parts,allow_unequal_production=True)
            self.assertIsNone(virtual['parameters']['production'])
            self.assertEqual({r['proposals_per_chain'] for r in virtual['production_budgets']},{3000,4000})
            self.assertEqual(len(cases[(16,'baseline',0)]['arrays']['draws']),400)
            self.assertEqual(len(cases[(32,'preferred_twist',0)]['arrays']['draws']),300)

    def test_unequal_budget_opt_in_does_not_allow_other_control_changes(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);_,parts=three_parts(root)
            path=parts[2]/'receipt.json';record=json.loads(path.read_text())
            record['parameters']['angle_scale']=.5;write_json(path,record)
            with self.assertRaisesRegex(IntegrityError,'Conflicting frozen sampling parameters'):
                merge_campaigns(parts,allow_unequal_production=True)

    def test_disjoint_merge_matches_equivalent_full_campaign(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp); full, parts = three_parts(root)
            reference = analyze_verified(*verify_campaign(full, full / "source_snapshot"))
            virtual, cases, provenance, verified = merge_campaigns(parts, output_path=root / "analysis")
            merged = analyze_verified(virtual, cases, [], verified)
            for name in ["groups", "baseline_comparisons", "mesh_comparisons", "all_groups_eligible", "all_scalar_diagnostics_pass"]:
                self.assertEqual(merged[name], reference[name])
            self.assertEqual(len(cases), 16)
            self.assertEqual(len(provenance), 3)
            self.assertEqual(provenance[0]["relative_directory_from_output"], "../n16_all")
            self.assertTrue(all(row["absolute_path"] and row["relative_path_from_output"] for row in verified))
            self.assertFalse((root / "analysis").exists())
            json.dumps(merged, allow_nan=False)

    def test_overlap_is_rejected_even_with_identical_bytes(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp); full, parts = three_parts(root)
            with self.assertRaisesRegex(IntegrityError, "Overlapping run identity"):
                merge_campaigns([full, parts[0]])

    def test_conflicting_condition_material_is_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp); _, parts = three_parts(root)
            path = parts[2] / "receipt.json"; receipt = json.loads(path.read_text())
            for row in receipt["runs"]:
                row["material"]["A"] = .3
                child = parts[2] / f"n{row['vertices']}_{row['condition']}_chain{row['chain']}" / "receipt.json"
                write_json(child, row)
            write_json(path, receipt)
            with self.assertRaisesRegex(IntegrityError, "Conflicting material settings"):
                merge_campaigns(parts)

    def test_conflicting_frozen_control_is_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp); _, parts = three_parts(root)
            path = parts[2] / "receipt.json"; receipt = json.loads(path.read_text())
            receipt["parameters"]["angle_scale"] = .5; write_json(path, receipt)
            with self.assertRaisesRegex(IntegrityError, "Conflicting frozen sampling parameters"):
                merge_campaigns(parts)

    def test_rehashed_changed_kernel_is_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp); _, parts = three_parts(root)
            path = parts[2] / "source_snapshot" / KERNEL_FILES[0]
            path.write_text("# Deliberately different synthetic kernel fixture\n")
            receipt_path = parts[2] / "receipt.json"; receipt = json.loads(receipt_path.read_text())
            receipt["source_sha256"][KERNEL_FILES[0]] = hashlib.sha256(path.read_bytes()).hexdigest()
            write_json(receipt_path, receipt)
            with self.assertRaisesRegex(IntegrityError, "Conflicting original sampler"):
                merge_campaigns(parts)

    def test_nonrectangular_union_is_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp); _, parts = three_parts(root)
            with self.assertRaisesRegex(IntegrityError, "not a rectangular"):
                merge_campaigns(parts[:2])

    def test_incomplete_input_is_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp); _, parts = three_parts(root)
            path = parts[2] / "receipt.json"; receipt = json.loads(path.read_text())
            receipt["all_completed"] = False; write_json(path, receipt)
            with self.assertRaisesRegex(IntegrityError, "incomplete or invalid"):
                merge_campaigns(parts)

    def test_extension_parent_receipt_is_authenticated(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp); full, parts = three_parts(root)
            content = (full / "receipt.json").read_bytes()
            parent = parts[0] / "parent_receipt.json"; parent.write_bytes(content)
            digest = hashlib.sha256(content).hexdigest()
            path = parts[0] / "receipt.json"; receipt = json.loads(path.read_text())
            receipt["extension"] = dict(parent_receipt_snapshot="parent_receipt.json", parent_receipt_sha256=digest)
            for row in receipt["runs"]:
                row["extension_parent_campaign_receipt_sha256"] = digest
                child = parts[0] / f"n{row['vertices']}_{row['condition']}_chain{row['chain']}" / "receipt.json"
                write_json(child, row)
            write_json(path, receipt)
            _, _, _, verified = merge_campaigns(parts)
            self.assertTrue(any(entry["original_path"] == "parent_receipt.json" for entry in verified))
            parent.write_bytes(content + b" ")
            with self.assertRaisesRegex(IntegrityError, "Parent receipt SHA-256 mismatch"):
                merge_campaigns(parts)


if __name__ == "__main__":
    unittest.main()
