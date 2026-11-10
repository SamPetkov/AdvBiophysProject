"""Recovery preserves completed data and rejects a rehashed altered prefix."""
from pathlib import Path
import tempfile
import time
import unittest

import numba
import numpy as np

from analyze_sampling_campaign import IntegrityError, verify_campaign
from extend_sampling_campaign import prepare_extension, extend_case, write_json, sha256
from recover_completed_sampling_subset import recover
from run_sampling_campaign import ROOT, run_case


class RecoveryChecks(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.base = Path(self.temporary.name)
        self.parent = self.base / "parent"
        self.parent.mkdir()
        args = dict(prepare=0, warmup=0, production=40, chunk=20, stride=5,
                    radius=.0015, angle_scale=1., max_depth=6, chains=4,
                    workers=1, max_seconds=60.)
        rows = []
        for condition in ("baseline", "preferred_twist"):
            for chain in range(4):
                rows.append(run_case(dict(vertices=16, condition=condition, chain=chain,
                    args=args, output=str(self.parent / f"n16_{condition}_chain{chain}"),
                    deadline=time.monotonic() + 60)))
        sources = {name: sha256(ROOT / name) for name in
                   ("fast_closed_domain.py", "closed_domain.py", "run_sampling_campaign.py")}
        record = dict(parameters=args, vertices=[16], conditions=["baseline", "preferred_twist"],
                      runs=rows, source_sha256=sources, numpy=np.__version__, numba=numba.__version__,
                      all_completed=True, all_invariants_passed=True)
        write_json(self.parent / "receipt.json", record)
        (self.parent / "source_snapshot").mkdir()
        for name in sources:
            (self.parent / "source_snapshot" / name).write_bytes((ROOT / name).read_bytes())
        self.interrupted = self.base / "interrupted"
        self.record, specs, _ = prepare_extension(self.parent, self.interrupted, 20,
                                                 max_seconds=60, workers=1)
        for spec in specs[:4]:
            self.record["runs"].append(extend_case(spec))
        write_json(self.interrupted / "receipt.json", self.record)

    def tearDown(self):
        self.temporary.cleanup()

    def test_completed_subset_copies_bytes_and_keeps_interruption_visible(self):
        original = (self.interrupted / "receipt.json").read_bytes()
        output = self.base / "recovered"
        result = recover(self.interrupted, output, [16], ["baseline"])
        self.assertEqual((self.interrupted / "receipt.json").read_bytes(), original)
        self.assertEqual((output / "interrupted_receipt.json").read_bytes(), original)
        self.assertNotIn("all_completed", self.record)
        self.assertEqual(result["recovery"]["new_simulation_proposals"], 0)
        self.assertEqual(len(result["recovery"]["excluded_declared_cases"]), 4)
        _, cases, issues, _ = verify_campaign(output, output / "source_snapshot")
        self.assertEqual(len(cases), 4)
        self.assertFalse(issues)
        for chain in range(4):
            label = f"n16_baseline_chain{chain}"
            for filename in ("chain.npz", "receipt.json"):
                self.assertEqual((output / label / filename).read_bytes(),
                                 (self.interrupted / label / filename).read_bytes())

    def test_modified_parent_prefix_is_rejected_even_after_hash_refresh(self):
        path = self.interrupted / "n16_baseline_chain0" / "chain.npz"
        with np.load(path, allow_pickle=False) as archive:
            arrays = {key: archive[key].copy() for key in archive.files}
        arrays["draws"][0, 0] += .25
        np.savez_compressed(path, **arrays)
        row = self.record["runs"][0]
        row["npz_sha256"] = sha256(path)
        write_json(path.parent / "receipt.json", row)
        write_json(self.interrupted / "receipt.json", self.record)
        output = self.base / "must_not_exist"
        with self.assertRaisesRegex(IntegrityError, "Retained prefix changed"):
            recover(self.interrupted, output, [16], ["baseline"])
        self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
