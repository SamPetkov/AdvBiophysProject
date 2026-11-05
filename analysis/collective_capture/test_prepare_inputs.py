import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile
import prepare_inputs as setup


class PreparationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.archive = self.root / "release.zip"
        self.target = self.root / "inputs/profiles.csv"
        self.data = b"time_min,value\n45,0.125\n"
        self.patch = patch.object(setup, "EXPECTED_SHA256", hashlib.sha256(self.data).hexdigest())
        self.patch.start()
        self.addCleanup(self.patch.stop)

    def bundle(self, data=None, member=None):
        with ZipFile(self.archive, "w") as z:
            z.writestr(member or setup.MEMBER, self.data if data is None else data)

    def test_exact_member_and_checksum(self):
        self.bundle()
        r = setup.prepare(self.archive, self.target)
        self.assertEqual(r["status"], "prepared")
        self.assertEqual(self.target.read_bytes(), self.data)

    def test_repeat_is_idempotent(self):
        self.bundle()
        setup.prepare(self.archive, self.target)
        self.assertEqual(setup.prepare(self.archive, self.target)["status"], "already_verified")

    def test_wrong_checksum_does_not_write(self):
        self.bundle(data=b"untrusted")
        with self.assertRaises(ValueError): setup.prepare(self.archive, self.target)
        self.assertFalse(self.target.exists())

    def test_missing_member_does_not_write(self):
        self.bundle(member="other.csv")
        with self.assertRaises(ValueError): setup.prepare(self.archive, self.target)
        self.assertFalse(self.target.exists())

    def test_changed_input_is_preserved(self):
        self.bundle()
        self.target.parent.mkdir()
        self.target.write_bytes(b"local work")
        with self.assertRaises(FileExistsError): setup.prepare(self.archive, self.target)
        self.assertEqual(self.target.read_bytes(), b"local work")

    def test_other_entries_are_not_extracted(self):
        self.bundle()
        with ZipFile(self.archive, "a") as z: z.writestr("../unrelated.txt", "ignored")
        setup.prepare(self.archive, self.target)
        self.assertEqual(sorted(p.name for p in self.root.iterdir()), ["inputs", "release.zip"])

    def test_size_limit(self):
        self.bundle()
        with patch.object(setup, "MAX_BYTES", 2):
            with self.assertRaises(ValueError): setup.prepare(self.archive, self.target)
        self.assertFalse(self.target.exists())

    def test_symbolic_link_is_rejected(self):
        self.bundle()
        self.target.parent.mkdir()
        other = self.root / "local.txt"
        other.write_bytes(self.data)
        try: self.target.symlink_to(other)
        except (OSError, NotImplementedError): self.skipTest("symlinks unavailable")
        with self.assertRaises(ValueError): setup.prepare(self.archive, self.target)
        self.assertEqual(other.read_bytes(), self.data)


if __name__ == "__main__": unittest.main()
