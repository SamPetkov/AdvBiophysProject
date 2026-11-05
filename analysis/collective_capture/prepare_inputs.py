"""Restore one checksum-verified input from the project release; never extractall.

This authenticates retained project bytes, not the authors' original HDF5.
No network requests, notebook execution or overwriting of changed inputs.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

MEMBER = "analysis/collective_capture/inputs/profiles.csv"
EXPECTED_SHA256 = "1fe00738694856b186a2adccd019f49994c25e92620c5331b42e8667b8c64616"
MAX_BYTES = 2_000_000


def prepare(archive: Path, destination: Path) -> dict:
    archive, destination = Path(archive), Path(destination)
    with ZipFile(archive) as bundle:
        matches = [i for i in bundle.infolist() if i.filename == MEMBER]
        if len(matches) != 1:
            raise ValueError(f"Expected exactly one {MEMBER}; found {len(matches)}")
        if matches[0].file_size > MAX_BYTES:
            raise ValueError("Input exceeds the declared size limit")
        data = bundle.read(matches[0])
    digest = hashlib.sha256(data).hexdigest()
    if digest != EXPECTED_SHA256:
        raise ValueError(f"Input checksum mismatch: {digest}")
    if destination.is_symlink():
        raise ValueError("Refusing a symbolic-link destination")
    if destination.exists():
        if hashlib.sha256(destination.read_bytes()).hexdigest() != digest:
            raise FileExistsError("Existing input differs; inspect it before replacing it")
        status = "already_verified"
    else:
        destination.parent.mkdir(parents=True, exist_ok=True)
        with destination.open("xb") as handle:
            handle.write(data)
        status = "prepared"
    return {"status": status, "member": MEMBER, "bytes": len(data),
            "sha256": digest, "destination": str(destination),
            "source_level": "retained project model-summary export; not original HDF5"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Harju_Research_Priorities_2026-11-05.zip")
    parser.add_argument("--destination", type=Path,
                        default=Path(__file__).parent / "inputs/profiles.csv")
    args = parser.parse_args()
    print(json.dumps(prepare(args.archive, args.destination), indent=2))
