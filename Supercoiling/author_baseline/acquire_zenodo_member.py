"""Acquire one complete 1D HDF5 from a strictly bounded public archive prefix.

Never downloads the complete multi-GB archive. A prefix is NOT a verification
of the archive's published MD5; this limitation is recorded in the receipt.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path
import tarfile
from datetime import datetime, timezone

from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parent
RECORD_URL = "https://zenodo.org/api/records/15099820"
ARCHIVE_NAME = "Results_MD_1D.tar.gz"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-prefix-mib", type=int, default=10)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    if not 1 <= args.max_prefix_mib <= 20:
        raise ValueError("Prefix cap must be between 1 and 20 MiB")
    cap = args.max_prefix_mib * 1024**2
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with urlopen(RECORD_URL, timeout=20) as response:
        metadata = json.load(response)
    entry = next(x for x in metadata["files"] if x["key"] == ARCHIVE_NAME)
    data = bytearray()
    request = Request(entry["links"]["self"],
                      headers={"Range": f"bytes=0-{cap - 1}"})
    with urlopen(request, timeout=30) as response:
        if response.status != 206:
            raise RuntimeError("Server did not honor bounded Range request; refusing archive")
        content_range = response.headers.get("Content-Range", "")
        if not content_range.startswith("bytes 0-"):
            raise RuntimeError(f"Unexpected Content-Range: {content_range}")
        headers = {key: response.headers.get(key) for key in
                   ("Content-Range", "Content-Length", "ETag", "Last-Modified")}
        while chunk := response.read(256 * 1024):
            if len(data) + len(chunk) > cap:
                raise RuntimeError("Response exceeded explicit download cap")
            data.extend(chunk)
    members_seen = []
    result = None
    with tarfile.open(fileobj=io.BytesIO(data), mode="r|gz") as archive:
        for member in archive:
            members_seen.append({"name": member.name, "size": member.size})
            if not member.isfile() or not member.name.endswith(".h5"):
                continue
            if member.size > 20 * 1024**2:
                raise RuntimeError("First HDF5 member exceeds 20-MiB local extraction limit")
            payload = archive.extractfile(member).read()
            if len(payload) != member.size:
                raise RuntimeError("First HDF5 member is incomplete in bounded prefix")
            path = args.output_dir / "zenodo_first_1d.h5"
            if path.exists() and path.read_bytes() != payload:
                raise FileExistsError(f"Refusing to overwrite different acquired data: {path}")
            path.write_bytes(payload)
            result = {"local_filename": path.name, "member_name": member.name,
                      "size_bytes": len(payload),
                      "sha256": hashlib.sha256(payload).hexdigest()}
            break
    if result is None:
        raise RuntimeError("No complete HDF5 member found in bounded archive prefix")
    receipt = {
        "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        "record_url": RECORD_URL,
        "record_doi": metadata["doi"], "record_revision": metadata["revision"],
        "license": metadata["metadata"]["license"],
        "archive": entry,
        "retrieved_prefix_size_bytes": len(data),
        "retrieved_prefix_sha256": hashlib.sha256(data).hexdigest(),
        "http_headers": headers,
        "published_archive_md5_verified": False,
        "limitation": "Only a bounded initial gzip stream was fetched. The full archive MD5 and gzip end-of-stream CRC were NOT verified. The complete extracted tar member has a local SHA-256.",
        "members_seen": members_seen,
        "extracted_member": result,
    }
    out = args.output_dir / "zenodo_acquisition.json"
    out.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
