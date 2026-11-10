"""Finalize an authenticated completed rectangular subset of an interrupted extension.

No chain is resumed or rewritten. Root/chain receipts, source hashes, NPZ
hashes, original parent ancestry and every retained parent prefix are checked
before a fresh output directory is created. Unselected unfinished cases stay
in the original campaign and are explicitly recorded as excluded.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import sys

from analyze_sampling_campaign import IntegrityError, verify_campaign
from extend_sampling_campaign import verify_prefixes, write_json


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def recover(input_directory, output_directory, vertices, conditions, command=()):
    source = Path(input_directory).resolve()
    destination = Path(output_directory).resolve()
    if destination.exists():
        raise FileExistsError("Use a fresh recovery output directory")
    root_bytes = (source / "receipt.json").read_bytes()
    record, cases, issues, verified = verify_campaign(source, source / "source_snapshot")
    if (source / "receipt.json").read_bytes() != root_bytes:
        raise IntegrityError("Interrupted receipt changed during authentication")
    vertices, conditions = list(vertices), list(conditions)
    if (not vertices or not conditions or len(set(vertices)) != len(vertices)
            or len(set(conditions)) != len(conditions)
            or not set(vertices).issubset(record["vertices"])
            or not set(conditions).issubset(record["conditions"])):
        raise ValueError("Recovery filters must be nonempty, unique declared subsets")
    expected = [(n, c, i) for n in vertices for c in conditions
                for i in range(record["parameters"]["chains"])]
    if record["parameters"]["chains"] != 4:
        raise IntegrityError("Recovery requires a complete four-chain group")
    extension = record.get("extension")
    if not extension:
        raise IntegrityError("This recovery utility only supports authenticated extensions")
    snapshot_name = Path(extension["parent_receipt_snapshot"])
    if snapshot_name.is_absolute() or ".." in snapshot_name.parts:
        raise IntegrityError("Invalid original parent snapshot path")
    expected_parent_hash = extension["parent_receipt_sha256"]
    if sha(source / snapshot_name) != expected_parent_hash:
        raise IntegrityError("Original parent snapshot does not match its declared hash")
    parent = Path(extension["input_campaign"])
    parent_bytes = (parent / "receipt.json").read_bytes()
    if hashlib.sha256(parent_bytes).hexdigest() != expected_parent_hash:
        raise IntegrityError("Original parent campaign receipt does not match ancestry")
    parent_source = parent / "source_snapshot"
    if not parent_source.is_dir():
        parent_source = Path(__file__).resolve().parent
    parent_record, parent_cases, parent_issues, parent_verified = verify_campaign(parent, parent_source)
    if parent_issues or not parent_record.get("all_completed") or not parent_record.get("all_invariants_passed"):
        raise IntegrityError("Original parent campaign is not completed and invariant passing")
    selected = []
    for key in expected:
        if key not in cases or key not in parent_cases:
            raise IntegrityError("Requested complete case or its original parent is missing: " + str(key))
        case, old = cases[key], parent_cases[key]
        row, old_row = case["receipt"], old["receipt"]
        if not row.get("completed") or not row.get("invariant_pass"):
            raise IntegrityError("Requested case is incomplete or invariant failing: " + str(key))
        n, c, i = key
        label = f"n{n}_{c}_chain{i}"
        if (row.get("extension_parent_campaign_receipt_sha256") != expected_parent_hash
                or row.get("extension_parent_npz_sha256") != old_row["npz_sha256"]
                or row.get("extension_parent_chain_receipt_sha256") != sha(parent / label / "receipt.json")
                or row.get("extension_completed") != extension["additional_proposals"]
                or row["production_completed"] != old_row["production_completed"] + row["extension_completed"]):
            raise IntegrityError("Extension chain ancestry/counts disagree: " + label)
        verify_prefixes(old["arrays"], case["arrays"])
        selected.append((label, row))
    if (source / "receipt.json").read_bytes() != root_bytes or (parent / "receipt.json").read_bytes() != parent_bytes:
        raise IntegrityError("An input receipt changed before recovery copy")
    destination.mkdir(parents=True, exist_ok=False)
    shutil.copytree(source / "source_snapshot", destination / "source_snapshot")
    shutil.copyfile(source / snapshot_name, destination / snapshot_name)
    (destination / "interrupted_receipt.json").write_bytes(root_bytes)
    for label, row in selected:
        (destination / label).mkdir()
        for filename in ("receipt.json", "chain.npz"):
            shutil.copyfile(source / label / filename, destination / label / filename)
            if sha(source / label / filename) != sha(destination / label / filename):
                raise IntegrityError("Recovery copy changed bytes: " + label + "/" + filename)
    result = deepcopy(record)
    result.update(vertices=vertices, conditions=conditions,
                  runs=[deepcopy(row) for _, row in selected],
                  all_completed=True, all_invariants_passed=True,
                  command=list(command))
    result["recovery"] = dict(
        recovered_utc=datetime.now(timezone.utc).isoformat(),
        input_campaign=str(source), interrupted_receipt_snapshot="interrupted_receipt.json",
        interrupted_receipt_sha256=hashlib.sha256(root_bytes).hexdigest(),
        original_parent_campaign=str(parent), parent_receipt_sha256=expected_parent_hash,
        source_issues=issues, authenticated_source_files=len(verified),
        authenticated_parent_files=len(parent_verified),
        selected_cases=[label for label, _ in selected],
        excluded_declared_cases=[f"n{n}_{c}_chain{i}" for n in record["vertices"]
                                for c in record["conditions"] for i in range(record["parameters"]["chains"])
                                if (n, c, i) not in expected],
        new_simulation_proposals=0, retained_prefixes_verified_bytewise=True,
        copied_case_files_bytewise=True,
        wall_time_scope="Inherited wall_seconds is the interrupted receipt's recorded elapsed time; recovery performs no simulation",
        verification_source_sha256=sha(Path(__file__).resolve().parent / "analyze_sampling_campaign.py"),
        scope="Completed subset only; the original interrupted campaign remains unchanged and incomplete")
    recovery_file = Path(__file__).resolve()
    shutil.copyfile(recovery_file, destination / "source_snapshot" / recovery_file.name)
    result["source_sha256"][recovery_file.name] = sha(recovery_file)
    write_json(destination / "receipt.json", result)
    _, copied_cases, copied_issues, _ = verify_campaign(destination, destination / "source_snapshot")
    if copied_issues or len(copied_cases) != len(expected):
        raise IntegrityError("Recovered subset failed final independent receipt verification")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--vertices", type=int, nargs="+", required=True)
    parser.add_argument("--conditions", nargs="+", required=True)
    args = parser.parse_args()
    result = recover(args.input, args.output, args.vertices, args.conditions, sys.argv)
    print(json.dumps(dict(output=str(args.output), cases=len(result["runs"]),
                          all_completed=result["all_completed"],
                          all_invariants_passed=result["all_invariants_passed"],
                          new_simulation_proposals=0)))


if __name__ == "__main__":
    main()
