"""Analyze disjoint authenticated campaigns without copying/resimulating arrays.

Each input must be finalized, complete and invariant-passing, and must retain
its own source_snapshot. The same frozen kernel, sampling controls and material
settings are required. Their union must be one rectangular mesh x condition x
four-chain matrix. Overlap is rejected even when the duplicated bytes agree.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
import hashlib
import json
import os
from pathlib import Path
import sys

from analyze_sampling_campaign import (
    ROOT, FIELDS, IntegrityError, verify_campaign, analyze_verified,
    make_figures, _save_csv,
)

FROZEN_PARAMETERS = (
    "stride", "chunk", "prepare", "warmup", "production", "radius",
    "angle_scale", "max_depth", "chains",
)
KERNEL_FILES = ("fast_closed_domain.py", "closed_domain.py", "run_sampling_campaign.py")
CONDITION_ORDER = ("baseline", "preferred_twist", "stiffness", "combined")


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _material_key(material):
    try:
        return json.dumps(material, sort_keys=True, allow_nan=False)
    except (ValueError, TypeError) as exc:
        raise IntegrityError("A material declaration is nonfinite or not serializable") from exc


def merge_campaigns(inputs, *, output_path=None, allow_unequal_production=False):
    """Return virtual receipt, cases, provenance and verified-file ledger.

    Arrays stay in the in-memory cases returned by verify_campaign. No input
    is written, no raw array is duplicated on disk, and no simulation runs.
    Relative provenance paths are recorded when the intended output is known.
    """
    inputs = [Path(path).resolve() for path in inputs]
    if not inputs or len(set(inputs)) != len(inputs):
        raise IntegrityError("Provide nonempty, distinct input campaign directories")
    output_path = Path(output_path).resolve() if output_path is not None else None
    cases, provenance, verified = {}, [], []
    common_parameters = common_kernel = None
    material_by_condition = {}
    base_commits = set()
    frozen_names = tuple(name for name in FROZEN_PARAMETERS
                         if not (allow_unequal_production and name == 'production'))
    production_counts = set()
    for input_index, directory in enumerate(inputs):
        snapshot = directory / "source_snapshot"
        if not snapshot.is_dir():
            raise IntegrityError(f"Input lacks its own source_snapshot: {directory}")
        before = (directory / "receipt.json").read_bytes()
        receipt, input_cases, issues, input_verified = verify_campaign(directory, snapshot)
        if (directory / "receipt.json").read_bytes() != before:
            raise IntegrityError(f"Input receipt changed during authentication: {directory}")
        if not receipt.get("all_completed") or not receipt.get("all_invariants_passed") or issues:
            raise IntegrityError(f"Input campaign is incomplete or invalid: {directory}; issues={issues}")
        try:
            parameters = {name: receipt["parameters"][name] for name in FROZEN_PARAMETERS}
            kernel = {name: receipt["source_sha256"][name] for name in KERNEL_FILES}
        except KeyError as exc:
            raise IntegrityError(f"Missing frozen-control or original-kernel metadata in {directory}: {exc}") from exc
        if parameters["chains"] != 4:
            raise IntegrityError("The combined matrix requires four independent chains per group")
        if common_parameters is None:
            common_parameters, common_kernel = parameters, kernel
        else:
            conflicts = [name for name in frozen_names if parameters[name] != common_parameters[name]]
            if conflicts:
                raise IntegrityError(f"Conflicting frozen sampling parameters in {directory}: {conflicts}")
            if kernel != common_kernel:
                raise IntegrityError(f"Conflicting original sampler kernel/source hashes in {directory}")
        production_counts.add(parameters['production'])
        # Extensions retain an exact parent receipt. Authenticate that extra
        # file when its hash is declared, without needing to copy/read the
        # parent's large arrays again. Their digests remain in this receipt.
        extension = receipt.get("extension")
        if extension is not None:
            parent_name = extension.get("parent_receipt_snapshot")
            parent_hash = extension.get("parent_receipt_sha256")
            relative = Path(parent_name) if isinstance(parent_name, str) else None
            if relative is None or relative.is_absolute() or ".." in relative.parts:
                raise IntegrityError(f"Invalid parent receipt reference: {directory}")
            parent_path = directory / relative
            if not parent_path.is_file() or _sha(parent_path) != parent_hash:
                raise IntegrityError(f"Parent receipt SHA-256 mismatch: {directory}")
            input_verified.append(dict(path=str(relative), sha256=parent_hash, bytes=parent_path.stat().st_size))
            for case in input_cases.values():
                if case["receipt"].get("extension_parent_campaign_receipt_sha256") != parent_hash:
                    raise IntegrityError(f"Extension chain names a different parent campaign: {directory}")
        for key, case in input_cases.items():
            if key in cases:
                raise IntegrityError(f"Overlapping run identity would double-count a chain: {key}")
            row = case["receipt"]
            if not row.get("completed") or not row.get("invariant_pass"):
                raise IntegrityError(f"Incomplete or invalid run: {key}")
            condition = key[1]
            material = _material_key(row["material"])
            if condition in material_by_condition and material != material_by_condition[condition]:
                raise IntegrityError(f"Conflicting material settings under condition {condition!r}")
            material_by_condition[condition] = material
            cases[key] = case
        receipt_hash = hashlib.sha256(before).hexdigest()
        provenance.append(dict(
            input_index=input_index, directory=str(directory),
            relative_directory_from_output=Path(os.path.relpath(directory, output_path)).as_posix() if output_path is not None else None,
            receipt_sha256=receipt_hash, source_snapshot="source_snapshot",
            source_sha256=deepcopy(receipt["source_sha256"]),
            vertices=receipt["vertices"], conditions=receipt["conditions"],
            parameters=receipt["parameters"], base_commit=receipt.get("base_commit"),
            runtime={name: receipt.get(name) for name in ["python", "numpy", "numba", "platform"]},
            extension=extension, run_count=len(input_cases),
            runs=[dict(vertices=k[0], condition=k[1], chain=k[2],
                       relative_directory=f"n{k[0]}_{k[1]}_chain{k[2]}",
                       npz_sha256=case["receipt"]["npz_sha256"])
                  for k, case in sorted(input_cases.items())],
        ))
        for entry in input_verified:
            name = entry["path"]
            actual = snapshot / name[len("source/"):] if name.startswith("source/") else directory / name
            verified.append({
                **entry, "path": f"input_{input_index}/{name}", "input_index": input_index,
                "original_path": name, "absolute_path": str(actual.resolve()),
                "relative_path_from_output": Path(os.path.relpath(actual, output_path)).as_posix() if output_path is not None else None,
            })
        base_commits.add(receipt.get("base_commit"))
    vertices = sorted({key[0] for key in cases})
    condition_set = {key[1] for key in cases}
    conditions = [c for c in CONDITION_ORDER if c in condition_set] + sorted(condition_set - set(CONDITION_ORDER))
    expected = {(n, c, chain) for n in vertices for c in conditions for chain in range(4)}
    missing, extra = expected - cases.keys(), cases.keys() - expected
    if missing or extra:
        raise IntegrityError(f"Combined input is not a rectangular mesh x condition x four-chain matrix; missing={sorted(missing)}, extra={sorted(extra)}")
    for n in vertices:
        for condition in conditions:
            rows = [cases[(n, condition, chain)]["receipt"] for chain in range(4)]
            if len({r["initial_seed"] for r in rows}) != 4 or len({r["production_seed"] for r in rows}) != 4:
                raise IntegrityError(f"Repeated seed identity within group {(n, condition)}")
            if len({r['production_completed'] for r in rows}) != 1:
                raise IntegrityError(f"Unequal production within a four-chain group {(n, condition)}")
    budgets = [dict(vertices=n, condition=condition,
                    proposals_per_chain=cases[(n,condition,0)]['receipt']['production_completed'],
                    retained_draws_per_chain=len(cases[(n,condition,0)]['arrays']['steps']))
               for n in vertices for condition in conditions]
    common_parameters = deepcopy(common_parameters)
    if len(production_counts) > 1:
        common_parameters['production'] = None  # no fictitious common budget
    virtual = dict(
        scope="Virtual union of disjoint authenticated campaigns; no copied raw arrays or new simulation",
        base_commit=next(iter(base_commits)) if len(base_commits) == 1 else None,
        source_sha256=common_kernel, parameters=common_parameters,
        vertices=vertices, conditions=conditions,
        runs=[cases[key]["receipt"] for key in sorted(cases)],
        all_completed=True, all_invariants_passed=True,
        unequal_production_allowed=bool(allow_unequal_production), production_budgets=budgets,
    )
    return virtual, cases, provenance, verified


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, nargs="+", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument('--allow-unequal-production', action='store_true',
                        help='Explicitly allow different group budgets; never truncate or relax within-group/source checks')
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError("Use a fresh combined analysis output directory")
    virtual, cases, provenance, verified = merge_campaigns(args.inputs, output_path=args.output,
                                                         allow_unequal_production=args.allow_unequal_production)
    summary = analyze_verified(virtual, cases, [], verified)
    summary["command"] = sys.argv
    summary["combination"] = dict(
        method="Virtual disjoint union; NPZ arrays read from their authenticated original paths only",
        input_campaigns=provenance,
        frozen_parameter_names=[name for name in FROZEN_PARAMETERS
                                if not (args.allow_unequal_production and name=='production')],
        unequal_production_allowed=virtual['unequal_production_allowed'],
        production_budgets=virtual['production_budgets'],
        original_kernel_sha256=virtual["source_sha256"],
        duplicate_arrays_written=False, new_simulation_performed=False,
    )
    summary["analysis_source_sha256"] = {
        name: _sha(ROOT / name) for name in ["combine_sampling_campaigns.py", "analyze_sampling_campaign.py", "sampling_diagnostics.py"]
    }
    args.output.mkdir(parents=True, exist_ok=False)
    rows = [dict(vertices=g["vertices"], condition=g["condition"], observable=name,
                 **{key: d[key] for key in ["mean", "sd", "rhat", "ess_bulk", "ess_tail", "ess_mean", "mcse_mean", "diagnostic_pass"]})
            for g in summary["groups"] for name, d in g["observables"].items()]
    _save_csv(args.output / "observable_summary.csv", rows)
    _save_csv(args.output / "baseline_comparisons.csv", summary["baseline_comparisons"])
    _save_csv(args.output / "mesh_comparisons.csv", summary["mesh_comparisons"])
    figures = make_figures(summary, cases, args.output)
    artifacts = figures + list(args.output.glob("*.csv"))
    summary["artifact_sha256"] = {path.name: _sha(path) for path in artifacts}
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n",encoding='utf-8',newline='\n')
    print(json.dumps(dict(output=str(args.output), input_campaigns=len(provenance),
                          authenticated_files=len(verified), groups=len(summary["groups"]),
                          all_groups_eligible=summary["all_groups_eligible"],
                          all_scalar_diagnostics_pass=summary["all_scalar_diagnostics_pass"],
                          raw_arrays_copied=False), indent=2))


if __name__ == "__main__":
    main()
