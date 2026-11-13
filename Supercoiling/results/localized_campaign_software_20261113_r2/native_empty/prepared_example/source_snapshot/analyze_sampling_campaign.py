"""Authenticate and diagnose a bounded closed-ring sampling campaign.

Only four completed, invariant-passing independent chains with identical
saved-step grids are pooled. All recorded source and NPZ SHA-256 hashes are
checked before statistics. The output directory must be new.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np

from sampling_diagnostics import diagnose

ROOT = Path(__file__).resolve().parent
FIELDS = ["writhe", "energy_kbt", "bending_energy_kbt", "rg", "mean_chord_quarter"]
GEOMETRY_FIELDS = ["writhe", "rg", "mean_chord_quarter"]
COLORS = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"]
LABELS = {"baseline": "Baseline", "preferred_twist": "Preferred\ntwist", "stiffness": "Stiffness", "combined": "Combined"}
Y_LABELS = {"writhe": "Writhe (turns)", "rg": "Radius of gyration / L", "mean_chord_quarter": "Mean L/4 chord / L", "energy_kbt": "Total energy / kBT", "bending_energy_kbt": "Bending energy / kBT"}


class IntegrityError(ValueError):
    """The requested analysis cannot authenticate or consistently read inputs."""


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _json(path):
    try:
        return json.loads(path.read_text(), parse_constant=lambda value: (_ for _ in ()).throw(ValueError(value)))
    except (OSError, ValueError) as exc:
        raise IntegrityError(f"Cannot read finite JSON from {path}: {exc}") from exc


def _check_hash(path, expected, label, verified):
    if not isinstance(expected, str) or not re.fullmatch(r"[0-9a-f]{64}", expected):
        raise IntegrityError(f"Invalid SHA-256 for {label}")
    if not path.is_file():
        raise IntegrityError(f"Missing authenticated file: {label}")
    actual = _sha(path)
    if actual != expected:
        raise IntegrityError(f"SHA-256 mismatch for {label}: expected {expected}, observed {actual}")
    verified.append(dict(path=label, sha256=actual, bytes=path.stat().st_size))


def verify_campaign(directory, source_root=ROOT):
    """Return receipt, authenticated run arrays, issues and verification ledger.

    Missing/unfinished cases are explicitly represented in issues. Corruption,
    duplicate identities, inconsistent receipts or saved grids raise an error.
    No diagnostics are calculated until this function has checked every file.
    """
    directory, source_root = Path(directory), Path(source_root)
    receipt_path = directory / "receipt.json"
    receipt = _json(receipt_path)
    verified = [dict(path="receipt.json", sha256=_sha(receipt_path), bytes=receipt_path.stat().st_size)]
    source_hashes = receipt.get("source_sha256")
    if not isinstance(source_hashes, dict) or not source_hashes:
        raise IntegrityError("Campaign lacks a source SHA-256 ledger")
    for name, expected in source_hashes.items():
        relative = Path(name)
        if relative.is_absolute() or ".." in relative.parts:
            raise IntegrityError("Source paths must remain relative to the source directory")
        _check_hash(source_root / relative, expected, "source/" + name, verified)
    try:
        parameters = receipt["parameters"]
        stride, chunk = int(parameters["stride"]), int(parameters["chunk"])
        chains = int(parameters["chains"])
        vertices, conditions = receipt["vertices"], receipt["conditions"]
        expected_stage = {"prepare": int(parameters["prepare"]), "warmup": int(parameters["warmup"]), "production": int(parameters["production"])}
    except (KeyError, ValueError, TypeError) as exc:
        raise IntegrityError("Campaign parameter schema is incomplete") from exc
    if stride <= 0 or chunk <= 0 or chunk % stride or not 1 <= chains <= 4:
        raise IntegrityError("Invalid stride, chunk or chain count")
    if len(set(vertices)) != len(vertices) or len(set(conditions)) != len(conditions):
        raise IntegrityError("Duplicate mesh or condition in requested matrix")
    if any(not isinstance(n, int) or n < 4 for n in vertices):
        raise IntegrityError("Invalid vertex count")
    if any(not isinstance(c, str) or not re.fullmatch(r"[A-Za-z0-9_]+", c) for c in conditions):
        raise IntegrityError("Invalid condition name")
    expected = {(n, condition, chain) for n in vertices for condition in conditions for chain in range(chains)}
    cases, issues = {}, []
    seen = set()
    for row in receipt.get("runs", []):
        try:
            key = (row["vertices"], row["condition"], row["chain"])
        except KeyError as exc:
            raise IntegrityError("Run lacks its identity") from exc
        if key not in expected or key in seen:
            raise IntegrityError(f"Unexpected or repeated run identity: {key}")
        seen.add(key)
        n, condition, chain = key
        label = f"n{n}_{condition}_chain{chain}"
        child = directory / label / "receipt.json"
        if not child.is_file():
            if row.get("completed") or "error" not in row:
                raise IntegrityError(f"Missing run receipt: {label}")
            issues.append(dict(vertices=n, condition=condition, chain=chain, reason="worker_error", detail=row["error"]))
            continue
        run_receipt = _json(child)
        if run_receipt != row:
            raise IntegrityError(f"Root and per-chain receipt disagree: {label}")
        verified.append(dict(path=label + "/receipt.json", sha256=_sha(child), bytes=child.stat().st_size))
        npz_path = child.parent / "chain.npz"
        _check_hash(npz_path, row.get("npz_sha256"), label + "/chain.npz", verified)
        if row.get("fields") != FIELDS:
            raise IntegrityError(f"Observable field order differs: {label}")
        try:
            with np.load(npz_path, allow_pickle=False) as archive:
                arrays = {name: archive[name].copy() for name in archive.files}
        except (ValueError, OSError) as exc:
            raise IntegrityError(f"Unreadable NPZ: {label}") from exc
        required = {"draws", "steps", "warmup", "warmup_steps", "circle", "dispersed", "postwarm", "final", "frames", "frame_steps"}
        if not required.issubset(arrays):
            raise IntegrityError(f"Missing arrays in {label}: {sorted(required - arrays.keys())}")
        for name, array in arrays.items():
            if not np.issubdtype(array.dtype, np.number) or not np.isfinite(array).all():
                raise IntegrityError(f"Nonfinite or nonnumeric array {label}/{name}")
        for stage, data_name, step_name in [("production", "draws", "steps"), ("warmup", "warmup", "warmup_steps")]:
            completed = row.get(stage + "_completed")
            if not isinstance(completed, int) or completed < 0 or completed > expected_stage[stage] or completed % chunk:
                raise IntegrityError(f"Invalid completed {stage} count: {label}")
            steps, data = arrays[step_name], arrays[data_name]
            wanted = np.arange(stride, completed + 1, stride, dtype=np.int64)
            if not np.issubdtype(steps.dtype, np.integer) or not np.array_equal(steps, wanted):
                raise IntegrityError(f"Saved {stage} steps are not the exact declared regular grid: {label}")
            if data.shape != (len(wanted), len(FIELDS)):
                raise IntegrityError(f"Saved {stage} data/step shape mismatch: {label}")
        for name in ["circle", "dispersed", "postwarm", "final"]:
            if arrays[name].shape != (n, 3):
                raise IntegrityError(f"Invalid configuration shape: {label}/{name}")
        frame_steps = np.arange(chunk, row["production_completed"] + 1, chunk, dtype=np.int64)
        if not np.array_equal(arrays["frame_steps"], frame_steps):
            raise IntegrityError(f"Invalid frame step grid: {label}")
        if len(frame_steps) and arrays["frames"].shape != (len(frame_steps), n, 3):
            raise IntegrityError(f"Invalid frame configuration shape: {label}")
        if not len(frame_steps) and arrays["frames"].size:
            raise IntegrityError(f"Unexpected configurations without frame steps: {label}")
        if row.get("retained_draws") != len(arrays["steps"]):
            raise IntegrityError(f"Retained draw count disagrees: {label}")
        completed = all(row.get(stage + "_completed") == count for stage, count in expected_stage.items())
        if bool(row.get("completed")) != completed:
            raise IntegrityError(f"Completed flag disagrees with stage counts: {label}")
        cases[key] = dict(receipt=row, arrays=arrays)
        if not completed:
            issues.append(dict(vertices=n, condition=condition, chain=chain, reason="incomplete_stage"))
        if not row.get("invariant_pass", False):
            issues.append(dict(vertices=n, condition=condition, chain=chain, reason="geometric_invariant_failure"))
    for n, condition, chain in sorted(expected - seen):
        issues.append(dict(vertices=n, condition=condition, chain=chain, reason="missing_run"))
    return receipt, cases, issues, verified


def _contrast(first, second, metadata, *, first_group_pass=False, second_group_pass=False):
    """Second minus first; no biological p-value or unqualified significance."""
    available = first is not None and second is not None and first.get("mean") is not None and second.get("mean") is not None
    result = dict(**metadata, available=bool(available), difference=None, combined_mcse=None,
                  eligible_for_mc_interpretation=False, interval_two_mcse=None,
                  standardized_difference=None, zero_outside_two_mcse_interval=None,
                  reference_group_diagnostics_pass=bool(first_group_pass),
                  comparison_group_diagnostics_pass=bool(second_group_pass),
                  selected_scalar_diagnostics_pass=False, interpretation_blockers=[],
                  uncertainty_scope="Monte Carlo sampling only, assuming independent retained estimators; not biological uncertainty")
    if not available:
        result["interpretation_blockers"].append("At least one group has no eligible four-chain scalar summary.")
        return result
    difference = second["mean"] - first["mean"]
    result["difference"] = float(difference)
    scalar_pass = bool(first["diagnostic_pass"] and second["diagnostic_pass"])
    result["selected_scalar_diagnostics_pass"] = scalar_pass
    if not scalar_pass:
        result["interpretation_blockers"].append("The selected observable fails its scalar diagnostic gate in at least one group.")
    if not (first_group_pass and second_group_pass):
        message = ("The selected observable passes in both groups, but at least one other tracked observable fails its group gate."
                   if scalar_pass else "All tracked scalar diagnostics must pass in both groups before an interval is interpreted.")
        result["interpretation_blockers"].append(message)
    if first.get("mcse_mean") is not None and second.get("mcse_mean") is not None:
        error = float(np.hypot(first["mcse_mean"], second["mcse_mean"]))
        result["combined_mcse"] = error
        eligible = bool(scalar_pass and first_group_pass and second_group_pass and error > 0)
        result["eligible_for_mc_interpretation"] = eligible
        if eligible:
            result["interval_two_mcse"] = [float(difference - 2 * error), float(difference + 2 * error)]
            result["standardized_difference"] = float(difference / error)
            result["zero_outside_two_mcse_interval"] = bool(abs(difference) > 2 * error)
        if error <= 0:
            result["interpretation_blockers"].append("The combined MCSE is not positive.")
    else:
        result["interpretation_blockers"].append("At least one selected-scalar MCSE is undefined.")
    return result


def analyze_verified(receipt, cases, issues, verified):
    groups = []
    finalized = "all_completed" in receipt and "all_invariants_passed" in receipt
    for n in receipt["vertices"]:
        for condition in receipt["conditions"]:
            keys = [(n, condition, i) for i in range(4)]
            members = [cases.get(k) for k in keys]
            reasons = []
            if not finalized:
                reasons.append("Campaign receipt is not finalized.")
            if receipt["parameters"]["chains"] != 4:
                reasons.append("Four independent chains were not requested.")
            if any(member is None for member in members):
                reasons.append("One or more independent chains are missing.")
            present = [member for member in members if member is not None]
            if any(not member["receipt"]["completed"] for member in present):
                reasons.append("One or more stages are incomplete; tails are not truncated to match.")
            if any(not member["receipt"].get("invariant_pass", False) for member in present):
                reasons.append("A geometric invariant check failed.")
            if len(present) == 4:
                if len({r["receipt"]["production_seed"] for r in present}) != 4 or len({r["receipt"]["initial_seed"] for r in present}) != 4:
                    reasons.append("Seed identities are repeated; independence is not established.")
                if any(not np.array_equal(present[0]["arrays"]["steps"], r["arrays"]["steps"]) for r in present[1:]):
                    reasons.append("Chain save grids differ.")
                if any(present[0]["receipt"]["material"] != r["receipt"]["material"] for r in present[1:]):
                    reasons.append("Chains do not share the same physical parameters.")
            group = dict(vertices=n, condition=condition, eligible=not reasons,
                         status="unavailable" if reasons else "analyzed", reasons=reasons,
                         chains=[dict(chain=r["receipt"]["chain"], completed=r["receipt"]["completed"],
                                      retained_draws=r["receipt"]["retained_draws"],
                                      initial_seed=r["receipt"]["initial_seed"], production_seed=r["receipt"]["production_seed"],
                                      initial_preparation_load=r["receipt"]["initial_preparation_load"],
                                      production_completed=r["receipt"]["production_completed"],
                                      production_counters=r["receipt"]["production_counters"]) for r in present],
                         observables={}, all_scalar_diagnostics_pass=False)
            if not reasons:
                draws = np.stack([r["arrays"]["draws"] for r in members])
                group["observables"] = {name: diagnose(draws[:, :, i]) for i, name in enumerate(FIELDS)}
                group["all_scalar_diagnostics_pass"] = all(d["diagnostic_pass"] for d in group["observables"].values())
            groups.append(group)
    index = {(g["vertices"], g["condition"]): g for g in groups}
    baseline = []
    for n in receipt["vertices"]:
        base_group = index.get((n, "baseline"), {})
        base = base_group.get("observables", {})
        for condition in receipt["conditions"]:
            if condition == "baseline":
                continue
            other_group = index[(n, condition)]
            other = other_group["observables"]
            for name in FIELDS:
                baseline.append(_contrast(base.get(name), other.get(name), dict(vertices=n, condition=condition, reference="baseline", observable=name),
                                          first_group_pass=base_group.get("all_scalar_diagnostics_pass", False),
                                          second_group_pass=other_group["all_scalar_diagnostics_pass"]))
    mesh = []
    meshes = sorted(receipt["vertices"])
    for coarse, fine in zip(meshes, meshes[1:]):
        for condition in receipt["conditions"]:
            first_group, second_group = index[(coarse, condition)], index[(fine, condition)]
            first, second = first_group["observables"], second_group["observables"]
            for name in GEOMETRY_FIELDS:
                mesh.append(_contrast(first.get(name), second.get(name), dict(coarse_vertices=coarse, fine_vertices=fine, condition=condition, observable=name),
                                      first_group_pass=first_group["all_scalar_diagnostics_pass"],
                                      second_group_pass=second_group["all_scalar_diagnostics_pass"]))
    return dict(
        analyzed_utc=datetime.now(timezone.utc).isoformat(),
        scope="Prescribed dimensionless fixed-link rod perturbations; scalar sampling and two-mesh sensitivity only",
        base_commit=receipt.get("base_commit"), campaign_finalized=finalized,
        campaign_execution_complete=bool(finalized and receipt.get("all_completed") and not issues),
        input_verification=dict(all_recorded_hashes_verified=True, verified_files=verified),
        input_parameters=receipt["parameters"], vertices=receipt["vertices"], conditions=receipt["conditions"],
        issues=issues, groups=groups, baseline_comparisons=baseline, mesh_comparisons=mesh,
        all_groups_eligible=bool(groups and all(g["eligible"] for g in groups)),
        all_scalar_diagnostics_pass=bool(groups and all(g["all_scalar_diagnostics_pass"] for g in groups)),
        interpretation=[
            "Monte Carlo steps have no biological time; the contour-L/4 mean chord is not Harju's 40-kb observable.",
            "Baseline contrasts are prescribed material perturbations, not calibrated GapR predictions.",
            "Two-MCSE intervals and standardized differences are reported only if ALL tracked scalar diagnostics pass in BOTH groups; an individual geometric observable passing is insufficient.",
            "Combined MCSE assumes independent retained estimators; common preparation states are reused across conditions and residual cross-condition covariance is not estimated.",
            "Mesh comparisons include only geometric observables. Raw thermal total/bending energy means depend on resolved degrees of freedom and are not continuum convergence gates.",
            "Two meshes provide refinement sensitivity, not continuum extrapolation or a proof of discretization convergence.",
            "Passing scalar diagnostics cannot rule out unvisited states or establish the target measure, topology, irreducibility or biological validity.",
        ])


def _save_csv(path, rows):
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def make_figures(summary, cases, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "savefig.facecolor": "white"})
    vertices, conditions = summary["vertices"], summary["conditions"]
    groups = {(g["vertices"], g["condition"]): g for g in summary["groups"]}
    produced = []

    def save(fig, name):
        for extension in ["png", "pdf"]:
            path = output / f"{name}.{extension}"
            fig.savefig(path, dpi=170, bbox_inches="tight")
            produced.append(path)
        plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))
    positions = np.arange(len(conditions), dtype=float)
    for j, n in enumerate(vertices):
        offset = (j - (len(vertices) - 1) / 2) * .19
        color = COLORS[j % len(COLORS)]
        for k, condition in enumerate(conditions):
            observables = groups[(n, condition)]["observables"]
            for ax, name in zip(axes[:2], ["writhe", "mean_chord_quarter"]):
                d = observables.get(name)
                if not d or d["mean"] is None:
                    continue
                passed = groups[(n, condition)]["all_scalar_diagnostics_pass"]
                error = 2 * d["mcse_mean"] if passed and d["mcse_mean"] is not None else None
                ax.errorbar(k + offset, d["mean"], yerr=error, fmt="o", color=color,
                            mfc=color if passed else "white", mec=color, capsize=3, markersize=6, lw=1.2)
            rhats = [d["rhat"] for d in observables.values() if d["rhat"] is not None]
            if rhats:
                axes[2].plot(k + offset, max(rhats), "o", color=color,
                             mfc=color if groups[(n, condition)]["all_scalar_diagnostics_pass"] else "white")
    for ax in axes:
        ax.set_xticks(positions, [LABELS.get(c, c) for c in conditions])
        ax.grid(axis="y", alpha=.2)
    axes[0].set_ylabel(Y_LABELS["writhe"])
    axes[1].set_ylabel(Y_LABELS["mean_chord_quarter"])
    axes[2].set_ylabel("Maximum scalar rank/folded Rhat")
    axes[2].axhline(1.01, color="#666666", linestyle="--", lw=1, label="Rhat screen 1.01")
    handles = [Line2D([], [], color=COLORS[j % len(COLORS)], marker="o", linestyle="none", label=f"{n} vertices") for j, n in enumerate(vertices)]
    handles += [Line2D([], [], color="#333333", marker="o", markerfacecolor="white", linestyle="none", label="Group diagnostic failure")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, 1.03), ncol=min(4, len(handles)), frameon=False)
    fig.suptitle("Fixed-link ring: prescribed twist and stiffness controls", y=1.13, fontsize=14)
    fig.text(.5, -.03, "Filled markers: all tracked scalar gates passed; error bars: ±2 numerical MCSE. These are not biological confidence intervals.", ha="center", fontsize=9)
    fig.tight_layout()
    save(fig, "sampling_summary")

    fig, axes = plt.subplots(len(conditions), 2 * len(vertices), figsize=(6.4 * len(vertices), 2.1 * len(conditions)), squeeze=False)
    for row, condition in enumerate(conditions):
        for col, n in enumerate(vertices):
            for obs, name in enumerate(["writhe", "mean_chord_quarter"]):
                ax = axes[row, 2 * col + obs]
                for chain in range(4):
                    case = cases.get((n, condition, chain))
                    if case is None:
                        continue
                    data, steps = case["arrays"]["draws"], case["arrays"]["steps"]
                    ax.plot(steps / 1000., data[:, FIELDS.index(name)], color=COLORS[chain], alpha=.7, lw=.65)
                if not groups[(n, condition)]["eligible"]:
                    ax.text(.02, .93, "INCOMPLETE / INELIGIBLE", transform=ax.transAxes, va="top", fontsize=8, color="#D55E00")
                if row == 0:
                    ax.set_title(f"{n} vertices · {Y_LABELS[name]}", fontsize=10)
                if obs == 0:
                    ax.set_ylabel(LABELS.get(condition, condition))
                ax.grid(alpha=.15)
    fig.legend(handles=[Line2D([], [], color=COLORS[i], label=f"Chain {i}") for i in range(4)], loc="upper center", bbox_to_anchor=(.5, 1.015), ncol=4, frameon=False)
    fig.suptitle("Retained traces on the exact saved-step grid", y=1.055, fontsize=14)
    fig.supxlabel("Proposals after declared warmup (thousands; no physical time)", y=-.025, fontsize=10)
    fig.tight_layout()
    save(fig, "retained_traces")

    fig = plt.figure(figsize=(3.2 * len(conditions), 3.1 * len(vertices)))
    centered = {}
    for key, case in cases.items():
        if key[2] == 0:
            p = case["arrays"]["final"]
            centered[key] = p - p.mean(axis=0)
    extent = 1.06 * max([float(np.max(np.abs(p))) for p in centered.values()] or [.1])
    for row, n in enumerate(vertices):
        for col, condition in enumerate(conditions):
            ax = fig.add_subplot(len(vertices), len(conditions), row * len(conditions) + col + 1, projection="3d")
            key = (n, condition, 0)
            p = centered.get(key)
            if p is not None:
                closed = np.concatenate((p, p[:1]))
                ax.plot(*closed.T, color=COLORS[col % len(COLORS)], lw=1.7)
                wr = cases[key]["receipt"]["geometry"]["final_reference_writhe"]
                suffix = "" if cases[key]["receipt"]["completed"] else " [incomplete]"
                ax.set_title(f"{LABELS.get(condition, condition).replace(chr(10), ' ')}\n{n} vertices; Wr={wr:.2f}{suffix}", fontsize=10)
            else:
                ax.set_title(f"{condition}, {n}: missing", fontsize=10)
            for setter in [ax.set_xlim, ax.set_ylim, ax.set_zlim]:
                setter(-extent, extent)
            ax.set_box_aspect((1, 1, 1))
            ax.view_init(elev=22, azim=35)
            ax.set_axis_off()
    fig.suptitle("Actual final configurations · chain 0 selected in advance", y=1.02, fontsize=14)
    fig.text(.5, -.01, "Common spatial scale, L=1. Each picture is one sample; all four chains are retained and diagnosed.", ha="center", fontsize=9)
    fig.tight_layout()
    save(fig, "final_geometries")
    return produced


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True, type=Path)
    ap.add_argument("--output", required=True, type=Path)
    ap.add_argument("--source-dir", type=Path, default=ROOT, help="Directory containing the exact source files hashed by the campaign")
    args = ap.parse_args()
    if args.output.exists():
        raise FileExistsError("Use a fresh analysis output directory")
    receipt, cases, issues, verified = verify_campaign(args.input, args.source_dir)
    summary = analyze_verified(receipt, cases, issues, verified)
    summary["command"] = sys.argv
    summary["analysis_source_sha256"] = {name: _sha(ROOT / name) for name in ["analyze_sampling_campaign.py", "sampling_diagnostics.py"]}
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
    print(json.dumps(dict(output=str(args.output), all_groups_eligible=summary["all_groups_eligible"],
                          all_scalar_diagnostics_pass=summary["all_scalar_diagnostics_pass"],
                          authenticated_files=len(verified), groups=len(summary["groups"]), issues=issues), indent=2))


if __name__ == "__main__":
    main()
