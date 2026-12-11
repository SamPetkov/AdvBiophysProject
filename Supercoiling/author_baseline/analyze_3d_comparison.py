"""Authenticate and describe bounded author-model 3D execution controls.

The observation operator averages Euclidean endpoint distances on copy 0.
Nominal source time is an event-schedule label, not a validated biological
clock when steps_per_sample differs from the original 3500. Frames and
genomic sites are correlated; this script produces no inferential intervals.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import numpy as np

SOURCE_PIN = "dc4a0d00986ea15470a25f90b1d5ffd99da72902"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def safe_path(root, relative):
    root = Path(root).resolve()
    path = (root / relative).resolve()
    if not path.is_relative_to(root):
        raise ValueError("Artifact path escapes campaign directory")
    return path


def distances_by_center(positions, separation_kb, kb_per_monomer=2.5,
                        monomer_size_nm=50.0):
    """Return distances indexed by the circular genomic midpoint.

    Input has shape (..., N, 3) and already selects physical copy 0. The
    requested separation must correspond to two integer half-offsets.
    """
    p = np.asarray(positions, dtype=float)
    if p.ndim < 2 or p.shape[-1] != 3 or not np.isfinite(p).all():
        raise ValueError("Require finite (..., N, 3) positions")
    if not all(np.isfinite(x) and x > 0 for x in
               [separation_kb, kb_per_monomer, monomer_size_nm]):
        raise ValueError("Length scales must be positive and finite")
    half = separation_kb / (2 * kb_per_monomer)
    offset = round(half)
    if offset < 1 or offset >= p.shape[-2] / 2 or not np.isclose(half, offset, rtol=0, atol=1e-12):
        raise ValueError("Require exact integer half-separation below half the genome")
    return np.linalg.norm(np.roll(p, -offset, axis=-2) -
                          np.roll(p, offset, axis=-2), axis=-1) * monomer_size_nm


def expected_schedule(input_frames, save_every):
    """Author source saves after updater indices 2, 2+save_every, ... ."""
    if int(input_frames) != input_frames or input_frames < 3:
        raise ValueError("input_frames must be an integer >= 3")
    if int(save_every) != save_every or save_every < 1:
        raise ValueError("save_every must be a positive integer")
    return (2 + np.arange(0, input_frames - 2, save_every)) / 60.0


def load_campaign(campaign):
    root = Path(campaign).resolve()
    root_receipt_path = root / "receipt.json"
    root_receipt = json.loads(root_receipt_path.read_text())
    rows = root_receipt.get("runs", [])
    if not rows:
        raise ValueError("Campaign receipt has no runs")
    if "plan" in root_receipt:
        if not root_receipt.get("status", "").startswith("completed_"):
            raise ValueError("Campaign is not complete")
        planned = [(r["lineage"], f"generation_{r['generation']:02d}", r["steps_per_sample"])
                   for r in root_receipt["plan"]]
        actual = [(r["lineage"], r["condition"], r["steps_per_sample"]) for r in rows]
        if actual != planned:
            raise ValueError("Completed campaign rows differ from declared plan")
        for field, filename in [("run_wrapper_sha256", "run_3d_inheritance_control.py"),
                                ("campaign_wrapper_sha256", "run_3d_inheritance_campaign.py")]:
            if digest(root/"source_snapshot"/filename) != root_receipt[field]:
                raise ValueError("Frozen campaign code differs from its receipt")
    runs = []
    identities = set()
    for row in rows:
        rp = safe_path(root, row["receipt"])
        npz = safe_path(root, row["npz"])
        receipt = json.loads(rp.read_text())
        expected_hash = row.get("npz_sha256", receipt.get("frames_npz_sha256"))
        if not expected_hash or digest(npz) != expected_hash:
            raise ValueError(f"Missing or incorrect raw-frame digest: {npz}")
        if row.get("receipt_sha256") and digest(rp) != row["receipt_sha256"]:
            raise ValueError(f"Incorrect run-receipt digest: {rp}")
        if not receipt.get("status", "").startswith("completed_"):
            raise ValueError(f"Run is not declared completed: {rp}")
        if receipt.get("source_commit") != SOURCE_PIN:
            raise ValueError("Unexpected author source revision")
        for key in ["condition", "lineage", "seed", "steps_per_sample"]:
            if key in receipt and receipt[key] != row.get(key):
                raise ValueError(f"Campaign/run metadata mismatch: {key}")
        if "plan" in root_receipt:
            if receipt["wrapper_sha256"] != root_receipt["run_wrapper_sha256"]:
                raise ValueError("Run wrapper differs from frozen campaign source")
            for name, expected in receipt["source_sha256"].items():
                if digest(safe_path(root/"source_snapshot"/"author",name)) != expected:
                    raise ValueError("Frozen author source differs from run receipt")
            if digest(root/"input_reference_receipt.json") != receipt["input_reference_receipt_sha256"]:
                raise ValueError("Input reference receipt differs from run record")
        n = receipt["monomers_per_copy"]
        kb = receipt["kb_per_monomer"]
        nm = receipt["monomer_size_nm"]
        if n != 1620 or kb != 2.5 or nm != 50:
            raise ValueError("This source control requires 1620 beads/copy, 2.5 kb/bead and 50 nm/unit")
        steps = int(receipt["steps_per_sample"])
        identity = (row["condition"], int(row["lineage"]), row.get("seed"), steps)
        if identity in identities:
            raise ValueError(f"Duplicate run identity: {identity}")
        identities.add(identity)
        with np.load(npz, allow_pickle=False) as z:
            arrays = {key: z[key].copy() for key in
                      ["positions", "nominal_time_min", "source_lookup_time_min", "forks"]}
            for key in ["md_time_ps", "energy_kbt_per_particle"]:
                if key in z:
                    arrays[key] = z[key].copy()
        p = arrays["positions"]
        t = arrays["nominal_time_min"]
        source_t = arrays["source_lookup_time_min"]
        forks = arrays["forks"]
        expected = expected_schedule(receipt["input_frames"], receipt["save_every"])
        if p.shape != (len(expected), 2 * n, 3) or not np.isfinite(p).all():
            raise ValueError(f"Invalid positions or saved frame count: {npz}")
        if t.shape != expected.shape or not np.allclose(t, expected, rtol=0, atol=1e-12):
            raise ValueError(f"Saved nominal schedule differs from source: {npz}")
        if source_t.shape != expected.shape or not np.isfinite(source_t).all() or np.any(np.diff(source_t) < 0):
            raise ValueError("Invalid native source lookup timestamps")
        if "md_time_ps" in arrays:
            engine_t = arrays["md_time_ps"]
            if engine_t.shape != expected.shape or not np.isfinite(engine_t).all() or np.any(np.diff(engine_t) <= 0):
                raise ValueError("Invalid or non-increasing MD engine clock")
        if "energy_kbt_per_particle" in arrays:
            energy = arrays["energy_kbt_per_particle"]
            if energy.shape != (len(expected),2) or not np.isfinite(energy).all():
                raise ValueError("Invalid or non-finite saved energies")
        if forks.shape != (len(expected), 2) or not np.issubdtype(forks.dtype, np.integer):
            raise ValueError("Invalid fork shape/dtype")
        if np.any(forks < 0) or np.any(forks >= n) or np.any(forks[:, 0] > forks[:, 1]):
            raise ValueError("Require sorted native fork indices in [0, N)")
        distances = {d: distances_by_center(p[:, :n], d, kb, nm) for d in [20, 40, 80]}
        run = dict(row=row, receipt=receipt, arrays=arrays, distances=distances,
                   raw_npz_sha256=digest(npz), receipt_sha256=digest(rp),
                   label=f"L{int(row['lineage'])} {row['condition']} / {steps} steps",
                   steps=steps)
        runs.append(run)
    return root_receipt, runs


def write_csv(path, rows):
    with Path(path).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def reference_pair(runs):
    """Predeclared visual selection: lineage 1, minimum steps for each generation."""
    pair = []
    for condition in ["generation_01", "generation_21"]:
        candidates = [r for r in runs if r["row"]["lineage"] == 1 and r["row"]["condition"] == condition]
        if not candidates:
            raise ValueError(f"Missing predeclared lineage-1 visual control: {condition}")
        pair.append(min(candidates, key=lambda r: r["steps"]))
    return pair


def plot_outputs(runs, out, animate=True):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter
    from matplotlib.ticker import MaxNLocator

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "savefig.dpi": 160})
    colors = {"generation_01": "#246baf", "generation_21": "#d56a32"}
    levels = sorted({r["steps"] for r in runs})
    styles = ["-", "--", ":", "-."]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
    used = set()
    for run in runs:
        condition = run["row"]["condition"]
        key = (condition, run["steps"])
        label = f"Generation {int(condition[-2:])}, {run['steps']} steps/sample" if key not in used else None
        for ax, separation in zip(axes, [20, 40, 80]):
            ax.plot(run["arrays"]["nominal_time_min"], run["distances"][separation].mean(axis=1),
                    color=colors.get(condition, "#444444"),
                    ls=styles[levels.index(run["steps"]) % len(styles)], alpha=.75, lw=1.3,
                    label=label if separation == 20 else None)
            ax.set(title=f"{separation}-kb endpoint distance", xlabel="Nominal source time (min)",
                   ylabel="Mean Euclidean distance (nm)")
            ax.grid(alpha=.2)
        used.add(key)
    axes[0].legend(fontsize=8)
    fig.suptitle("Original 3D forces with accelerated event schedule — descriptive realizations")
    fig.savefig(out / "distance_traces.png")
    fig.savefig(out / "distance_traces.pdf")
    plt.close(fig)

    pair = reference_pair(runs)
    fig, axes = plt.subplots(2, 1, figsize=(12, 6), sharex=True, layout="constrained")
    genome = np.arange(1620) * 2.5
    for ax, idx, name in zip(axes, [0, -1], ["First saved frame", "Last saved frame"]):
        for run in pair:
            ax.plot(genome, run["distances"][40][idx], lw=.8, alpha=.8,
                    color=colors[run["row"]["condition"]],
                    label=f"Generation {int(run['row']['condition'][-2:])}; t={run['arrays']['nominal_time_min'][idx]:.3f}")
        ax.set(title=f"{name}: lineage 1; individual 40-kb windows", ylabel="Distance (nm)")
        ax.legend(fontsize=9, ncol=2)
        ax.grid(alpha=.2)
    axes[-1].set_xlabel("Genomic midpoint (kb; circular copy 0)")
    fig.suptitle("No smoothing; each distance is between genomic midpoint ±20 kb")
    fig.savefig(out / "genomic_40kb_profiles.png")
    fig.savefig(out / "genomic_40kb_profiles.pdf")
    plt.close(fig)

    # Axes limits come only from the physical primary copy and represented
    # daughter arcs, never the unreplicated ghost-bead coordinates.
    def physical_positions(run, idx):
        p = run["arrays"]["positions"][idx] * .05
        lo, hi = run["arrays"]["forks"][idx]
        daughter_ids = np.r_[np.arange(hi + 1, 1620), np.arange(lo)]
        daughter = p[1620 + daughter_ids]
        return p[:1620], daughter, p[[lo, hi]]

    allp = []
    for run in pair:
        for idx in range(len(run["arrays"]["positions"])):
            primary, daughter, _ = physical_positions(run, idx)
            allp.extend([primary, daughter])
    allp = np.concatenate(allp)
    low, high = allp.min(axis=0), allp.max(axis=0)
    pad = np.maximum(.05, .05 * (high - low))

    def draw_geometry(ax, run, idx):
        p, d, f = physical_positions(run, idx)
        p = np.vstack([p, p[0]])
        ax.plot(*p.T, lw=.65, alpha=.85, color="#246baf", label="Primary copy")
        if len(d):
            ax.plot(*d.T, lw=1.5, color="#d56a32", label="Replicated daughter arc")
        ax.scatter(*f.T, marker="^", s=18, color="#9a174b", label="Forks")
        ax.set(xlim=(low[0]-pad[0], high[0]+pad[0]),
               ylim=(low[1]-pad[1], high[1]+pad[1]),
               zlim=(low[2]-pad[2], high[2]+pad[2]),
               xlabel="x (µm)", ylabel="y (µm)", zlabel="z (µm)")
        ax.set_box_aspect(np.maximum(high-low+2*pad, .1), zoom=.72)
        for axis in [ax.xaxis, ax.yaxis, ax.zaxis]:
            axis.set_major_locator(MaxNLocator(2 if axis is not ax.zaxis else 3))
            axis.label.set_fontsize(8)
        ax.tick_params(labelsize=7, pad=1)
        ax.xaxis.labelpad = 4
        ax.yaxis.labelpad = 4
        ax.zaxis.labelpad = 12
        ax.view_init(elev=15, azim=35)
        ax.set_title(f"Generation {int(run['row']['condition'][-2:])}; nominal t={run['arrays']['nominal_time_min'][idx]:.3f} min", fontsize=10)

    fig = plt.figure(figsize=(10, 10))
    fig.subplots_adjust(top=.9, bottom=.07, left=.03, right=.97, hspace=.25, wspace=.1)
    for k, (idx, run) in enumerate([(0,pair[0]),(0,pair[1]),(-1,pair[0]),(-1,pair[1])]):
        ax = fig.add_subplot(2, 2, k+1, projection="3d")
        draw_geometry(ax, run, idx)
        if k == 0:
            handles, labels = ax.get_legend_handles_labels()
    fig.suptitle("Lineage 1: first and last saved configurations\nOriginal chromosome forces; accelerated schedule; ghost beads omitted")
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=9)
    fig.savefig(out / "chromosome_geometry.png")
    fig.savefig(out / "chromosome_geometry.pdf")
    plt.close(fig)

    animation_status = "not requested"
    if animate and all(np.array_equal(pair[0]["arrays"]["nominal_time_min"], r["arrays"]["nominal_time_min"]) for r in pair):
        fig = plt.figure(figsize=(8, 6))
        fig.subplots_adjust(top=.82, bottom=.08, left=.03, right=.97, wspace=.1)
        axes = [fig.add_subplot(1, 2, j+1, projection="3d") for j in range(2)]
        fig.suptitle("Actual saved configurations, lineage 1\nAccelerated source schedule — playback speed is arbitrary", fontsize=11)
        def update(idx):
            for ax, run in zip(axes, pair):
                ax.clear()
                draw_geometry(ax, run, idx)
        animation = FuncAnimation(fig, update, frames=len(pair[0]["arrays"]["positions"]), interval=300)
        animation.save(out / "chromosome_pair.gif", writer=PillowWriter(fps=3))
        plt.close(fig)
        animation_status = "saved actual frame pair at 3 fps; no interpolation"
    return animation_status


def analyze(campaign, output, animate=True):
    root = Path(campaign).resolve()
    out = Path(output).resolve()
    if out.exists():
        raise ValueError("Require a new analysis output directory")
    root_receipt, runs = load_campaign(root)
    reference_pair(runs)  # Fail before writing if visual controls are absent.
    out.mkdir(parents=True)
    frame_rows, run_summaries = [], []
    for run in runs:
        row, r, a = run["row"], run["receipt"], run["arrays"]
        per_scale = {}
        for separation, values in run["distances"].items():
            means = values.mean(axis=1)
            per_scale[str(separation)] = dict(first_frame_mean_nm=float(means[0]),
                                            last_frame_mean_nm=float(means[-1]),
                                            all_saved_frame_mean_nm=float(means.mean()))
            for i, t in enumerate(a["nominal_time_min"]):
                frame_rows.append(dict(condition=row["condition"], lineage=row["lineage"],
                    seed=row.get("seed"), steps_per_sample=run["steps"], frame=i,
                    nominal_time_min=float(t), source_lookup_time_min=float(a["source_lookup_time_min"][i]),
                    separation_kb=separation, mean_euclidean_distance_nm=float(means[i]),
                    min_distance_nm=float(values[i].min()), max_distance_nm=float(values[i].max()),
                    fork_lower=int(a["forks"][i,0]), fork_upper=int(a["forks"][i,1])))
        run_summaries.append(dict(condition=row["condition"], lineage=row["lineage"], seed=row.get("seed"),
            steps_per_sample=run["steps"], saved_frames=len(a["positions"]),
            source_commit=r["source_commit"], raw_npz=row["npz"], raw_npz_sha256=run["raw_npz_sha256"],
            run_receipt=row["receipt"], run_receipt_sha256=run["receipt_sha256"],
            all_coordinates_finite=True, distance_summary=per_scale,
            wall_seconds=r.get("wall_seconds")))
    write_csv(out / "frame_observables.csv", frame_rows)
    group_rows = []
    for condition, steps in sorted({(r["condition"],r["steps_per_sample"]) for r in run_summaries}):
        selected = [r for r in run_summaries if r["condition"] == condition and r["steps_per_sample"] == steps]
        for separation in [20,40,80]:
            first = np.array([r["distance_summary"][str(separation)]["first_frame_mean_nm"] for r in selected])
            last = np.array([r["distance_summary"][str(separation)]["last_frame_mean_nm"] for r in selected])
            group_rows.append(dict(condition=condition,steps_per_sample=steps,realizations=len(selected),
                separation_kb=separation,first_frame_mean_among_runs_nm=float(first.mean()),
                last_frame_mean_among_runs_nm=float(last.mean()),
                mean_last_minus_first_nm=float(np.mean(last-first)),
                last_frame_min_among_runs_nm=float(last.min()),
                last_frame_max_among_runs_nm=float(last.max())))
    write_csv(out / "descriptive_group_means.csv",group_rows)
    animation_status = plot_outputs(runs, out, animate=animate)
    summary = dict(schema_version=1, generated_utc=datetime.now(timezone.utc).isoformat(),
        status="descriptive_authenticated_3d_execution_controls", campaign_receipt_sha256=digest(root/"receipt.json"),
        analysis_code_sha256=digest(__file__), runs=run_summaries,
        descriptive_groups=group_rows,
        saved_frames_total=sum(r["saved_frames"] for r in run_summaries),
        all_coordinates_finite=True, animation=animation_status,
        observation="For each frame and genomic midpoint, norm(r[g+offset]-r[g-offset])*50 nm; offsets 4/8/16 at 2.5 kb/bead; arithmetic mean over all copy-0 midpoints.",
        limitations=["Accelerated nominal source schedule; no calibrated physical-time interpretation",
            "Short runs do not establish polymer equilibration or timestep/dynamical convergence",
            "No biological or equilibrium confidence intervals: saved frames and genomic windows are correlated",
            "Generation 1 versus 21 changes inherited SMC state; a shared RNG seed does not isolate a causal inheritance effect",
            "Generation 21 means inherited 1D SMC positions after 20 generations; each 3D conformation is freshly initialized",
            "Changing steps/sample tests polymer relaxation versus the source clock, not integrator timestep convergence",
            "Copy-0 global means and profiles are execution diagnostics, not matched published local fork-relative ensemble observables",
            "Original soft excluded volume permits crossings and contains no explicit twist/writhe or GapR",
            "First saved frame is not a zero-time reference ensemble",
            "50 nm/unit is an explicit source-driver convention; published per-panel spatial calibration remains unresolved"])
    summary["artifacts"] = {p.name: digest(p) for p in sorted(out.iterdir()) if p.is_file()}
    (out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--no-animation", action="store_true")
    args = p.parse_args()
    result = analyze(args.input, args.output, animate=not args.no_animation)
    print(json.dumps({k: result[k] for k in ["status", "saved_frames_total", "all_coordinates_finite"]}, indent=2))
