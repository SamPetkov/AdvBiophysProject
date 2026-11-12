"""Bounded, equally-spaced fixed-link ring sampling with independent chains.

The prescribed material controls are dimensionless. Neither Monte Carlo moves
nor the L/4 chord represent a biological clock or Harju's 40-kb distance.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import time

import numpy as np
import numba

from closed_domain import polygon, writhe, bending_energy_kbt, minimum_clearance
from fast_closed_domain import advance

ROOT = Path(__file__).resolve().parent
FIELDS = ["writhe", "energy_kbt", "bending_energy_kbt", "rg", "mean_chord_quarter"]
CONDITIONS = {
    "baseline": dict(A=.1, C=.2, actual_link=2, natural_shift=0.),
    "preferred_twist": dict(A=.1, C=.2, actual_link=2, natural_shift=2.),
    "stiffness": dict(A=.175, C=.2 * 120 / 90, actual_link=2, natural_shift=0.),
    "combined": dict(A=.175, C=.2 * 120 / 90, actual_link=2, natural_shift=2.),
}
INITIAL_LOADS = [-2., 0., 2., 4.]


def circle(n):
    t = np.arange(n) * (2 * np.pi / n)
    p = np.column_stack((np.cos(t), np.sin(t), np.zeros(n)))
    return p / polygon(p)[2].sum()


def proposals(rng, n, steps, angle_scale=1.):
    """State-independent cyclic-arc and symmetric-angle mixture."""
    starts = rng.integers(0, n, steps)
    local = rng.random(steps) < .5
    local_span = rng.integers(2, min(8, n - 2) + 1, steps)
    global_span = rng.integers(2, n - 1, steps)
    spans = np.where(local, local_span, global_span)
    bounds = np.asarray([.2, .6, 1.2])[rng.choice(3, steps, p=[.4, .4, .2])]
    angles = rng.uniform(-1., 1., steps) * bounds * angle_scale
    logu = np.log(np.maximum(rng.random(steps), np.finfo(float).tiny))
    return starts, spans, angles, logu


def run_stage(p, material, rng, requested, args, deadline):
    blocks, saved, geometries = [], [], []
    completed = 0
    counts = np.zeros(2, dtype=np.int64)
    delta = material["actual_link"] - material["natural_shift"]
    # Calls are bounded in fixed chunks; no clock checks influence accepted
    # proposals within a completed chunk. A partial run is marked incomplete.
    while completed < requested and time.monotonic() < deadline:
        count = min(args["chunk"], requested - completed)
        p, draws, counters = advance(
            p, material["A"], material["C"], delta, args["radius"],
            *proposals(rng, len(p), count, args["angle_scale"]),
            record_stride=args["stride"], max_depth=args["max_depth"],
        )
        counts += np.asarray(counters, dtype=np.int64)[:2]
        blocks.append(np.asarray(draws))
        saved.extend(range(completed + args["stride"], completed + count + 1, args["stride"]))
        completed += count
        # Sparse actual configurations for geometric replay, not camera motion.
        geometries.append(p.copy())
    rows = np.concatenate(blocks) if blocks else np.empty((0, len(FIELDS)))
    return p, rows, np.asarray(saved, dtype=np.int64), counts, geometries, completed


def run_case(spec):
    n, condition, chain = spec["vertices"], spec["condition"], spec["chain"]
    args = spec["args"]
    out = Path(spec["output"])
    out.mkdir(parents=True, exist_ok=False)
    begin = time.monotonic()
    # Wall cap is shared by every job in a campaign, including queued jobs.
    deadline = spec["deadline"]
    p = circle(n)
    lengths = polygon(p)[2]
    initial_seed = 2026111000 + 100 * n + chain
    production_seed = initial_seed + 100000 * (list(CONDITIONS).index(condition) + 1)
    initial_rng = np.random.default_rng(initial_seed)
    warm_rng, production_rng = [np.random.default_rng(s) for s in
                                np.random.SeedSequence(production_seed).spawn(2)]
    prep_material = dict(A=.1, C=.2, actual_link=int(INITIAL_LOADS[chain]), natural_shift=0.)
    p, _, _, prep_counts, _, prep_done = run_stage(p, prep_material, initial_rng, args["prepare"], args, deadline)
    dispersed = p.copy()
    material = CONDITIONS[condition]
    p, warm, warm_steps, warm_counts, _, warm_done = run_stage(p, material, warm_rng, args["warmup"], args, deadline)
    postwarm = p.copy()
    p, draws, steps, counts, frames, done = run_stage(p, material, production_rng, args["production"], args, deadline)
    L = float(lengths.sum())
    final_wr = writhe(p)
    final_eb = bending_energy_kbt(p, material["A"])
    final_total = final_eb + 2 * np.pi**2 * material["C"] / L * (
        material["actual_link"] - material["natural_shift"] - final_wr)**2
    geometry = dict(max_bond_error=float(np.max(np.abs(polygon(p)[2] - lengths))),
                    final_clearance=float(minimum_clearance(p)),
                    final_reference_writhe=final_wr, final_reference_energy=final_total)
    geometry["reference_writhe_error"] = float(abs(draws[-1, 0] - final_wr)) if len(draws) else None
    geometry["reference_energy_error"] = float(abs(draws[-1, 1] - final_total)) if len(draws) else None
    invariant_pass = geometry["max_bond_error"] < 1e-10 and geometry["final_clearance"] > 2 * args["radius"]
    if len(draws):
        invariant_pass &= geometry["reference_writhe_error"] < 1e-9 and geometry["reference_energy_error"] < 1e-8
    arrays = dict(draws=draws, steps=steps, warmup=warm, warmup_steps=warm_steps,
                  circle=circle(n), dispersed=dispersed, postwarm=postwarm, final=p,
                  frames=np.asarray(frames), frame_steps=np.arange(1, len(frames)+1)*args["chunk"])
    np.savez_compressed(out / "chain.npz", **arrays)
    receipt = dict(vertices=n, condition=condition, chain=chain, material=material,
                   initial_preparation_load=INITIAL_LOADS[chain], initial_seed=initial_seed,
                   production_seed=production_seed, fields=FIELDS,
                   prepare_completed=prep_done, warmup_completed=warm_done,
                   production_completed=done, retained_draws=len(draws),
                   prepare_counters=prep_counts.tolist(), warmup_counters=warm_counts.tolist(),
                   production_counters=counts.tolist(),
                   counter_order=["accepted", "sweep_rejected"],
                   geometry=geometry, invariant_pass=bool(invariant_pass),
                   completed=bool(prep_done == args["prepare"] and warm_done == args["warmup"] and done == args["production"]),
                   wall_seconds=time.monotonic()-begin,
                   npz_sha256=hashlib.sha256((out / "chain.npz").read_bytes()).hexdigest())
    (out / "receipt.json").write_text(json.dumps(receipt, indent=2)+"\n")
    return receipt


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--vertices", nargs="+", type=int, default=[48, 96])
    ap.add_argument("--conditions", nargs="+", choices=list(CONDITIONS), default=list(CONDITIONS))
    ap.add_argument("--chains", type=int, default=4)
    ap.add_argument("--prepare", type=int, default=5000)
    ap.add_argument("--warmup", type=int, default=30000)
    ap.add_argument("--production", type=int, default=100000)
    ap.add_argument("--stride", type=int, default=50)
    ap.add_argument("--chunk", type=int, default=1000)
    ap.add_argument("--max-depth", type=int, default=6)
    ap.add_argument("--angle-scale", type=float, default=1.)
    ap.add_argument("--radius", type=float, default=.0015)
    ap.add_argument("--max-seconds", type=float, default=600.)
    ap.add_argument("--workers", type=int, default=4)
    ns = ap.parse_args()
    if not 1 <= ns.max_seconds <= 600 or not 1 <= ns.workers <= 4 or not 1 <= ns.chains <= 4:
        raise ValueError("Bounded campaign requires <=600 seconds, <=4 workers and <=4 chains")
    if any(n < 16 or n % 4 for n in ns.vertices):
        raise ValueError("Use >=16 vertices divisible by four for the declared chord")
    if ns.chunk % ns.stride or any(x < 0 or x % ns.chunk for x in [ns.prepare, ns.warmup, ns.production]):
        raise ValueError("Stage sizes must be chunk multiples; chunk must be a stride multiple")
    if ns.production <= 0 or not 0 < ns.angle_scale <= 2. or not 0 <= ns.max_depth <= 10:
        raise ValueError("Invalid run size or proposal setting")
    if ns.output.exists():
        raise FileExistsError("Use a fresh campaign output directory")
    # Warm up numba before timing or forking; the first run still records its
    # separately measured compilation time. Kernels use no global RNG.
    compile_start = time.monotonic()
    p = circle(16)
    advance(p, .1, .2, 2., ns.radius, *proposals(np.random.default_rng(1), 16, 2),
            record_stride=1, max_depth=ns.max_depth)
    compile_seconds = time.monotonic() - compile_start
    ns.output.mkdir(parents=True)
    args = {k:v for k,v in vars(ns).items() if k not in ["output", "conditions", "vertices"]}
    start = time.monotonic()
    record = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                  base_commit="364e2fe5fd6d5b5df01fc88ac12aee5f57ca13b3",
                  command=sys.argv, python=sys.version, numpy=np.__version__, numba=numba.__version__, platform=platform.platform(),
                  source_sha256={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                                  for name in ["fast_closed_domain.py", "closed_domain.py", "run_sampling_campaign.py"]},
                  parameters=args, vertices=ns.vertices, conditions=ns.conditions,
                  compile_seconds=compile_seconds, runs=[],
                  scope="Dimensionless fixed-link unknotted-polygon sampling; prescribed material perturbations, no calibrated GapR, chromosome or physical time")
    def save():
        (ns.output/"receipt.json").write_text(json.dumps(record, indent=2)+"\n")
    save()
    jobs = [dict(vertices=n, condition=condition, chain=chain, args=args,
                 output=str((ns.output/f"n{n}_{condition}_chain{chain}").resolve()),
                 deadline=start+ns.max_seconds)
            for n in ns.vertices for condition in ns.conditions for chain in range(ns.chains)]
    with ProcessPoolExecutor(max_workers=ns.workers) as pool:
        futures = {pool.submit(run_case, spec): spec for spec in jobs}
        for future in as_completed(futures):
            try:
                result = future.result()
            except Exception as exc:
                spec = futures[future]
                result = dict(vertices=spec["vertices"],condition=spec["condition"],chain=spec["chain"],
                              completed=False,error=repr(exc))
            record["runs"].append(result)
            record["wall_seconds"] = time.monotonic()-start
            save()
            print(json.dumps({k:v for k,v in result.items() if k not in ["geometry","material","fields"]}), flush=True)
    record["all_completed"] = len(record["runs"]) == len(jobs) and all(r["completed"] for r in record["runs"])
    record["all_invariants_passed"] = all(r.get("invariant_pass", False) for r in record["runs"])
    record["wall_seconds"] = time.monotonic()-start
    save()
    if not record["all_completed"] or not record["all_invariants_passed"]:
        raise SystemExit("Incomplete or invalid campaign; retained receipts must not be called converged")


if __name__ == "__main__":
    main()
