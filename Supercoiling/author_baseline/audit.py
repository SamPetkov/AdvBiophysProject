"""Audit author HDF5 schema/time/indexing and export one exact adapter slice.

An accepted slice establishes only observed positional continuity; no saved
HDF5 field identifies binding episodes, so single-molecule identity is unknown.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import h5py
import numpy as np


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from author_adapter import convert_arrays, load_author_h5


def inspect(path: Path, label: str, output_dir: Path, n: int = 1620) -> dict:
    with h5py.File(path, "r") as handle:
        data = {key: handle[key][:] for key in ("l_sites", "r_sites", "forks", "ts")}
        schema = {key: {"shape": list(handle[key].shape), "dtype": str(handle[key].dtype),
                        "attrs": dict(handle[key].attrs)} for key in data}
        attrs = dict(handle.attrs)
    left, right, forks, ts = (data[k] for k in ("l_sites", "r_sites", "forks", "ts"))
    f = np.sort(forks, axis=1)
    nsteps, nslots = left.shape
    if not (right.shape == (nsteps, nslots) and forks.shape == (nsteps, 2)
            and ts.shape == (nsteps,) and np.all(np.isfinite(ts))
            and np.all(np.diff(ts) > 0)):
        raise ValueError("Malformed schema/time")
    for sites in (left, right):
        if not np.issubdtype(sites.dtype, np.integer) or not np.all((sites >= -1) & (sites < 2 * n)):
            raise ValueError("Sites violate author -1/parent/daughter encoding")
    inconsistent_pair = (left < 0) != (right < 0)
    if inconsistent_pair.any():
        raise ValueError("Left/right bound status inconsistent")
    if not (np.all(forks >= 0) and np.all(forks < n) and np.all(forks[:, 0] >= forks[:, 1])
            and np.all(np.diff(forks[:, 0]) <= 0) and np.all(np.diff(forks[:, 1]) >= 0)):
        raise ValueError("Fork indices/order inconsistent")
    invalid_daughters = {}
    jumps = {}
    for leg, sites in (("left", left), ("right", right)):
        # The second copy has no sites in the unreplicated interval.
        invalid_daughters[leg] = int(np.sum((sites >= n) &
            (sites - n >= f[:, 0, None]) & (sites - n <= f[:, 1, None])))
        same_copy_bound = (sites[:-1] >= 0) & (sites[1:] >= 0) & (sites[:-1] // n == sites[1:] // n)
        delta_linear = np.abs(np.diff(sites, axis=0))
        delta = np.minimum(delta_linear, n - delta_linear)
        jumps[leg] = {
            "bound_to_bound_same_copy_circular_steps_over_10_beads": int(np.sum(same_copy_bound & (delta > 10))),
            "largest_bound_to_bound_same_copy_circular_jump_beads": int(delta[same_copy_bound].max()),
            "warning": "Circular shortest distance excludes origin-wrap jumps. Jump screen only; small jumps cannot prove no hidden detach/rebind.",
        }
    if any(invalid_daughters.values()):
        raise ValueError("Second-copy leg found in unreplicated interval")
    # Reproduce default-t0 failure explicitly; never extend data backwards.
    try:
        load_author_h5(path, smc_index=0, leg="right", fork_side="left", duration_min=1)
        default_t0 = "unexpectedly_accepted"
    except ValueError as exc:
        default_t0 = str(exc)
    frames = 60
    selected = None
    # Favor a short prefix with both legs observed bound and one head in the
    # model's 320-kb domain; do not claim that this proves episode continuity.
    for start in range(0, min(600, nsteps - frames), frames):
        end = start + frames
        for leg, sites in (("right", right), ("left", left)):
            for fork_side in ("left", "right"):
                for slot in range(nslots):
                    s = sites[start:end, slot]
                    if not np.all((s > f[start:end, 0]) & (s < f[start:end, 1]) & (s < n)):
                        continue
                    distance = (s - f[start:end, 0]) if fork_side == "left" else (f[start:end, 1] - s)
                    if not np.all((distance * 4050 / n >= 8) & (distance * 4050 / n <= 300)):
                        continue
                    if np.abs(np.diff(s)).max() > 2:
                        continue
                    t0 = float(ts[start])
                    duration = float(ts[end - 1] - t0)
                    kwargs = {"smc_index": slot, "leg": leg, "fork_side": fork_side,
                              "n_parent_beads": n, "genome_kb": 4050.,
                              "time_zero_min": t0, "duration_min": duration,
                              "max_step_speed_kb_min": 1000.0}
                    head = load_author_h5(path, **kwargs)
                    selected = {"start_index": start, "stop_index_exclusive": end,
                                "original_smc_slot": slot, "adapter_options_full_h5": kwargs,
                                "head_distance_kb_range": [float(head.head_kb.min()), float(head.head_kb.max())],
                                "head_time_min_range": [float(head.time_min.min()), float(head.time_min.max())]}
                    break
                if selected:
                    break
            if selected:
                break
        if selected:
            break
    if not selected:
        raise ValueError("No positional test slice found within bounded search")
    start, end, slot = selected["start_index"], selected["stop_index_exclusive"], selected["original_smc_slot"]
    raw_slice = {"ts": ts[start:end].tolist(),
                 "l_sites": left[start:end, slot:slot + 1].tolist(),
                 "r_sites": right[start:end, slot:slot + 1].tolist(),
                 "forks": forks[start:end].tolist()}
    fixture_options = dict(selected["adapter_options_full_h5"], smc_index=0)
    fixture_head = convert_arrays(np.array(raw_slice["ts"]), np.array(raw_slice["l_sites"]),
                                 np.array(raw_slice["r_sites"]), np.array(raw_slice["forks"]),
                                 **fixture_options)
    source_hash = hashlib.sha256(path.read_bytes()).hexdigest()
    fixture = {
        "label": label, "origin_hdf5_filename": path.name,
        "origin_hdf5_sha256": source_hash,
        "selection": selected,
        "adapter_options": fixture_options,
        "binding_episode_identity": "unknown_not_emitted_by_upstream",
        "continuity_claim": "observed_positions_only",
        "time_unit": "minutes_from_author_rate_and_writer_code",
        "note": "Exact contiguous row slice and exact one-column projection; original slot number retained above. No resampling or imputation.",
        "arrays": raw_slice,
        "expected_head_kb": fixture_head.head_kb.tolist(),
        "expected_time_min": fixture_head.time_min.tolist(),
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    fixture_path = output_dir / (label + "_adapter_fixture.json")
    fixture_path.write_text(json.dumps(fixture, indent=2) + "\n", encoding="utf-8", newline="\n")
    complete = np.flatnonzero(forks[:, 0] == forks[:, 1])
    report = {
        "label": label, "filename": path.name, "sha256": source_hash,
        "schema": schema, "root_attrs": attrs,
        "n_parent_beads": n, "genome_kb": 4050., "kb_per_bead": 4050 / n,
        "time": {"units": "minutes", "first": float(ts[0]), "last": float(ts[-1]),
                 "min_delta": float(np.diff(ts).min()), "max_delta": float(np.diff(ts).max()),
                 "mean_delta": float(np.diff(ts).mean()),
                 "sampling": "event-triggered; ts are not an exact uniform grid"},
        "forks": {"native_order": "decreasing-left-moving fork first, increasing-right-moving fork second",
                  "first": forks[0].tolist(), "last": forks[-1].tolist(),
                  "first_complete_frame": int(complete[0]) if complete.size else None,
                  "first_complete_time_min": float(ts[complete[0]]) if complete.size else None,
                  "adapter_interval": "sort(forks); strictly between sorted boundaries is unreplicated parent"},
        "inconsistent_bound_pairs": int(inconsistent_pair.sum()),
        "invalid_daughter_sites": invalid_daughters,
        "observed_jump_audit": jumps,
        "identity": "Slots are reused after detach/rebind. Binding episodes cannot be established from snapshots alone.",
        "default_t0_adapter_result": default_t0,
        "tested_adapter_slice": selected,
        "fixture": {"filename": fixture_path.name,
                    "sha256": hashlib.sha256(fixture_path.read_bytes()).hexdigest(),
                    "size_bytes": fixture_path.stat().st_size},
    }
    (output_dir / (label + "_audit.json")).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--label", required=True)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    if not args.label.replace("_", "").isalnum():
        raise ValueError("Label must be alphanumeric/underscores")
    print(json.dumps(inspect(args.file, args.label, args.output_dir), indent=2))


if __name__ == "__main__":
    main()
