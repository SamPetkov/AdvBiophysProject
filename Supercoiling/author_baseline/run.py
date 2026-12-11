"""Short CPU run of the byte-authenticated, unchanged author Cython 1D core.

This is a source baseline, not a reproduced Figure 5 or a seeded realization
of a deposited trajectory. The upstream source reseeds NumPy at snapshots.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib
import json
import platform
from pathlib import Path
import sys
import time

import numpy as np


ROOT = Path(__file__).resolve().parent
CORES = {"default": "replicating_bacterial_bypassing",
         "fork_bypass": "replicating_bacterial_bypassing_fork_bypassing"}


def verify_source() -> list[dict]:
    manifest = json.loads((ROOT / "source_manifest.json").read_text())
    verified = []
    for entry in manifest["files"]:
        data = (ROOT / "upstream" / entry["path"]).read_bytes()
        blob_sha = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        if blob_sha != entry["git_blob_sha1"] or len(data) != entry["size"]:
            raise ValueError(f"Upstream file differs from pinned Git blob: {entry['path']}")
        verified.append({**entry, "sha256": hashlib.sha256(data).hexdigest()})
    return verified


def parameters(n: int, m: int, burnin: float, duration: float,
               sample_seconds: float) -> dict:
    # Same formulas as upstream c_crescentus + run_replicating_1D_sims.
    step_rate = 18.0 / (4050.0 / n)
    lifetime = 1200.0 / (2 * 18.0)
    off = np.ones(n) / lifetime
    ter = np.arange(n * 195 // 405, n * 205 // 405)
    off[ter] *= 100.0
    on = np.ones(n)
    on[0] = n * 0.5 / (1 - 0.5)
    on[ter] = 0.0
    return {
        "L": n, "N": m,
        "R_OFF": np.concatenate((off, off)),
        "R_ON": np.concatenate((on, on)),
        "R_EXTEND": step_rate, "R_SHRINK": 0.0,
        "R_BYPASS": 1.0 / (7.0 / 60.0 + 1.0 / step_rate),
        "R_FORK": n / 85.0 / 2.0,
        "T_MAX": duration,
        # Retain author's floor-division semantics, including FP rounding.
        "N_SNAPSHOTS": int(duration // (sample_seconds / 60.0)),
        "PROCESS_NAME": b"replicating",
        "ACTIVATION_TIMES": np.concatenate((np.linspace(0, burnin / 4, num=m), np.zeros(m))),
        "BURNIN_TIME": burnin,
    }


def encode_parameter(value):
    """Lossless compact encoding of repeated author rate arrays."""
    if isinstance(value, np.ndarray):
        flat = value.ravel()
        starts = np.r_[0, np.flatnonzero(flat[1:] != flat[:-1]) + 1]
        stops = np.r_[starts[1:], len(flat)]
        return {
            "encoding": "run_length", "shape": list(value.shape),
            "dtype": value.dtype.str,
            "sha256_c_order_bytes": hashlib.sha256(value.tobytes(order="C")).hexdigest(),
            "segments": [[int(a), int(b), flat[a].item()] for a, b in zip(starts, stops)],
        }
    return value.decode() if isinstance(value, bytes) else value


def decode_parameter(value):
    if isinstance(value, dict) and value.get("encoding") == "run_length":
        result = np.empty(int(np.prod(value["shape"])), dtype=value["dtype"])
        next_start = 0
        for start, stop, item in value["segments"]:
            if start != next_start or stop <= start or stop > len(result):
                raise ValueError("Invalid rate-array run-length segments")
            result[start:stop] = item
            next_start = stop
        if next_start != len(result):
            raise ValueError("Incomplete rate-array segments")
        result = result.reshape(value["shape"])
        if hashlib.sha256(result.tobytes(order="C")).hexdigest() != value["sha256_c_order_bytes"]:
            raise ValueError("Rate-array digest mismatch")
        return result
    return value


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=1620)
    parser.add_argument("--m", type=int, default=40)
    parser.add_argument("--burnin-min", type=float, default=10.0)
    parser.add_argument("--duration-min", type=float, default=10.0)
    parser.add_argument("--sample-seconds", type=float, default=1.0)
    parser.add_argument("--variant", choices=tuple(CORES), default="fork_bypass")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results")
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument("--compact-receipt", type=Path,
                        help="Losslessly RLE-encode an existing generated receipt; no simulation")
    args = parser.parse_args()
    if args.compact_receipt:
        receipt = json.loads(args.compact_receipt.read_text())
        receipt["parameters"] = {key: encode_parameter(np.asarray(value))
                                 if isinstance(value, list) else value
                                 for key, value in receipt["parameters"].items()}
        args.compact_receipt.write_text(json.dumps(receipt, indent=2) + "\n")
        print(f"Compacted generated receipt: {args.compact_receipt}")
        return
    files = verify_source()
    if args.verify_only:
        print(json.dumps({"pinned_files_verified": len(files), "files": files}, indent=2))
        return
    if not (args.n >= 100 and 0 < args.m < args.n / 4 and
            0 < args.burnin_min <= 340 and 0 < args.duration_min <= 80 and
            0.1 <= args.sample_seconds <= 60):
        raise ValueError("Invalid or unbounded smoke-run parameters")
    import Cython
    import h5py
    import pyximport
    pyximport.install(build_dir=str(ROOT / ".build"),
                      setup_args={"include_dirs": np.get_include()},
                      language_level=3)
    sys.path.insert(0, str(ROOT / "upstream" / "looplib_bacterial" / "looplib_bacterial"))
    core = importlib.import_module(CORES[args.variant])
    p = parameters(args.n, args.m, args.burnin_min, args.duration_min, args.sample_seconds)
    before = time.perf_counter()
    result = core.simulate(p, verbose=False)
    elapsed = time.perf_counter() - before
    if not isinstance(result, tuple) or len(result) != 4:
        raise RuntimeError("Upstream simulator reported an assertion failure")
    left, right, forks, ts = result
    if not (left.shape == right.shape == (p["N_SNAPSHOTS"], args.m * 2)
            and forks.shape == (len(ts), 2) and np.all(np.diff(ts) > 0)):
        raise RuntimeError("Unexpected upstream output shape or time ordering")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    path = args.output_dir / "source_run_1d.h5"
    if path.exists():
        raise FileExistsError(f"Choose a different --output-dir; refusing overwrite: {path}")
    with h5py.File(path, "x") as handle:
        for key, value in zip(("l_sites", "r_sites", "forks", "ts"), result):
            handle.create_dataset(key, data=value)
    serial_p = {key: encode_parameter(value) for key, value in p.items()}
    receipt = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "status": "completed_source_1d_baseline_not_Figure5_reproduction",
        "source_commit": "dc4a0d00986ea15470a25f90b1d5ffd99da72902",
        "core": CORES[args.variant], "variant": args.variant, "core_modified": False,
        "source_files": files,
        "parameters": serial_p,
        "workload_changes_from_author_driver": {
            "burnin_min": [340, args.burnin_min],
            "duration_min": [80, args.duration_min],
            "saved_trajectories": [200, 1],
            "skip_generations": [20, 0],
            "3D_polymer": "not run",
        },
        "seed": None,
        "seed_limitation": "Unmodified source calls np.random.seed() with no argument at import and after each snapshot. No fixed seed or bitwise rerun is claimed.",
        "continuity_limitation": "HDF5 columns are reusable SMC slots. No detach/rebind event log or molecular binding-episode IDs are emitted. Position continuity is not proof of one molecule.",
        "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                    "cython": Cython.__version__, "h5py": h5py.__version__,
                    "simulation_wall_seconds": elapsed},
        "hdf5": {"filename": path.name, "size_bytes": path.stat().st_size,
                 "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                 "shape_sites": list(left.shape), "first_time_min": float(ts[0]),
                 "last_time_min": float(ts[-1]),
                 "sample_delta_min_range": [float(np.diff(ts).min()), float(np.diff(ts).max())],
                 "first_forks_native_order": forks[0].tolist(),
                 "last_forks_native_order": forks[-1].tolist()},
    }
    (args.output_dir / "source_run_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({k: v for k, v in receipt.items() if k not in ("parameters", "source_files")}, indent=2))


if __name__ == "__main__":
    main()
