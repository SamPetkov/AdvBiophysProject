"""Inferred local-extension targets from the recomputed deposited MaxEnt ensemble.

Source: Reproduction/results/20261109/raw_ensembles/Full_MaxEnt_correct_oridist_{t}.npz,
array `mean_local_extensions_different_n` (6 x 810): index j -> half-window d=j+1 bins,
i.e. endpoint separation 20*(j+1) kb; columns 0..404 copy 1, 405..809 copy 2; bin i
(zero-based) sits 10*i kb from ori on the right arm (ori at i=0).
Relative extension = mean distance at t / mean distance at t=0 - 1 (Harju Eq. 3-4).

Coordinates: x = genomic distance from ori along an arm (kb). Right arm: x = 10*i.
Left arm: x = 10*(405-i). Fork: last replicated bin n = mean_forks[0]-1, fork at
x_f = 10*(n+0.5) on both arms (source data are symmetric by construction).
"""
from __future__ import annotations

import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
ENS = ROOT / "Reproduction/results/20261109/raw_ensembles"
TIMES = (0, 10, 30, 45, 60, 75)
NBIN = 405
BIN_KB = 10.0
SCALE_INDEX = {20: 0, 40: 1, 60: 2, 80: 3, 100: 4, 120: 5}
NEAR = (25.0, 105.0)   # window-centre distance ahead of fork, kb (declared)
FAR = (195.0, 305.0)


def load(model: str = "Full_MaxEnt_correct_oridist"):
    files = {t: np.load(ENS / f"{model}_{t}.npz") for t in TIMES}
    ext = {t: files[t]["mean_local_extensions_different_n"] for t in TIMES}
    rel = {t: ext[t] / ext[0] - 1.0 for t in TIMES}
    n = {t: int(files[t]["mean_forks"][0]) - 1 for t in TIMES}
    return rel, n


def fork_kinematics(n: dict):
    """Fork position x_f(t) = 10*(n+0.5) kb at observed times; initiation from a linear fit."""
    ts = np.array([t for t in TIMES if t > 0], float)
    xs = np.array([BIN_KB * (n[int(t)] + 0.5) for t in ts])
    v, b = np.polyfit(ts[1:], xs[1:], 1)           # 30-75 min
    t_init = -b / v
    return np.r_[t_init, ts], np.r_[0.0, xs], float(v), float(t_init)


def arm_profile(rel_t: np.ndarray, n_t: int, scale_kb: int, arm: str):
    """Return x (kb from ori), copy-averaged E, and a fully-ahead/fully-behind label."""
    j = SCALE_INDEX[scale_kb]
    d = j + 1
    c1, c2 = rel_t[j, :NBIN], rel_t[j, NBIN:]
    E = 0.5 * (c1 + c2)
    if arm == "right":
        idx = np.arange(0, NBIN)
        x = BIN_KB * idx
    else:
        idx = np.arange(1, NBIN)
        x = BIN_KB * (NBIN - idx)
    xf = BIN_KB * (n_t + 0.5)
    half = BIN_KB * d
    ahead = (x - half) > xf
    behind = (x + half) < xf
    # keep each arm's own half of the chromosome (x <= 2025)
    keep = x <= BIN_KB * NBIN / 2
    return x[keep], E[idx][keep], ahead[keep], behind[keep], xf


def targets(scales=(20, 40, 80), times=(10, 30, 45, 60, 75)):
    """Long-form records with contrasts relative to the far-ahead band of the same profile."""
    rel, n = load()
    recs = []
    for t in times:
        for s in scales:
            for arm in ("right", "left"):
                x, E, ahead, behind, xf = arm_profile(rel[t], n[t], s, arm)
                xi = x - xf
                farmask = ahead & (xi >= FAR[0]) & (xi <= FAR[1])
                far = float(E[farmask].mean()) if farmask.any() else np.nan
                for xk, Ek, a, bh, xik in zip(x, E, ahead, behind, xi):
                    if not (a or bh):
                        continue
                    recs.append(dict(time=t, scale=s, arm=arm, x=float(xk), xi=float(xik),
                                     side="ahead" if a else "behind", E=float(Ek),
                                     far=far, R=float(Ek - far) if np.isfinite(far) else np.nan))
    return recs, n
