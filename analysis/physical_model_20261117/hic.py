"""Hi-C input handling, the authors' normalisation (SI section 2.1), fork-registered bands, and the
authors' deposited 4D-MaxEnt local extensions.

Normalisation (Harju SI 2.1): at t = 0 the map is balanced to equal column fractions 1/N; at t > 0 to
the bias-corrected target f_corr_i(t) = [f_i(t)/f_i(0)] / sum_j [f_j(t)/f_j(0)], where f are raw column
fractions; finally the matrix is rescaled to total N. The authors iterate a full-ratio update; we
iterate symmetric square-root (Sinkhorn) updates, which converge to the same balanced matrix.
Declared deviation: bins whose raw t = 0 column sum is below 0.2 of the mean (18 of 405) are masked
(excluded from balancing and from all fits); the SI does not say how such bins were handled.

Bands (as in analysis/signed_sigma_1d_20261117/data.py and its declared protocol): for window
half-width d bins (n = 20 d kb), window centre x on each arm, xi = x - x_fork,
  near   = ahead,  xi in [25, 105] kb
  far    = ahead,  xi in [195, 305] kb
  behind = behind, xi in [-300, -40] kb
  behind_near = behind, xi in [-100, -40] kb
'ahead' requires x - 10 d > x_fork, 'behind' requires x + 10 d < x_fork. x_fork = 10 (n_fork + 0.5).
"""
from __future__ import annotations

import pathlib

import numpy as np

from gnet import BIN, IDX, N, NH, x_harju

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HIC = ROOT / ".cache/4D_MaxEnt_analysis/Input_sims/crescentus_Hi-c/Data_Le_2013"
ENS = ROOT / "Reproduction/results/20261109/raw_ensembles"
TIMES = (0, 10, 30, 45, 60, 75)
HARJU_N = {0: -1, 10: 18, 30: 73, 45: 114, 60: 156, 75: 197}   # zero-based last replicated bin (receipt n)
SCALES = {20: 1, 40: 2, 80: 4}                                  # kb -> half-window d in bins
BANDS = {"near": ("ahead", 25.0, 105.0), "far": ("ahead", 195.0, 305.0),
         "behind": ("behind", -300.0, -40.0), "behind_near": ("behind", -100.0, -40.0)}
LOW_FRAC = 0.2


def load_raw(t):
    return np.loadtxt(next(HIC.glob(f"*_{t}min_overlap_before_normalization.txt")))


def valid_mask(raw0):
    c = raw0.sum(1)
    return c * N / c.sum() >= LOW_FRAC


def balance(m, target, mask, tol=1e-7, maxit=20000):
    A = np.where(mask[:, None] & mask[None, :], m, 0.0).astype(float)
    tgt = np.where(mask, target, 0.0)
    tgt = tgt / tgt.sum()
    b = np.ones(N)
    for _ in range(maxit):
        cs = (A @ b) * b
        f = cs / cs.sum()
        ratio = np.ones(N)
        ratio[mask] = tgt[mask] / f[mask]
        if np.mean(np.abs(ratio[mask] - 1.0)) < tol:
            break
        b[mask] *= np.sqrt(ratio[mask])
    else:
        raise RuntimeError("balancing did not converge")
    out = A * np.outer(b, b)
    return out * N / out.sum()


def harju_normalise(raws, mask):
    """raws: {t: raw map}; returns {t: normalised map} following SI 2.1 (t = 0 must be present)."""
    f0 = raws[0].sum(1)
    f0 = f0 / f0.sum()
    out = {}
    for t, m in raws.items():
        if t == 0:
            target = np.ones(N)
        else:
            ft = m.sum(1)
            ft = ft / ft.sum()
            target = np.where(mask, ft / np.where(mask, f0, 1.0), 0.0)
        out[t] = balance(m, target, mask)
    return out


def band_of(m, K):
    """H[i, s] = m[i, (i + s) mod N] for s = 0..K."""
    return np.stack([m[IDX, (IDX + s) % N] for s in range(K + 1)], axis=1)


def arm_windows(n_fork, d):
    xf = BIN * (n_fork + 0.5)
    half = BIN * d
    out = []
    for arm, idx in (("right", np.arange(0, NH + 1)), ("left", np.arange(NH + 1, N))):
        x = x_harju(idx)
        out.append((arm, idx, x - xf, (x - half) > xf, (x + half) < xf))
    return out


def band_means(E, n_fork, d):
    """E: (N,) copy-averaged relative extension. Returns {(band, arm): mean} (NaN if empty)."""
    res = {}
    for arm, idx, xi, ahead, behind in arm_windows(n_fork, d):
        for b, (side, lo, hi) in BANDS.items():
            msk = (ahead if side == "ahead" else behind) & (xi >= lo) & (xi <= hi)
            vals = E[idx][msk]
            vals = vals[np.isfinite(vals)]
            res[(b, arm)] = float(np.mean(vals)) if vals.size else float("nan")
    return res


def harju_E():
    """Authors' deposited Full 4D-MaxEnt local extensions: {t: {scale_kb: E (N,) copy-averaged}}."""
    out = {}
    ext0 = np.load(ENS / "Full_MaxEnt_correct_oridist_0.npz")["mean_local_extensions_different_n"]
    for t in TIMES:
        f = np.load(ENS / f"Full_MaxEnt_correct_oridist_{t}.npz")
        ext = f["mean_local_extensions_different_n"]
        n_chk = int(f["mean_forks"][0]) - 1
        if t > 0 and n_chk != HARJU_N[t]:
            raise ValueError((t, n_chk))
        rel = ext / ext0 - 1.0
        out[t] = {s: 0.5 * (rel[d - 1, :N] + rel[d - 1, N:]) for s, d in SCALES.items()}
    return out
