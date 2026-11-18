"""Checks against the authors' own sources, extracted from the pinned analysis repository (git objects,
commit 65451b7; no download):

1. Their processed inference inputs ("..._after_normalization_rotated_rescaled_t0.txt") vs our
   re-implementation of SI 2.1 (hic.harju_normalise), after the same 305-bin rotation.
2. Exact port of their fork finder (src/Analyze_ME.jl: Gaussian weights sigma = 35 truncated at
   +-50 bins, forward difference, derivative smoothed again, argmin over 1:ter and argmax over
   ter:end, returned as [min_index, max_index + ter], 1-based) vs our earlier approximation
   (fork_dispersion_20261117/smoothing_bias.py: untruncated sigma = 35, central difference,
   no second smoothing). Re-runs the synthetic bias test with the exact port.
Output: results/author_sources_check.json
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "analysis/fork_dispersion_20261117"))
import hic  # noqa: E402
import fork_dispersion as FD  # noqa: E402
import smoothing_bias as SB  # noqa: E402

PROC = ROOT / ".cache/harju_processed_inputs"
ROT = 305
N = 405


def harju_smooth_der(data, threshold=50, sigma=35.0):
    j = np.arange(-threshold, threshold + 1)
    w = np.exp(-j ** 2 / (2 * sigma ** 2))
    w /= w.sum()
    idx = (np.arange(N)[:, None] - j[None, :]) % N
    sm = (data[idx] * w).sum(1)
    der = np.append(np.diff(sm), sm[0] - sm[-1])
    sder = (der[idx] * w).sum(1)
    return sder, sm


def harju_find_forks(sder):
    ter = N // 2                                   # floor(N/2) = 202 (1-based end of first slice)
    min_index = int(np.argmin(sder[:ter])) + 1     # Julia findmin over smoothed[1:ter]
    k = int(np.argmax(sder[ter - 1:])) + 1         # Julia findmax over smoothed[ter:end], 1-based in slice
    return min_index, k + ter                      # as returned by find_fork_indices


def forks_kb(fi):
    """Right fork distance and left fork distance (kb) as used in their linear fit."""
    return 10.0 * fi[0], 10.0 * (N - fi[1])


def main():
    out = {}
    # ---------------- 1. processed inputs
    raws = {t: hic.load_raw(t) for t in hic.TIMES}
    valid = hic.valid_mask(raws[0])
    ours = hic.harju_normalise(raws, valid)
    ours_all = hic.harju_normalise(raws, np.ones(N, bool))
    rows = {}
    for t in hic.TIMES:
        P = np.loadtxt(PROC / f"processed_{t}min.txt")
        Pr = np.roll(np.roll(P, -ROT, 0), -ROT, 1)          # back to ori at bin 0
        cs = Pr.sum(1)
        res = dict(shape=list(P.shape), total=float(P.sum()), n_zero_rows=int((cs == 0).sum()),
                   symmetric=bool(np.allclose(P, P.T)))
        for tag, M in (("masked", ours[t]), ("unmasked", ours_all[t])):
            ok = (Pr > 0) & (M > 0)
            r = np.log(M[ok] / Pr[ok])
            res[tag] = dict(median_log_ratio=float(np.median(r)), sd_log_ratio=float(r.std()),
                            max_abs_log_ratio=float(np.max(np.abs(r - np.median(r)))),
                            corr_band8=float(np.corrcoef(hic.band_of(M, 8)[:, 1:][valid].ravel(),
                                                         hic.band_of(Pr, 8)[:, 1:][valid].ravel())[0, 1]))
        # column fraction of their input vs the SI 2.1 target from raw column sums
        f0 = raws[0].sum(1); f0 /= f0.sum()
        ft = raws[t].sum(1); ft /= ft.sum()
        tgt = np.where(valid, ft / f0, 0.0); tgt /= tgt.sum()
        their = cs / cs.sum()
        res["their_colfrac_vs_target_maxrel"] = float(np.max(np.abs(their[valid] / tgt[valid] - 1)))
        res["their_colfrac_low_bins"] = their[~valid].round(6).tolist()
        rows[t] = res
        print(t, json.dumps({k: (v if not isinstance(v, list) or len(v) < 5 else "...") for k, v in res.items()}))
    out["processed_inputs"] = rows
    # ---------------- 2. fork finder
    rel, good = FD.rel_colsums()
    rel_filled = {t: np.where(np.isfinite(rel[t]), rel[t], np.nanmean(rel[t])) for t in rel}
    # their script uses the raw relative column sums without masking; recompute that exactly
    def raw_rel(t):
        c0 = raws[0].sum(1); c0 = c0 * N / c0.sum()
        c = raws[t].sum(1); c = c * N / c.sum()
        return c / c0
    ff = {}
    for t in (10, 30, 45, 60, 75):
        sder, _ = harju_smooth_der(raw_rel(t))
        fi = harju_find_forks(sder)
        ff[t] = dict(indices_1based=fi, right_kb=forks_kb(fi)[0], left_kb=forks_kb(fi)[1],
                     approx_earlier_kb=SB.bins_to_kb(*SB.find_forks(rel_filled[t])[:2]))
    ts = np.array([30, 45, 60.0])
    vR = np.polyfit(ts, [ff[int(t)]["right_kb"] for t in ts], 1)
    vL = np.polyfit(ts, [ff[int(t)]["left_kb"] for t in ts], 1)
    out["fork_finder_exact"] = dict(per_time=ff, fit_30_45_60_right=dict(slope_kb_min=vR[0], intercept_kb=vR[1]),
                                    fit_30_45_60_left=dict(slope_kb_min=vL[0], intercept_kb=vL[1]),
                                    harju_model_forks_bins_1based=FD.HARJU_FORKS)
    print("exact port forks:", {t: (round(v["right_kb"]), round(v["left_kb"])) for t, v in ff.items()},
          "speeds R/L", round(vR[0], 2), round(vL[0], 2))
    # synthetic bias with the exact port
    d, right = FD.arm_distance()
    syn = []
    for xf in (300, 600, 900, 1200, 1500, 1650, 1800, 1900):
        sder, _ = harju_smooth_der(SB.synthetic_step(xf))
        fi = harju_find_forks(sder)
        syn.append(dict(true_kb=xf, right_kb=forks_kb(fi)[0], left_kb=forks_kb(fi)[1],
                        bias_right_kb=forks_kb(fi)[0] - xf, bias_left_kb=forks_kb(fi)[1] - xf))
    out["synthetic_sync_exact"] = syn
    p = json.loads((ROOT / "analysis/fork_dispersion_20261117/results/fork_dispersion.json").read_text())["async_fit_30_45_60"]["params"]
    pv = [p["m_init_min"], p["sd_init_min"], p["vR_kb_per_min"], p["vL_kb_per_min"], p["gain_a"]]
    asy = {}
    for t in (30, 45, 60, 75):
        sder, _ = harju_smooth_der(FD.model_rel(pv, t, d, right))
        fi = harju_find_forks(sder)
        asy[t] = dict(median_right_kb=min(pv[2] * (t - pv[0]), FD.HALF), right_kb=forks_kb(fi)[0],
                      median_left_kb=min(pv[3] * (t - pv[0]), FD.HALF), left_kb=forks_kb(fi)[1])
    out["synthetic_async_exact"] = asy
    for s in syn:
        print("sync", s)
    for t, a in asy.items():
        print("async", t, a)
    (HERE / "results/author_sources_check.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
