"""Option B, step 1: contact-distance response of the authors' own 4D-MaxEnt lattice model.

From the deposited Full 4D-MaxEnt ensembles (reoriented coordinates, 4000-6000 states per time) and
the contact maps recomputed from them (exact match to the authors' mean_hic):
for ring-copy pairs (i, i + s), s = 1..8,
    y = log C_t(i, s) - log C_0(i, s),   x = log <|R|>_t(i, s) - log <|R|>_0(i, s).
Response g_s = -dy/dx (least squares with intercept, pooled over pairs). Calibration times 30 and
60 min; 10, 45, 75 min are held out (V2 is then re-checked on those times only).
Also reported: the cross-pair relation at t = 0 (slope of log C on log <|R|> across pairs of equal s).
Output: results/kernel_calibration.json
"""
from __future__ import annotations

import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
N = 405
TIMES = (0, 10, 30, 45, 60, 75)
CAL, HOLD = (30, 60), (10, 45, 75)
S = range(1, 9)


def main():
    C = np.load(ROOT / "Reproduction/Figure1/results/20261109/Full_MaxEnt_correct_oridist_contact_maps.npz")["mean_hic"]
    i = np.arange(N)
    logC, logR, R2 = {}, {}, {}
    for k, t in enumerate(TIMES):
        r = np.load(ROOT / f".cache/reoriented/Full_MaxEnt_correct_oridist_{t}.npz")["ring"].astype(float)
        logC[t], logR[t], R2[t] = {}, {}, {}
        for s in S:
            d = r[:, (i + s) % N] - r[:, i]
            dist = np.sqrt((d ** 2).sum(-1))
            logR[t][s] = np.log(dist.mean(0))
            R2[t][s] = (dist ** 2).mean(0)
            c = C[k][i, (i + s) % N]
            logC[t][s] = np.where(c > 0, np.log(np.maximum(c, 1e-12)), np.nan)

    def fit(times, s):
        x = np.concatenate([logR[t][s] - logR[0][s] for t in times])
        y = np.concatenate([logC[t][s] - logC[0][s] for t in times])
        ok = np.isfinite(x) & np.isfinite(y)
        A = np.vstack([x[ok], np.ones(ok.sum())]).T
        coef, *_ = np.linalg.lstsq(A, y[ok], rcond=None)
        resid = y[ok] - A @ coef
        return dict(g=float(-coef[0]), intercept=float(coef[1]), r=float(np.corrcoef(x[ok], y[ok])[0, 1]),
                    n=int(ok.sum()), resid_sd=float(resid.std()), x_sd=float(x[ok].std()))

    out = dict(source="Full_MaxEnt_correct_oridist deposited ensembles; ring-copy cis pairs",
               calibration_times=CAL, heldout_times=HOLD, per_s={})
    for s in S:
        cal, hold = fit(CAL, s), fit(HOLD, s)
        xs = logR[0][s]
        ys = logC[0][s]
        ok = np.isfinite(ys)
        cross = float(np.polyfit(xs[ok], ys[ok], 1)[0])
        # Gaussian check: <|R|>^2 / <R^2> = 8 / (3 pi) = 0.849 for a 3D Gaussian
        ratio = float(np.mean(np.exp(2 * logR[0][s]) / R2[0][s]))
        out["per_s"][s] = dict(cal=cal, heldout=hold, cross_pair_slope_t0=cross,
                               mean_C_t0=float(np.nanmean(np.exp(ys))), meanR_t0=float(np.exp(xs).mean()),
                               R_ratio_vs_gaussian=ratio / (8 / (3 * np.pi)))
        print(s, f"g_cal {cal['g']:.3f} (r {cal['r']:.2f})  g_hold {hold['g']:.3f} (r {hold['r']:.2f})  "
                 f"cross-pair t0 {cross:.2f}  <C> {out['per_s'][s]['mean_C_t0']:.4f}  "
                 f"<|R|>^2/<R^2> vs Gaussian {out['per_s'][s]['R_ratio_vs_gaussian']:.3f}")
    (HERE / "results/kernel_calibration.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
