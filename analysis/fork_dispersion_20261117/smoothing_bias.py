"""Does Harju's 350-kb-smoothed derivative method misplace forks when the unreplicated region is narrow?

1. Re-implements the authors' fork finder (Find_fork_positions_from_Hi-C.jl): periodic Gaussian smoothing,
   SD 35 bins (350 kb), numerical derivative, fork = max of derivative on one side / min on the other.
   The authors' helper functions (src/Analyze_ME.jl) are not in our checkout, so this is a re-implementation;
   it is validated by comparing with their published 30/45/60-min inferred positions (SI Fig. S2C, by eye).
2. Applies it to the raw column-sum ratios (all times).
3. Applies it to synthetic, noise-free copy-number profiles with known forks (synchronous steps, and the
   asynchronous model fitted in fork_dispersion.py) to measure the method's bias versus fork position.
Outputs: results/smoothing_bias.json
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.special import ndtr

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fork_dispersion as FD  # noqa: E402

SIG = 35.0  # bins


def find_forks(rel):
    """Authors' approach: smooth periodically, differentiate, fork = argmax of derivative on the
    descending (right-arm) side and argmin on the ascending (left-arm) side of the profile."""
    y = np.where(np.isfinite(rel), rel, np.nanmean(rel))
    s = gaussian_filter1d(y, SIG, mode="wrap")
    der = np.gradient(s)
    half = FD.N // 2
    # right arm: replicated (high) near ori -> drop -> derivative minimum in [0, half]
    iR = int(np.argmin(der[:half + 1]))
    iL = half + int(np.argmax(der[half:]))
    return iR, iL, der


def bins_to_kb(iR, iL):
    return FD.BIN * (iR + 0.5), FD.N * FD.BIN - FD.BIN * (iL + 0.5)


def synthetic_step(xf_kb, a=0.5):
    d, right = FD.arm_distance()
    r = (d < xf_kb).astype(float)
    y = 1 + a * r
    return y / y.mean()


def main():
    rel, good = FD.rel_colsums()
    out = {"method": "re-implementation; periodic Gaussian SD 35 bins; derivative extrema"}
    out["data_inferred_kb"] = {t: bins_to_kb(*find_forks(rel[t])[:2]) for t in rel}
    out["harju_published_S2C_by_eye_kb"] = {"30": [750, 770], "45": [1130, 1140], "60": [1520, 1510],
                                           "note": "read by eye from SI Fig. S2C; approximate"}
    out["harju_model_fork_kb"] = FD.HARJU_FORKS and {t: FD.BIN * (r + 0.5) for t, (r, l) in FD.HARJU_FORKS.items()}
    # synthetic synchronous steps: true fork vs inferred
    syn = []
    for xf in (300, 600, 900, 1200, 1500, 1650, 1800, 1900):
        iR, iL, _ = find_forks(synthetic_step(xf))
        kR, kL = bins_to_kb(iR, iL)
        syn.append(dict(true_kb=xf, inferred_right_kb=kR, inferred_left_kb=kL, bias_right_kb=kR - xf))
    out["synthetic_synchronous"] = syn
    # synthetic asynchronous profiles from the fitted model at the observed times
    p = json.loads((HERE / "results" / "fork_dispersion.json").read_text())["async_fit_30_45_60"]["params"]
    pv = [p["m_init_min"], p["sd_init_min"], p["vR_kb_per_min"], p["vL_kb_per_min"], p["gain_a"]]
    d, right = FD.arm_distance()
    asy = {}
    for t in (30, 45, 60, 75):
        prof = FD.model_rel(pv, t, d, right)
        iR, iL, _ = find_forks(prof)
        median_R = pv[2] * (t - pv[0])
        asy[t] = dict(median_fork_right_kb=float(min(median_R, FD.HALF)), inferred_right_kb=bins_to_kb(iR, iL)[0],
                      inferred_left_kb=bins_to_kb(iR, iL)[1])
    out["synthetic_from_async_fit"] = asy
    (HERE / "results" / "smoothing_bias.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
