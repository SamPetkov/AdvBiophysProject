"""Stage 2 comparison (docs/FORK_MECHANISMS_BRIEF_20261120.md): authors' single-fork inference on synthetic
Hi-C from candidate truths, compared with the same inference on the real maps (inf_real_{30,45}).

Input: analysis/harju_code_c2_20261119/results/c2_readout.json (C2 readout, fork-registered bands per run,
last and previous 20-round windows).
Observable: band contrasts against the far band (near-far, behind-far, behind_near-far), pp, scales 20/40/80 kb,
both arms; each contrast is the mean of the two windows.
Score: RMS over contrasts of (real - candidate). Calibration set (as Stage 1): 30 min, 40 kb. Held out: the rest.
Noise: window-to-window differences of the real contrasts (same run), and right-left differences (arms).
Output: results/stage2_compare.json
"""
from __future__ import annotations

import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
W = ("bands_fork_registered", "bands_fork_registered_previous_window")
RUNS = {"infB_single": "Gaussian truth, single fork (null)",
        "infB_spread": "T1: Gaussian truth, fork spread, a = 1 (C2-B)",
        "infM_T1gain": "T1 + coverage gain a = 0.438 (no mechanics)",
        "infM_M2k04": "M2: NAP eviction, kappa = -0.4, a = 1",
        "infA_spread": "C2-A: authors' model without sister-sister energy, fork spread"}


def main():
    d = json.loads((ROOT / "analysis/harju_code_c2_20261119/results/c2_readout.json").read_text())

    def con(run, t, s, c, arm, w):
        b = d[f"{run}_{t}"][w]
        return b[f"{s}|{c}|{arm}"]["mean_pp"] - b[f"{s}|far|{arm}"]["mean_pp"]

    def mean2(run, k):
        return 0.5 * (con(run, *k, W[0]) + con(run, *k, W[1]))

    keys = [(t, s, c, a) for t in (30, 45) for s in (20, 40, 80) for c in ("near", "behind", "behind_near")
            for a in ("right", "left")]
    sets = {"calibration_30min_40kb": [k for k in keys if k[0] == 30 and k[1] == 40]}
    sets["heldout"] = [k for k in keys if k not in sets["calibration_30min_40kb"]]
    sets["heldout_behind_only"] = [k for k in sets["heldout"] if k[2] != "near"]
    sets["t45_all"] = [k for k in keys if k[0] == 45]
    sets["t30_heldout_scales"] = [k for k in sets["heldout"] if k[0] == 30]
    out = dict(design=__doc__, runs=RUNS, scores={}, contrasts={}, noise={})
    for name, ks in sets.items():
        wd = [con("inf_real", *k, W[0]) - con("inf_real", *k, W[1]) for k in ks]
        ad = [mean2("inf_real", k) - mean2("inf_real", (k[0], k[1], k[2], "left")) for k in ks if k[3] == "right"]
        out["noise"][name] = dict(real_window_diff_rms=float(np.sqrt(np.mean(np.square(wd)))),
                                  real_arm_diff_rms=float(np.sqrt(np.mean(np.square(ad)))))
        out["scores"][name] = {}
        for r in RUNS:
            m = [mean2("inf_real", k) - mean2(r, k) for k in ks]
            out["scores"][name][r] = dict(rms=float(np.sqrt(np.mean(np.square(m)))), bias=float(np.mean(m)), n=len(ks))
    for r in list(RUNS) + ["inf_real"]:
        out["contrasts"][r] = {"|".join(map(str, k)): [con(r, *k, W[0]), con(r, *k, W[1])] for k in keys}
    for r in list(RUNS) + ["inf_real"]:
        out.setdefault("fit_near_last40", {})
        for t in (30, 45):
            out["fit_near_last40"][f"{r}_{t}"] = float(np.mean([x["fit_near"] for x in d[f"{r}_{t}"]["convergence"][-40:]]))
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results/stage2_compare.json").write_text(json.dumps(out, indent=1))
    for name in sets:
        n = out["noise"][name]
        print(f"{name}: real window diff RMS {n['real_window_diff_rms']:.2f}, arm diff RMS {n['real_arm_diff_rms']:.2f}")
        for r in RUNS:
            s = out["scores"][name][r]
            print(f"   {r:12s} RMS {s['rms']:.2f}  bias {s['bias']:+.2f}  (n={s['n']})")


if __name__ == "__main__":
    main()
