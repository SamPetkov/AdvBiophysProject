"""TM4 comparison (BRIEF.md sections 8.4, 9.3): each candidate mechanism, passed through the authors' unmodified
single-fork inference, against the same inference on the real maps (inf_real) and on the no-mechanics truth
(infB_spread).

Inputs
  results/tm4_readout/<run>.json   C1/C2 readout of the 20 TM4 runs (c1_readout.py as deployed on Procida on 20 Nov,
                                   the version that made c2_readout.json; no paired-contrast keys)
  analysis/harju_code_c2_20261119/results/c2_readout.json   references: inf_real, infB_spread, infB_single, infM_M2k04
Observable O5: near - far and behind - far, 40 kb, both arms, 30 and 45 min, in pp; mean of the last two 20-round
windows (as stage2_compare.py). Bands: near 25-105 kb ahead, far 195-305 kb ahead, behind 40-300 kb behind.
Acceptance rule (declared in BRIEF 8.4 before the runs): all 8 contrasts within 3 pp of inf_real.
Also reported: the candidate's effect = candidate - infB_spread (what the mechanism adds after inference), and the
truth it was built from, in two frames:
  truth_own  : bands registered to each cell's own fork, population mean (what the mechanism does in a cell);
  truth_lab  : population-mean field first, then bands registered to the authors' single fork (what a perfect
               inference of the population mean would give).
Truth relative extension of a bin = lambda - 1 (mean of the two copies where replicated), averaged over a 40-kb
window: Gaussian scaling, exact for a uniform lambda, approximate at the fork.
Our work, 6 Dec 2026. Numerical comparison only.
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
import tm4_prepare as P  # noqa: E402  (registers TM4 physics; adds the project paths)
import c2_prepare as C2  # noqa: E402
import gnet as G  # noqa: E402
import hic  # noqa: E402
import population as POP  # noqa: E402

W = ("bands_fork_registered", "bands_fork_registered_previous_window")
REFS = ("inf_real", "infB_spread", "infB_single", "infM_M2k04")
KEYS = [(t, c, a) for t in (30, 45) for c in ("near", "behind") for a in ("right", "left")]
TOL = 3.0
D40 = hic.SCALES[40]


def contrast(d, run, t, c, arm):
    """(mean of two windows, half the window difference) of band c minus far, pp."""
    v = [d[f"{run}_{t}"][w][f"40|{c}|{arm}"]["mean_pp"] - d[f"{run}_{t}"][w][f"40|far|{arm}"]["mean_pp"] for w in W]
    return 0.5 * (v[0] + v[1]), 0.5 * abs(v[0] - v[1])


def bands_at(E, xf):
    """band means of a per-bin field E for a fork at arm distance xf (kb) on both arms; hic.BANDS limits."""
    x = G.x_truth(G.IDX)
    out = {}
    for arm, idx in (("right", np.flatnonzero(G.IDX <= G.NH)), ("left", np.flatnonzero(G.IDX > G.NH))):
        xi = x[idx] - xf[arm]
        ahead, behind = (x[idx] - G.BIN * D40) > xf[arm], (x[idx] + G.BIN * D40) < xf[arm]
        for b, (side, lo, hi) in hic.BANDS.items():
            m = (ahead if side == "ahead" else behind) & (xi >= lo) & (xi <= hi)
            out[(b, arm)] = float(E[idx][m].mean()) if m.any() else np.nan
    return out


def window40(E):
    """mean over the 40-kb pair (i - 2, i + 2) centred on bin i, as in the readout (circular): weights 1/2, 1, 1, 1, 1/2."""
    return sum(w * np.roll(E, s) for s, w in ((-2, 0.5), (-1, 1.0), (0, 1.0), (1, 1.0), (2, 0.5))) / 4.0


def truth(name, t):
    phys, kw = P.CAND[name]
    pop = POP.dispersion_params()
    if t == 30:
        pop["m"] = t - C2.THEIRS[t] * 2.5 / (0.5 * (pop["vR"] + pop["vL"]))
    cells = POP.states(t, pop["m"], pop["sd"], pop["vR"], pop["vL"])
    ptot = sum(c["prob"] for c in cells)
    lab = np.zeros(G.N)
    own = {}
    for c in cells:
        topo = G.Topo(c["rep"])
        v = POP.PHYSICS[phys](topo, c, **kw)
        l0 = np.sqrt(v[:G.N])
        l1 = l0.copy()
        l1[topo.arc] = np.sqrt(v[G.N:])
        E = window40(np.where(c["rep"], 0.5 * (l0 + l1), l0) - 1.0)
        lab += c["prob"] / ptot * E
        if c["rep"].any():
            for k, val in bands_at(E, {"right": c["XR"], "left": c["XL"]}).items():
                if np.isfinite(val):
                    a = own.setdefault(k, [0.0, 0.0])
                    a[0] += c["prob"] * val
                    a[1] += c["prob"]
    own = {k: a[0] / a[1] for k, a in own.items()}
    xf = G.BIN * (C2.THEIRS[t] // 4 + 0.5)
    labb = bands_at(lab, {"right": xf, "left": xf})
    res = {}
    for arm in ("right", "left"):
        for c in ("near", "behind"):
            res[f"own|{c}|{arm}"] = 100 * (own[(c, arm)] - own[("far", arm)])
            res[f"lab|{c}|{arm}"] = 100 * (labb[(c, arm)] - labb[("far", arm)])
    return res


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    d = json.loads((ROOT / "analysis/harju_code_c2_20261119/results/c2_readout.json").read_text())
    for f in sorted((HERE / "results/tm4_readout").glob("infM_TM4*.json")):
        r = json.loads(f.read_text())
        d.update({k: v for k, v in r.items() if k != "published"})
    cands = [f"infM_TM4{n}" for n in P.CAND]
    out = dict(design=__doc__, tolerance_pp=TOL, contrasts={}, window_half_diff={}, vs_real={}, effect_vs_nomech={},
               truth={}, verdict={}, convergence={})
    for run in list(REFS) + cands:
        out["contrasts"][run] = {f"{t}|{c}|{a}": contrast(d, run, t, c, a)[0] for t, c, a in KEYS}
        out["window_half_diff"][run] = {f"{t}|{c}|{a}": contrast(d, run, t, c, a)[1] for t, c, a in KEYS}
        out["convergence"][run] = {str(t): dict(rounds=d[f"{run}_{t}"]["rounds"],
                                                fit_near_last40=float(np.mean([x["fit_near"] for x in d[f"{run}_{t}"]["convergence"][-40:]])))
                                   for t in (30, 45)}
    real, nomech = out["contrasts"]["inf_real"], out["contrasts"]["infB_spread"]
    for run in list(REFS[1:]) + cands:
        c = out["contrasts"][run]
        diff = {k: c[k] - real[k] for k in c}
        out["vs_real"][run] = diff
        out["effect_vs_nomech"][run] = {k: c[k] - nomech[k] for k in c}
        a = np.array(list(diff.values()))
        out["verdict"][run] = dict(max_abs_diff_pp=float(np.abs(a).max()), rms_diff_pp=float(np.sqrt(np.mean(a ** 2))),
                                   n_within=int((np.abs(a) <= TOL).sum()), n=len(a),
                                   reproduces=bool((np.abs(a) <= TOL).all()))
    for n in P.CAND:
        out["truth"][f"infM_TM4{n}"] = {str(t): truth(n, t) for t in (30, 45)}

    # response of the inference: effect after inference regressed on the truth contrast, over candidates x contrasts
    out["response"] = {}
    for fr in ("own", "lab"):
        for sel in (("near",), ("behind",), ("near", "behind")):
            x, y = [], []
            for run in cands:
                for t, c, a in KEYS:
                    if c in sel:
                        x.append(out["truth"][run][str(t)][f"{fr}|{c}|{a}"])
                        y.append(out["effect_vs_nomech"][run][f"{t}|{c}|{a}"])
            x, y = np.array(x), np.array(y)
            A = np.c_[x, np.ones_like(x)]
            p = np.linalg.lstsq(A, y, rcond=None)[0]
            s2 = float(((y - A @ p) ** 2).sum() / (len(x) - 2))
            out["response"][f"{fr}|{'+'.join(sel)}"] = dict(
                n=len(x), slope=float(p[0]), slope_se=float(np.sqrt(s2 * np.linalg.inv(A.T @ A)[0, 0])),
                intercept=float(p[1]), r=float(np.corrcoef(x, y)[0, 1]), resid_sd_pp=float(np.sqrt(s2)))

    hdr = "  ".join(f"{t}{c[:2]}{a[0].upper()}" for t, c, a in KEYS)
    print("O5 contrasts after inference, 40 kb, pp (near/behind minus far; 30/45 min; Right/Left arm)")
    print(f"{'run':22s} {hdr}")
    for run in list(REFS) + cands:
        print(f"{run:22s} " + "  ".join(f"{out['contrasts'][run][f'{t}|{c}|{a}']:+6.2f}" for t, c, a in KEYS))
    print("\nwindow half-difference (noise), pp")
    for run in list(REFS) + cands:
        print(f"{run:22s} " + "  ".join(f"{out['window_half_diff'][run][f'{t}|{c}|{a}']:6.2f}" for t, c, a in KEYS))
    print(f"\ncandidate minus inf_real, pp; acceptance: all |diff| <= {TOL}")
    for run in list(REFS[1:]) + cands:
        v = out["verdict"][run]
        print(f"{run:22s} " + "  ".join(f"{out['vs_real'][run][f'{t}|{c}|{a}']:+6.2f}" for t, c, a in KEYS)
              + f" | max {v['max_abs_diff_pp']:.2f} rms {v['rms_diff_pp']:.2f} within {v['n_within']}/{v['n']} -> "
              + ("REPRODUCES" if v["reproduces"] else "does not"))
    print("\neffect after inference = candidate minus infB_spread (no mechanics), pp")
    for run in cands:
        print(f"{run:22s} " + "  ".join(f"{out['effect_vs_nomech'][run][f'{t}|{c}|{a}']:+6.2f}" for t, c, a in KEYS))
    for fr, lab in (("own", "truth, registered to each cell's own fork"), ("lab", "truth, population mean registered to the authors' fork")):
        print(f"\n{lab}, pp")
        for run in cands:
            print(f"{run:22s} " + "  ".join(f"{out['truth'][run][str(t)][f'{fr}|{c}|{a}']:+6.2f}" for t, c, a in KEYS))
    print("\nresponse: effect after inference = slope x truth contrast + intercept (10 candidates; points are not independent)")
    for k, v in out["response"].items():
        print(f"{k:18s} n {v['n']:3d}  slope {v['slope']:+.2f} ± {v['slope_se']:.2f}  intercept {v['intercept']:+.2f}  "
              f"r {v['r']:+.2f}  residual sd {v['resid_sd_pp']:.2f} pp")
    print("\nconvergence: rounds, mean near-diagonal fit (RMS log) over the last 40 rounds")
    for run in list(REFS) + cands:
        print(f"{run:22s} " + "  ".join(f"{t}: {v['rounds']} {v['fit_near_last40']:.4f}" for t, v in out["convergence"][run].items()))
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results/tm4_compare.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
