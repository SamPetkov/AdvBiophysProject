"""Stage 1 of the fork-mechanism brief (docs/FORK_MECHANISMS_BRIEF_20261120.md): contact-space screen.

Synthetic population Hi-C (Gaussian layer, analysis/physical_model_20261117) with the measured fork spread
(all cells replicate; 30-min spread centred on the authors' fork as in C1/C2, 45 min fit median; t = 0 with
the fitted initiation distribution), sister cohesion tau = (2, 25) min, plus ONE behind-fork mechanism:
  T1  none;  N1  Harju Eq. 5;  M1  relaxed daughters + gyrase (tau_g);  M2  NAP eviction, slow re-loading
  (kappa, tau_off = 110 min);  M3  cohesion timescale factor f (tau_coh x f).
Each map goes through the authors' SI 2.1 normalisation; the observable is the log contact ratio
L = log c_t - log c_0 of the window pair (i - d, i + d), banded and taken as contrasts against the far band
(near-far, behind-far, behind_near-far), for d = 20/40/80 kb, both arms. Reference-free score:
  RMS over contrasts of (L_real - L_syn).
Calibration (declared): 30 min, 40 kb, 6 contrasts. Held out: 45 min (all scales) and 30 min (20, 80 kb).
Empirical noise floor: right-left differences of the real contrasts.
Output: results/stage1.json
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import json  # noqa: E402
import pathlib  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "analysis/physical_model_20261117"))
import gnet as G  # noqa: E402
import hic  # noqa: E402
import population as POP  # noqa: E402


def window_logratio(nm, valid, times):
    """As run_contact_T1.window_logratio, restricted to the given times (t = 0 must be in nm)."""
    out = {}
    for t in times:
        out[t] = {}
        for s, d in hic.SCALES.items():
            a, b = (G.IDX - d) % G.N, (G.IDX + d) % G.N
            ok = valid[a] & valid[b] & (nm[t][a, b] > 0) & (nm[0][a, b] > 0)
            L = np.full(G.N, np.nan)
            L[ok] = np.log(nm[t][a, b][ok]) - np.log(nm[0][a, b][ok])
            out[t][s] = L
    return out


def bands(Lw, times):
    """As run_contact_T1.bands (contrasts against the far band), restricted to the given times."""
    rows = {}
    for t in times:
        for s, d in hic.SCALES.items():
            bm = hic.band_means(Lw[t][s], hic.HARJU_N[t], d)
            for (b, arm), v in bm.items():
                rows[(t, s, b, arm)] = v
            for b in ("near", "behind", "behind_near"):
                for arm in ("right", "left"):
                    rows[(t, s, b + "-far", arm)] = bm[(b, arm)] - bm[("far", arm)]
    return rows

TIMES = (0, 30, 45)
TAU = (2.0, 25.0)
CONTRASTS = ("near-far", "behind-far", "behind_near-far")
CANDIDATES = [("T1", "T1", {}, 1.0), ("N1", "N1", {}, 1.0)]
CANDIDATES += [(f"M1_tau_g={g}", "M1", dict(tau_g=g), 1.0) for g in (1.0, 3.0, 10.0, 30.0, 100.0)]
CANDIDATES += [(f"M2_kappa={k}", "M2", dict(kappa=k), 1.0) for k in (-0.4, -0.2, -0.1, -0.05, 0.1)]
CANDIDATES += [(f"M3_f={f}", "T1", {}, f) for f in (0.25, 0.5, 2.0, 4.0, 8.0)]
# Round 2 (declared after round 1 showed M2/M3 at grid edges and a possible confound with the read gain a < 1):
# extended grids, and the no-mechanics baseline with the fitted read-gain mixture (a = 0.44), alone and with M2.
EXTRA = [(f"M2_kappa={k}", "M2", dict(kappa=k), 1.0, 1.0) for k in (-0.6, -0.8)]
EXTRA += [(f"M3_f={f}", "T1", {}, f, 1.0) for f in (0.1, 0.03)]
EXTRA += [("T1_gain0.44", "T1", {}, 1.0, None)]
EXTRA += [(f"M2_kappa={k}_gain0.44", "M2", dict(kappa=k), 1.0, None) for k in (-0.1, -0.2, -0.4)]


def key_sets(keys):
    cal = [k for k in keys if k[0] == 30 and k[1] == 40]
    hold = [k for k in keys if not (k[0] == 30 and k[1] == 40)]
    return cal, hold


def main():
    t0 = time.perf_counter()
    rc = json.loads((ROOT / "analysis/physical_model_20261117/results/validation.json").read_text())["rc"]
    pop0 = POP.dispersion_params()
    a_fit = pop0["a"]
    pop0["a"] = 1.0
    v = 0.5 * (pop0["vR"] + pop0["vL"])
    pops = {0: dict(pop0), 30: dict(pop0, m=30 - 292 * 2.5 / v), 45: dict(pop0)}
    raws = {t: hic.load_raw(t) for t in TIMES}
    valid = hic.valid_mask(raws[0])
    allv = np.ones(G.N, bool)
    real = bands(window_logratio(hic.harju_normalise(raws, valid), valid, TIMES[1:]), TIMES[1:])
    keys = [(t, s, b, a) for (t, s, b, a) in real if b in CONTRASTS and np.isfinite(real[(t, s, b, a)])]
    cal, hold = key_sets(keys)
    noise = {}
    for (t, s, b, a) in keys:
        if a == "right" and (t, s, b, "left") in real:
            noise.setdefault((t, s), []).append(real[(t, s, b, "right")] - real[(t, s, b, "left")])
    noise_rms = float(np.sqrt(np.mean([x ** 2 for v_ in noise.values() for x in v_]) / 2))
    out = dict(design=__doc__, rc=rc, calibration=[list(k) for k in cal], heldout=[list(k) for k in hold],
               real={"|".join(map(str, k)): real[k] for k in keys}, noise_single_contrast_rms=noise_rms, runs={})
    extra = "--extra" in sys.argv
    if extra:
        prev = json.loads((HERE / "results/stage1.json").read_text())
        out["runs"] = prev["runs"]
    todo = [(n, p, k, f, 1.0) for (n, p, k, f) in CANDIDATES] if not extra else EXTRA
    with POP.make_pool(6) as pool:
        for name, phys, kw, f, a in todo:
            a = a_fit if a is None else a
            tau = (TAU[0] * f, TAU[1] * f)
            raw = {t: POP.population_map(t, dict(pops[t], a=a), rc, tau=tau, phys=phys, kw=kw, pool=pool)[0] for t in TIMES}
            syn = bands(window_logratio(hic.harju_normalise(raw, allv), valid, TIMES[1:]), TIMES[1:])
            d_cal = [real[k] - syn[k] for k in cal]
            d_hold = [real[k] - syn[k] for k in hold if np.isfinite(syn[k])]
            out["runs"][name] = dict(phys=phys, kw=kw, cohesion_factor=f, gain_a=a,
                                     cal_rms=float(np.sqrt(np.mean(np.square(d_cal)))),
                                     heldout_rms=float(np.sqrt(np.mean(np.square(d_hold)))),
                                     syn={"|".join(map(str, k)): syn[k] for k in keys})
            r = out["runs"][name]
            print(f"[{time.perf_counter() - t0:6.0f}s] {name:16s} cal RMS {r['cal_rms']:.4f}  held-out RMS {r['heldout_rms']:.4f}", flush=True)
            (HERE / "results").mkdir(exist_ok=True)
            (HERE / "results/stage1.json").write_text(json.dumps(out, indent=1))
    print(f"noise floor (single contrast, from arm differences): {noise_rms:.4f}")


if __name__ == "__main__":
    main()
