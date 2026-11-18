"""Option A: zero-mechanics test (T1) in contact space, no inference step.

Uses only parts that passed: the population layer (fork spread, copy number, sister cohesion) and the
authors' SI 2.1 normalisation. No polymer inference.

For window half-width d (n = 20 d kb), window centre i, and time t:
    L(i, d, t) = log c_t(i, d) - log c_0(i, d),   c_t(i, d) = normalised contact between bins i-d and i+d.
Reference = what a one-fork model with the authors' forks and no mechanics produces (synchronous,
all cells replicating, same contact counting, same cohesion rule with the model's ages):
    anomaly A = L - L_sharp.
A > 0 means more contacts than a no-mechanics one-fork model expects; that model can only
explain it as compaction (and A < 0 as extension). For the real maps A_real is the signal the
authors' inference converts into extension; A_syn is the part produced by fork spread alone.
If the inference responds locally and linearly to contact changes, A_syn / A_real equals the
fraction of the inferred extension pattern produced with no mechanics, independent of the gain.
The difference A_real - A_syn = L_real - L_syn does not depend on the reference at all.

Bands as in hic.BANDS, also contrasts against the far band (removes the global normalisation
offset). Windows with a masked bin in the real data are dropped for every map.
Outputs: results/contact_T1.json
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
sys.path.insert(0, str(HERE))
import gnet as G  # noqa: E402
import hic  # noqa: E402
import population as POP  # noqa: E402

OUT = HERE / "results"
TAU = (2.0, 25.0)
V_HARJU = 27.6
RC = None


def window_logratio(nm, valid):
    out = {}
    for t in hic.TIMES[1:]:
        out[t] = {}
        for s, d in hic.SCALES.items():
            a, b = (G.IDX - d) % G.N, (G.IDX + d) % G.N
            ok = valid[a] & valid[b] & (nm[t][a, b] > 0) & (nm[0][a, b] > 0)
            L = np.full(G.N, np.nan)
            L[ok] = np.log(nm[t][a, b][ok]) - np.log(nm[0][a, b][ok])
            out[t][s] = L
    return out


def bands(Lw):
    rows = {}
    for t in hic.TIMES[1:]:
        for s, d in hic.SCALES.items():
            bm = hic.band_means(Lw[t][s], hic.HARJU_N[t], d)
            for (b, arm), v in bm.items():
                rows[(t, s, b, arm)] = v
            for b in ("near", "behind", "behind_near"):
                for arm in ("right", "left"):
                    rows[(t, s, b + "-far", arm)] = bm[(b, arm)] - bm[("far", arm)]
    return rows


def sharp_maps(rc, tau):
    maps = {}
    for t in hic.TIMES:
        n = hic.HARJU_N[t]
        rep = G.harju_rep(n)
        T = G.Topo(rep)
        x = G.x_harju(G.IDX)
        if rep.any():
            ages = np.where(rep, (G.BIN * (n + 0.5) - x) / V_HARJU, np.nan)
        else:
            ages = np.full(G.N, np.nan)
        w = G.cohesion_weight(ages, x, *tau) if tau is not None else np.zeros(G.N)
        maps[t] = G.cell_map(T, np.ones(T.n), rc, w)
    return maps


def main():
    t0 = time.perf_counter()
    val = json.loads((OUT / "validation.json").read_text())
    rc = val["rc"]
    raws = {t: hic.load_raw(t) for t in hic.TIMES}
    valid = hic.valid_mask(raws[0])
    allv = np.ones(G.N, bool)
    real = bands(window_logratio(hic.harju_normalise(raws, valid), valid))
    sharp = bands(window_logratio(hic.harju_normalise(sharp_maps(rc, TAU), allv), valid))
    sharp_nc = bands(window_logratio(hic.harju_normalise(sharp_maps(rc, None), allv), valid))
    pop0 = POP.dispersion_params()
    variants = {
        "baseline": (dict(pop0), TAU),
        "gain_a=1": (dict(pop0, a=1.0), TAU),
        "sd=3": (dict(pop0, sd=3.0), TAU),
        "sd=9": (dict(pop0, sd=9.0), TAU),
        "tau_coh_x0.5": (dict(pop0), (TAU[0] * 0.5, TAU[1] * 0.5)),
        "tau_coh_x2": (dict(pop0), (TAU[0] * 2, TAU[1] * 2)),
        "no_cohesion": (dict(pop0), None),
    }
    key = lambda k: f"{k[0]}|{k[1]}|{k[2]}|{k[3]}"
    out = dict(rc=rc, tau=TAU, pop=pop0, n_valid=int(valid.sum()),
               real_L={key(k): v for k, v in real.items()},
               sharp_L={key(k): v for k, v in sharp.items()},
               sharp_nocoh_L={key(k): v for k, v in sharp_nc.items()}, variants={})
    with POP.make_pool(6) as pool:
        for name, (pop, tau) in variants.items():
            raw = {t: POP.population_map(t, pop, rc, tau=tau, pool=pool)[0] for t in hic.TIMES}
            syn = bands(window_logratio(hic.harju_normalise(raw, allv), valid))
            out["variants"][name] = dict(pop=pop, tau=tau, L={key(k): v for k, v in syn.items()})
            print(name, "done", round(time.perf_counter() - t0), "s", flush=True)
            (OUT / "contact_T1.json").write_text(json.dumps(out, indent=1, default=float))
    out["runtime_s"] = time.perf_counter() - t0
    (OUT / "contact_T1.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
