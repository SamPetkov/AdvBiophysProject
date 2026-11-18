"""Surrogate validations (spec section 2, Layer C), required before any physics.

Step 0  Contact radius r_c: fitted once on the authors' real t = 0 map after their normalisation,
        uniform chain (lambda = 1), free scale; then fixed everywhere.
V1      Recovery: synchronous cells, surrogate forks = true forks, same cohesion rule; an imposed
        lambda profile must be recovered to < 0.5 percentage points in E (20/40/80 kb).
V2      Agreement with the authors: surrogate on the authors' real input maps with their model forks,
        compared with the deposited 4D-MaxEnt E. Pass: bands agree within ~2 points in sign and size.
        Reported separately for absolute bands and for contrasts against the far band (declared
        before running: the Gaussian surrogate has no confinement, so its global level is the
        weakest part of the stand-in).
Outputs: results/validation.json
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import json  # noqa: E402
import pathlib  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gnet as G  # noqa: E402
import hic  # noqa: E402
from surrogate import Surrogate, extension  # noqa: E402

K = 8
TAU = (2.0, 25.0)
V_HARJU = 27.6
OUT = HERE / "results"


def fit_rc(H0, valid):
    s = np.arange(1, K + 1)
    R2 = s * (G.N - s) / G.N
    tgt = H0[:, 1:K + 1]
    ok = valid[:, None] & valid[(np.arange(G.N)[:, None] + s[None, :]) % G.N] & (tgt > 0)
    logH = np.log(np.where(ok, tgt, 1.0))

    def res(p):
        lp = np.log(G.pc(R2, np.exp(p[0])))
        return (p[1] + lp[None, :] - logH)[ok]

    r = least_squares(res, [0.0, 0.0])
    ps = np.array([np.mean(tgt[:, k][ok[:, k]]) for k in range(K)])
    return float(np.exp(r.x[0])), dict(rms_log=float(np.sqrt(np.mean(r.fun ** 2))),
                                       mean_Ps=ps.tolist(), model_Ps=(np.exp(r.x[1]) * G.pc(R2, np.exp(r.x[0]))).tolist())


def _fit(args):
    n, rc, H, valid, coh, theta0 = args
    S = Surrogate(n, rc, K=K, tau=TAU, v_model=V_HARJU, coh=coh)
    f = S.fit(H, valid, theta0=theta0)
    return f


def E_all(fits, rc, coh):
    """Relative extension at 20/40/80 kb from surrogate fits {t: fit}."""
    S0 = Surrogate(-1, rc, K=K, tau=TAU, v_model=V_HARJU, coh=coh)
    out = {}
    for t, f in fits.items():
        St = Surrogate(hic.HARJU_N[t], rc, K=K, tau=TAU, v_model=V_HARJU, coh=coh)
        out[t] = {s: extension(St, f["theta"], S0, fits[0]["theta"], d) for s, d in hic.SCALES.items()}
    return out


def band_table(E):
    rows = []
    for t in hic.TIMES[1:]:
        for s, d in hic.SCALES.items():
            bm = hic.band_means(E[t][s], hic.HARJU_N[t], d)
            for (b, arm), val in bm.items():
                rows.append(dict(t=t, scale=s, band=b, arm=arm, E=val))
    return rows


def contrasts(rows):
    idx = {(r["t"], r["scale"], r["band"], r["arm"]): r["E"] for r in rows}
    out = []
    for (t, s, b, arm), v in idx.items():
        if b != "far":
            out.append(dict(t=t, scale=s, band=b + "-far", arm=arm, E=v - idx[(t, s, "far", arm)]))
    return out


def compare(sur_rows, har_rows):
    key = lambda r: (r["t"], r["scale"], r["band"], r["arm"])
    h = {key(r): r["E"] for r in har_rows}
    out = []
    for r in sur_rows:
        hv = h[key(r)]
        if np.isfinite(hv) and np.isfinite(r["E"]):
            out.append(dict(t=r["t"], scale=r["scale"], band=r["band"], arm=r["arm"], surrogate_pp=100 * r["E"],
                            harju_pp=100 * hv, diff_pp=100 * (r["E"] - hv),
                            sign_agree=bool(np.sign(r["E"]) == np.sign(hv) or abs(hv) < 0.005)))
    return out


def summarize(cmp):
    d = np.array([c["diff_pp"] for c in cmp])
    return dict(n=len(cmp), rms_diff_pp=float(np.sqrt(np.mean(d ** 2))), max_abs_diff_pp=float(np.max(np.abs(d))),
                frac_within_2pp=float(np.mean(np.abs(d) <= 2.0)),
                frac_sign_agree=float(np.mean([c["sign_agree"] for c in cmp])))


def v1_recovery(rc, pool):
    """Synchronous truth = surrogate model with an imposed lambda profile (30 and 10 min forks)."""
    rng = np.random.default_rng(20261117)
    x = G.x_harju(G.IDX)
    smooth = np.convolve(rng.standard_normal(G.N + 40), np.ones(9) / 9, "same")[20:-20]
    th0 = 0.05 * smooth / smooth.std()
    res = {}
    for t in (10, 30, 60):
        n = hic.HARJU_N[t]
        xf = G.BIN * (n + 0.5)
        xi = x - xf
        g = np.where(xi > 0, 1 - 0.05 * np.exp(-xi / 100.0), 1 + 0.05 * np.exp(xi / 300.0))
        tht = th0 + np.log(g)
        S0 = Surrogate(-1, rc, K=K, tau=TAU, v_model=V_HARJU)
        St = Surrogate(n, rc, K=K, tau=TAU, v_model=V_HARJU)
        # truth maps from the population-layer cell map (independent code path from the surrogate residuals)
        T0, Tt = G.Topo(np.zeros(G.N, bool)), G.Topo(G.harju_rep(n))
        raw = {0: G.cell_map(T0, np.exp(2 * th0)[T0.node_bin], rc, np.zeros(G.N)),
               t: G.cell_map(Tt, np.exp(2 * tht)[Tt.node_bin], rc, St.w)}
        valid = np.ones(G.N, bool)
        nm = hic.harju_normalise(raw, valid)
        f0, ft = pool.map(_fit, [(-1, rc, hic.band_of(nm[0], K), valid, True, None),
                                 (n, rc, hic.band_of(nm[t], K), valid, True, None)])
        err = {}
        for s, d in hic.SCALES.items():
            Ehat = extension(St, ft["theta"], S0, f0["theta"], d)
            Etrue = extension(St, tht, S0, th0, d)
            err[s] = dict(max_abs_pp=float(100 * np.max(np.abs(Ehat - Etrue))),
                          rms_pp=float(100 * np.sqrt(np.mean((Ehat - Etrue) ** 2))),
                          true_range_pp=[float(100 * Etrue.min()), float(100 * Etrue.max())])
        res[t] = dict(errors=err, fit_t=dict(rms_log=ft["rms_log"], nfev=ft["nfev"], status=ft["status"]),
                      fit_0=dict(rms_log=f0["rms_log"], nfev=f0["nfev"]),
                      theta_err_max=float(np.max(np.abs((ft["theta"] - f0["theta"]) - (tht - th0)))))
    worst = max(e["max_abs_pp"] for r in res.values() for e in r["errors"].values())
    return dict(cases=res, worst_max_abs_pp=worst, pass_lt_0p5pp=bool(worst < 0.5))


def main():
    OUT.mkdir(exist_ok=True)
    t0 = time.perf_counter()
    raws = {t: hic.load_raw(t) for t in hic.TIMES}
    valid = hic.valid_mask(raws[0])
    nm = hic.harju_normalise(raws, valid)
    rc, rc_info = fit_rc(hic.band_of(nm[0], K), valid)
    print(f"r_c = {rc:.4f}  (t=0 uniform-chain fit, rms log {rc_info['rms_log']:.3f})", flush=True)
    out = dict(K=K, tau=TAU, v_model=V_HARJU, rc=rc, rc_info=rc_info, n_valid=int(valid.sum()))
    with ProcessPoolExecutor(max_workers=12) as pool:
        out["V1"] = v1_recovery(rc, pool)
        print("V1 worst |E err| (pp):", out["V1"]["worst_max_abs_pp"], flush=True)
        har_rows = band_table(hic.harju_E())
        out["harju_bands"] = har_rows
        for coh in (True, False):
            tag = "coh" if coh else "topo"
            args = [(hic.HARJU_N[t], rc, hic.band_of(nm[t], K), valid, coh, None) for t in hic.TIMES]
            fits = dict(zip(hic.TIMES, pool.map(_fit, args)))
            E = E_all(fits, rc, coh)
            rows = band_table(E)
            ca = compare(rows, har_rows)
            cc = compare(contrasts(rows), contrasts(har_rows))
            out[f"V2_{tag}"] = dict(fit=[dict(t=t, rms_log=f["rms_log"], nfev=f["nfev"], status=f["status"],
                                              logC=f["logC"], mean_theta=float(np.mean(f["theta"])))
                                         for t, f in fits.items()],
                                    absolute=dict(summary=summarize(ca), rows=ca),
                                    contrast=dict(summary=summarize(cc), rows=cc))
            np.savez_compressed(OUT / f"V2_{tag}_theta.npz", **{str(t): f["theta"] for t, f in fits.items()})
            print(tag, "absolute", out[f"V2_{tag}"]["absolute"]["summary"], flush=True)
            print(tag, "contrast", out[f"V2_{tag}"]["contrast"]["summary"], flush=True)
    out["runtime_s"] = time.perf_counter() - t0
    (OUT / "validation.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
