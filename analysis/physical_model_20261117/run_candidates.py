"""Candidates N1, P1 (l_d = 10/25/50), P1G, P2, P3 and T1+P1+P3 through Layers B and C (spec 3-4).

Calibration (free parameters only): 30 and 45 min, 40 kb, near/far/behind bands, both arms, against
the surrogate applied to the real maps (V2, same inference). Held out: 10, 60, 75 min (all scales)
and 20/80 kb at 30/45 min. Also reported against the authors' deposited E.
Optimiser: coarse grid, then Nelder-Mead from the best grid point (bounded by clipping).
Outputs: results/candidates.json
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import argparse  # noqa: E402
import json  # noqa: E402
import itertools  # noqa: E402
import pathlib  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gnet as G  # noqa: E402
import hic  # noqa: E402
import population as POP  # noqa: E402
from run_validation import K, TAU, V_HARJU  # noqa: E402
from surrogate import Surrogate, extension  # noqa: E402

OUT = HERE / "results"
CAL = dict(times=(30, 45), scale=40, bands=("near", "far", "behind"))
PMIN = 1e-5

CANDIDATES = {
    "N1": dict(phys="N1", fixed={}, free={}),
    "P1_ld25": dict(phys="P1", fixed=dict(l_d=25.0), free=dict(sigma_rot=(0.01, 0.05, "lin"), tau_g=(1.0, 60.0, "log"))),
    "P1_ld10": dict(phys="P1", fixed=dict(l_d=10.0), free=dict(sigma_rot=(0.01, 0.05, "lin"), tau_g=(1.0, 60.0, "log"))),
    "P1_ld50": dict(phys="P1", fixed=dict(l_d=50.0), free=dict(sigma_rot=(0.01, 0.05, "lin"), tau_g=(1.0, 60.0, "log"))),
    "P1G_ld25": dict(phys="P1G", fixed=dict(l_d=25.0), free=dict(sigma_rot=(0.01, 0.05, "lin"), tau_g=(1.0, 60.0, "log"))),
    "P2": dict(phys="P2", fixed=dict(tau_off=110.0), free=dict(kappa=(-1.0, 1.0, "lin"))),
    "P3": dict(phys="P3", fixed={}, free=dict(beta=(-0.3, 0.3, "lin"))),
    "T1+P1+P3": dict(phys="SUM", fixed=dict(l_d=25.0), free=dict(sigma_rot=(0.01, 0.05, "lin"), tau_g=(1.0, 60.0, "log"),
                                                                beta=(-0.3, 0.3, "lin"))),
}


def kw_for(cand, p):
    if cand["phys"] != "SUM":
        return dict(cand["fixed"], **p)
    return dict(parts=(("P1", dict(sigma_rot=p["sigma_rot"], tau_g=p["tau_g"], l_d=cand["fixed"]["l_d"])),
                       ("P3", dict(beta=p["beta"]))))


def _fit(args):
    n, rc, H, theta0 = args
    S = Surrogate(n, rc, K=K, tau=TAU, v_model=V_HARJU)
    return S.fit(H, np.ones(G.N, bool), theta0=theta0)


class Evaluator:
    def __init__(self, rc, pop, pool):
        self.rc, self.pop, self.pool = rc, pop, pool
        self.warm = {}
        self.S0 = Surrogate(-1, rc, K=K, tau=TAU, v_model=V_HARJU)
        self.St = {t: Surrogate(hic.HARJU_N[t], rc, K=K, tau=TAU, v_model=V_HARJU) for t in hic.TIMES[1:]}

    def run(self, phys, kw, times):
        times = (0,) + tuple(t for t in times if t != 0)
        raw = {t: POP.population_map(t, self.pop, self.rc, tau=TAU, phys=phys, kw=kw, pool=self.pool, pmin=PMIN)[0]
               for t in times}
        nm = hic.harju_normalise(raw, np.ones(G.N, bool))
        fits = dict(zip(times, self.pool.map(_fit, [(hic.HARJU_N[t], self.rc, hic.band_of(nm[t], K), self.warm.get(t))
                                                    for t in times])))
        for t, f in fits.items():
            self.warm[t] = f["theta"]
        rows = []
        for t in times[1:]:
            for s, d in hic.SCALES.items():
                E = extension(self.St[t], fits[t]["theta"], self.S0, fits[0]["theta"], d)
                for (b, arm), v in hic.band_means(E, hic.HARJU_N[t], d).items():
                    rows.append(dict(t=t, scale=s, band=b, arm=arm, E=v))
        return rows, {t: dict(rms_log=f["rms_log"], nfev=f["nfev"], status=f["status"]) for t, f in fits.items()}


def index(rows):
    return {(r["t"], r["scale"], r["band"], r["arm"]): r["E"] for r in rows}


def cal_keys():
    return [(t, CAL["scale"], b, a) for t in CAL["times"] for b in CAL["bands"] for a in ("right", "left")]


def heldout_keys(real):
    keys = []
    for (t, s, b, a), v in real.items():
        if b not in ("near", "far", "behind") or not np.isfinite(v):
            continue
        if t in (10, 60, 75) or (t in (30, 45) and s in (20, 80)):
            keys.append((t, s, b, a))
    return keys


def rms(model, real, keys):
    d = [model[k] - real[k] for k in keys if np.isfinite(model.get(k, np.nan)) and np.isfinite(real[k])]
    return float(100 * np.sqrt(np.mean(np.square(d)))) if d else float("nan")


def to_params(cand, z):
    p = {}
    for (name, (lo, hi, sc)), zi in zip(cand["free"].items(), z):
        zi = float(np.clip(zi, 0.0, 1.0))
        p[name] = lo * (hi / lo) ** zi if sc == "log" else lo + (hi - lo) * zi
    return p


def calibrate(name, cand, ev, real, log):
    keys = cal_keys()
    hist = []

    def obj(z):
        p = to_params(cand, z)
        rows, _ = ev.run(cand["phys"], kw_for(cand, p), CAL["times"])
        val = rms(index(rows), real, keys)
        hist.append(dict(params=p, cal_rms_pp=val))
        log(f"  {name} {json.dumps({k: round(v, 4) for k, v in p.items()})} cal RMS {val:.3f} pp")
        return val

    nf = len(cand["free"])
    if nf == 0:
        return {}, hist
    grid1 = (0.1, 0.5, 0.9) if nf >= 2 else (0.0, 0.25, 0.5, 0.75, 1.0)
    best = min((obj(np.array(z)), z) for z in itertools.product(grid1, repeat=nf))
    res = minimize(obj, np.array(best[1], float), method="Nelder-Mead",
                   options=dict(xatol=0.02, fatol=0.01, maxfev=12 * nf, initial_simplex=None))
    zbest = res.x if res.fun <= best[0] else np.array(best[1], float)
    return to_params(cand, zbest), hist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    t0 = time.perf_counter()
    val = json.loads((OUT / "validation.json").read_text())
    rc = val["rc"]
    real = index([dict(t=r["t"], scale=r["scale"], band=r["band"], arm=r["arm"], E=r["surrogate_pp"] / 100)
                  for r in val["V2_coh"]["absolute"]["rows"]])
    harju = index(val["harju_bands"])
    pop = POP.dispersion_params()
    outf = OUT / "candidates.json"
    out = json.loads(outf.read_text()) if outf.exists() else {}
    logf = open(OUT / "candidates_log.txt", "a", encoding="utf-8")

    def log(s):
        print(s, flush=True)
        logf.write(s + "\n")
        logf.flush()

    hk = heldout_keys(real)
    with POP.make_pool(args.workers) as pool:
        for name, cand in CANDIDATES.items():
            if args.only and name not in args.only:
                continue
            log(f"[{time.perf_counter() - t0:.0f}s] {name}")
            ev = Evaluator(rc, pop, pool)
            p, hist = calibrate(name, cand, ev, real, log)
            rows, fitinfo = ev.run(cand["phys"], kw_for(cand, p), hic.TIMES[1:])
            m = index(rows)
            out[name] = dict(phys=cand["phys"], fixed=cand["fixed"], free_bounds=cand["free"], params=p,
                             n_free=len(cand["free"]), cal_rms_pp=rms(m, real, cal_keys()),
                             heldout_rms_pp=rms(m, real, hk), heldout_rms_vs_harju_pp=rms(m, harju, hk),
                             cal_rms_vs_harju_pp=rms(m, harju, cal_keys()),
                             rows=rows, fit=fitinfo, history=hist)
            log(f"  -> {name} params {p} cal {out[name]['cal_rms_pp']:.3f} held-out {out[name]['heldout_rms_pp']:.3f} pp")
            outf.write_text(json.dumps(out, indent=1, default=float))
    log(f"done {time.perf_counter() - t0:.0f}s")


if __name__ == "__main__":
    main()
