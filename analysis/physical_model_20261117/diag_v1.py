"""Diagnose the V1 recovery failure: surrogate alone (raw synthetic maps) vs with the authors'
normalisation, and the split of the error into a uniform offset and a position-dependent part.
Same imposed profile and seed as run_validation.v1_recovery. Output: results/diag_v1.json
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import json  # noqa: E402
import pathlib  # noqa: E402
import sys  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gnet as G  # noqa: E402
import hic  # noqa: E402
from run_validation import K, TAU, V_HARJU  # noqa: E402
from surrogate import Surrogate, extension  # noqa: E402


def one(args):
    t, normalise, rc, imposed = args
    rng = np.random.default_rng(20261117)
    x = G.x_harju(G.IDX)
    smooth = np.convolve(rng.standard_normal(G.N + 40), np.ones(9) / 9, "same")[20:-20]
    th0 = 0.05 * smooth / smooth.std() if imposed in ("both", "baseline_only") else np.zeros(G.N)
    n = hic.HARJU_N[t]
    xi = x - G.BIN * (n + 0.5)
    g = np.where(xi > 0, 1 - 0.05 * np.exp(-xi / 100.0), 1 + 0.05 * np.exp(xi / 300.0))
    tht = th0 + (np.log(g) if imposed in ("both", "fork_only") else 0.0)
    S0 = Surrogate(-1, rc, K=K, tau=TAU, v_model=V_HARJU)
    St = Surrogate(n, rc, K=K, tau=TAU, v_model=V_HARJU)
    T0, Tt = G.Topo(np.zeros(G.N, bool)), G.Topo(G.harju_rep(n))
    raw = {0: G.cell_map(T0, np.exp(2 * th0)[T0.node_bin], rc, np.zeros(G.N)),
           t: G.cell_map(Tt, np.exp(2 * tht)[Tt.node_bin], rc, St.w)}
    valid = np.ones(G.N, bool)
    maps = hic.harju_normalise(raw, valid) if normalise else raw
    f0 = S0.fit(hic.band_of(maps[0], K), valid)
    ft = St.fit(hic.band_of(maps[t], K), valid)
    out = dict(t=t, normalise=normalise, imposed=imposed, status=(f0["status"], ft["status"]),
               nfev=(f0["nfev"], ft["nfev"]), rms_log=(f0["rms_log"], ft["rms_log"]),
               theta0_err_max=float(np.max(np.abs(f0["theta"] - th0))),
               theta0_offset=float(np.mean(f0["theta"] - th0)),
               thetat_err_max=float(np.max(np.abs(ft["theta"] - tht))),
               thetat_offset=float(np.mean(ft["theta"] - tht)))
    for s, d in hic.SCALES.items():
        e = 100 * (extension(St, ft["theta"], S0, f0["theta"], d) - extension(St, tht, S0, th0, d))
        out[f"E{s}"] = dict(max_abs_pp=float(np.max(np.abs(e))), offset_pp=float(np.mean(e)),
                            max_abs_after_offset_pp=float(np.max(np.abs(e - np.mean(e)))))
    return out


def main():
    rc = json.loads((HERE / "results/validation.json").read_text())["rc"] if (HERE / "results/validation.json").exists() else 2.2138
    jobs = [(t, nmz, rc, imp) for t in (10, 30, 60) for nmz in (False, True) for imp in ("both", "fork_only", "baseline_only")]
    with ProcessPoolExecutor(max_workers=9) as pool:
        res = list(pool.map(one, jobs))
    (HERE / "results/diag_v1.json").write_text(json.dumps(res, indent=1))
    for r in res:
        print(r["t"], "norm" if r["normalise"] else "raw ", f"{r['imposed']:13s}", r["status"], r["nfev"],
              " E40 max %.3f off %.3f resid %.3f" % (r["E40"]["max_abs_pp"], r["E40"]["offset_pp"], r["E40"]["max_abs_after_offset_pp"]),
              " E20 max %.3f  E80 max %.3f" % (r["E20"]["max_abs_pp"], r["E80"]["max_abs_pp"]),
              " th0 off %.4f max %.4f" % (r["theta0_offset"], r["theta0_err_max"]))


if __name__ == "__main__":
    main()
