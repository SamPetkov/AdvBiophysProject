"""Layer B: synthetic population Hi-C with the measured fork dispersion.

Initiation times t_i ~ N(m, sd^2) (fork-dispersion fit, analysis/fork_dispersion_20261117). Each arm's
fork is at X = v_arm (t - t_i)+, capped at the terminus; bin k is replicated when its centre distance
x_truth(k) < X, i.e. when t_i < tb_k = t - x_k / v. The replicated set is piecewise constant in t_i, so
the population integral is done exactly over the intervals between consecutive tb_k (normal
probabilities), with each interval's ages evaluated at the conditional mean initiation time.
Fully replicated cells are two disconnected sisters. A fraction (1 - a) of cells never replicates
(a = fitted read-count gain; the mixture reproduces the fitted copy-number profile exactly). a = 1 is
the ideal-gain sensitivity.

Per-cell geometry (Layer A) is supplied by a physics function: lam_fn(topo, cell) -> v_node, where
cell has ages (N,), x (N,), XR, XL, t, ti. T1 (no mechanics) is v_node = 1.
"""
from __future__ import annotations

import json
import os
import pathlib
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.special import ndtr

from gnet import HALF, IDX, N, NH, Topo, cell_map, cohesion_weight, x_truth

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def dispersion_params():
    p = json.loads((ROOT / "analysis/fork_dispersion_20261117/results/fork_dispersion.json").read_text())
    p = p["async_fit_30_45_60"]["params"]
    return dict(m=p["m_init_min"], sd=p["sd_init_min"], vR=p["vR_kb_per_min"], vL=p["vL_kb_per_min"],
                a=p["gain_a"])


def states(t, m, sd, vR, vL, pmin=1e-7):
    x = x_truth(IDX)
    v = np.where(IDX <= NH, vR, vL)
    tb = t - x / v
    bps = np.unique(tb)
    lo = np.r_[-np.inf, bps]
    hi = np.r_[bps, np.inf]
    a, b = (lo - m) / sd, (hi - m) / sd
    prob = ndtr(b) - ndtr(a)
    phi = lambda z: np.where(np.isfinite(z), np.exp(-0.5 * np.square(np.where(np.isfinite(z), z, 0))) / np.sqrt(2 * np.pi), 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        tmean = m + sd * (phi(a) - phi(b)) / prob
    out = []
    for k in range(len(lo)):
        if prob[k] < pmin:
            continue
        ti = float(tmean[k])
        rep = tb > ti
        ages = np.where(rep, tb - ti, np.nan)
        out.append(dict(prob=float(prob[k]), ti=ti, ti_lo=float(lo[k]), ti_hi=float(hi[k]), t=t, rep=rep,
                        ages=ages, x=x, vR=vR, vL=vL,
                        XR=min(vR * max(t - ti, 0.0), HALF), XL=min(vL * max(t - ti, 0.0), HALF)))
    return out


# ------------------------------------------------------------------ physics registry (Layer A)
def lam_T1(topo, cell, **kw):
    return np.ones(topo.n)


from physics import REGISTRY  # noqa: E402

PHYSICS = {"T1": lam_T1, **REGISTRY}


def _cell(args):
    cell, rc, tau, phys, kw = args
    topo = Topo(cell["rep"])
    v_node = PHYSICS[phys](topo, cell, **kw)
    w = cohesion_weight(cell["ages"], cell["x"], *tau) if tau is not None else np.zeros(N)
    return cell["prob"] * cell_map(topo, v_node, rc, w)


def population_map(t, pop, rc, tau=(2.0, 25.0), phys="T1", kw=None, pool=None, pmin=1e-7):
    kw = kw or {}
    cells = states(t, pop["m"], pop["sd"], pop["vR"], pop["vL"], pmin)
    ptot = sum(c["prob"] for c in cells)
    args = [(c, rc, tau, phys, kw) for c in cells]
    maps = pool.map(_cell, args, chunksize=4) if pool is not None else map(_cell, args)
    C = np.zeros((N, N))
    for mp in maps:
        C += mp
    C /= ptot
    a = pop.get("a", 1.0)
    if a < 1.0:
        unrep = dict(prob=1.0, ti=np.inf, ti_lo=np.inf, ti_hi=np.inf, t=t, rep=np.zeros(N, bool),
                     ages=np.full(N, np.nan), x=x_truth(IDX), vR=pop["vR"], vL=pop["vL"], XR=0.0, XL=0.0)
        C = a * C + (1.0 - a) * _cell((unrep, rc, tau, phys, kw))
    return C, dict(n_states=len(cells), p_covered=ptot)


def make_pool(workers=None):
    return ProcessPoolExecutor(max_workers=workers or min(12, os.cpu_count() or 1))
