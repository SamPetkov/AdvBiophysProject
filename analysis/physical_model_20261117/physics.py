"""Layer A: per-cell local length factor lambda for each candidate (spec section 3).

Each function returns v_node = lambda^2 for every node of the cell's topology (copy 0 = ring,
copy 1 = second sister). x is the arm distance (bin centre), the fork of each arm is at XR / XL,
ages are minutes since a replicated bin was replicated, tau_c = t - t_i is time since initiation.

N1   Harju Eq. 5 (v2 Methods): rest length l0 (1 + 0.1 exp(-s / 600 kb)) behind (s = distance to the
     fork), l0 (1 - 0.1 exp(-s / 100 kb)) ahead, ahead part from 5 min after the cell's initiation.
P1   Signed supercoiling with native baseline sigma0 = -0.035 (free/torsionally active fraction).
     Ahead: the domain between the fork and the next barrier (barriers every l_d kb, fixed genomic
     lattice, removed by the fork) is held at sigma_rot (swivel cap; the fork's (+) turns fill a
     <= 50-kb domain in < 0.1 min, so the cap is reached at once). Beyond it sigma0.
     Behind: daughters born at sigma = 0, restored by gyrase: sigma0 (1 - exp(-age / tau_g)).
     lambda = L(sigma) / L(sigma0), L = 1 - c(|sigma - sigma_H|), c from Joyeux 2020 Fig. 3
     (relative Rg; linear interpolation, flat beyond 0.078). Sub-bin resolution 1 kb, fork position
     averaged over the state's interval (10 samples): v = <L^2> / L(sigma0)^2.
P1G  P1 with GapR: compaction centre sigma_H = 0.013 * theta(sigma), theta logistic (mid 0,
     width 0.01), as in the earlier signed-sigma model. (Removal stimulation does not enter: the
     cap-limited domain does not depend on removal.)
P2   NAP eviction with slow turnover: fork releases the parental NAPs, daughters are born empty,
     released NAPs rebind uniformly over all DNA, exchange at k_off = 1 / tau_off (110 min), pool
     conserved. lambda = 1 + kappa (theta / theta0 - 1).
P3   Global density: lambda = 1 - beta f_rep (f_rep = replicated fraction of the cell's genome).
"""
from __future__ import annotations

import numpy as np

from gnet import BIN, HALF, IDX, N, NH

SIGMA0 = -0.035
JOY_S = np.array([0.0, 0.027, 0.052, 0.065, 0.078])
JOY_C = np.array([0.0, 0.044, 0.071, 0.079, 0.084])
SUB = 10        # 1-kb sub-grid per 10-kb bin
NX = 10         # fork-position samples per state


def c_joy(s):
    return np.interp(np.abs(s), JOY_S, JOY_C)


def L_of(s, gapr=False):
    if gapr:
        th = 1.0 / (1.0 + np.exp(-np.clip(s / 0.01, -50, 50)))
        s = s - 0.013 * th
    return 1.0 - c_joy(s)


def _arm_fork(cell):
    right = IDX <= NH
    return right, np.where(right, cell["XR"], cell["XL"])


def _nodes(topo, v_bin0, v_bin1):
    """Copy-0 nodes take v_bin0, copy-1 nodes (replicated bins) take v_bin1."""
    v = np.empty(topo.n)
    v[:N] = v_bin0
    v[N:] = v_bin1[topo.arc]
    return v


def lam_N1(topo, cell, **kw):
    if not cell["rep"].any():
        return np.ones(topo.n)
    x = cell["x"]
    _, X = _arm_fork(cell)
    rep = cell["rep"]
    lam = np.ones(N)
    beh = 1.0 + 0.1 * np.exp(-np.maximum(X - x, 0.0) / 600.0)
    lam[rep] = beh[rep]
    if cell["t"] - cell["ti"] >= 5.0:
        ah = 1.0 - 0.1 * np.exp(-np.maximum(x - X, 0.0) / 100.0)
        lam[~rep] = ah[~rep]
    v = lam ** 2
    return _nodes(topo, v, v)


def _p1(topo, cell, sigma_rot, tau_g, l_d, gapr):
    rep = cell["rep"]
    if not rep.any():
        return np.ones(topo.n)
    Lref = L_of(np.array(SIGMA0), gapr)
    x = cell["x"]
    right, X = _arm_fork(cell)
    # behind: daughters (both copies)
    sd = SIGMA0 * (1.0 - np.exp(-np.nan_to_num(cell["ages"], nan=0.0) / tau_g))
    v_beh = (L_of(sd, gapr) / Lref) ** 2
    # ahead: fork-position samples over the state's interval
    ti_lo, ti_hi = cell.get("ti_lo", cell["ti"]), cell.get("ti_hi", cell["ti"])
    t = cell["t"]
    fr = (np.arange(NX) + 0.5) / NX
    if np.isfinite(ti_lo) and np.isfinite(ti_hi):
        tis = ti_lo + fr * (ti_hi - ti_lo)
    else:
        tis = np.full(NX, cell["ti"])
    vR, vL = cell["vR"], cell["vL"]
    y = x[:, None] + (np.arange(SUB) + 0.5 - SUB / 2) * (BIN / SUB)        # N x SUB positions (kb)
    Lr2 = (L_of(np.array(sigma_rot), gapr) / Lref) ** 2
    acc = np.zeros(N)
    for tk in tis:
        Xs = np.where(right, np.minimum(vR * max(t - tk, 0.0), HALF), np.minimum(vL * max(t - tk, 0.0), HALF))
        B = (np.floor(Xs / l_d) + 1.0) * l_d                                   # next barrier ahead
        front = (y < B[:, None])
        acc += np.mean(np.where(front, Lr2, 1.0), axis=1)
    v_ah = acc / len(tis)
    v0 = np.where(rep, v_beh, v_ah)
    return _nodes(topo, v0, v_beh)


def lam_P1(topo, cell, sigma_rot=0.03, tau_g=10.0, l_d=25.0, **kw):
    return _p1(topo, cell, sigma_rot, tau_g, l_d, gapr=False)


def lam_P1G(topo, cell, sigma_rot=0.03, tau_g=10.0, l_d=25.0, **kw):
    return _p1(topo, cell, sigma_rot, tau_g, l_d, gapr=True)


# ---------------------------------------------------------------- P2: NAP eviction, pool conserved
_P2_CACHE = {}


def _p2_tables(tau_off, v_kb_min, dt=0.01, tmax=120.0):
    key = (tau_off, round(v_kb_min, 6))
    if key in _P2_CACHE:
        return _P2_CACHE[key]
    k = 1.0 / tau_off
    L0 = N * BIN
    P = L0                                     # theta0 = 1 per kb on L0 kb
    ts = np.arange(0.0, tmax + dt, dt)
    th_u = np.empty_like(ts)
    u = np.empty_like(ts)
    th = 1.0
    for i, tau in enumerate(ts):
        rep_len = min(2.0 * v_kb_min * tau, L0)
        L = L0 + rep_len
        release = 2.0 * v_kb_min * th if rep_len < L0 else 0.0
        u[i] = (k * P + release) / L
        th_u[i] = th
        th += dt * (-k * th + u[i])
    U = np.concatenate([[0.0], np.cumsum(0.5 * (u[1:] * np.exp(k * ts[1:]) + u[:-1] * np.exp(k * ts[:-1])) * dt)])
    _P2_CACHE[key] = (ts, th_u, U, k)
    return _P2_CACHE[key]


def lam_P2(topo, cell, kappa=-0.1, tau_off=110.0, **kw):
    rep = cell["rep"]
    if not rep.any():
        return np.ones(topo.n)
    tau_c = cell["t"] - cell["ti"]
    v = 0.5 * (cell["vR"] + cell["vL"])
    ts, th_u, U, k = _p2_tables(tau_off, v)
    thu = np.interp(tau_c, ts, th_u)
    ages = np.nan_to_num(cell["ages"], nan=0.0)
    Ut = np.interp(tau_c, ts, U)
    Ub = np.interp(np.maximum(tau_c - ages, 0.0), ts, U)
    thd = np.exp(-k * tau_c) * (Ut - Ub)
    theta = np.where(rep, thd, thu)
    lam = np.maximum(1.0 + kappa * (theta - 1.0), 0.05)
    lam_d = np.maximum(1.0 + kappa * (thd - 1.0), 0.05)
    return _nodes(topo, lam ** 2, lam_d ** 2)


def lam_P3(topo, cell, beta=0.05, **kw):
    f = cell["rep"].mean()
    lam = max(1.0 - beta * f, 0.05)
    return np.full(topo.n, lam ** 2)


def lam_sum(topo, cell, parts=(), **kw):
    """Declared combination: product of lambda factors (sum of log lambda) of the listed parts."""
    v = np.ones(topo.n)
    for name, p in parts:
        v *= REGISTRY[name](topo, cell, **p)
    return v


# ---------------------------------------------------------------- behind-fork-only candidates (brief 20 Nov)
def lam_M1(topo, cell, tau_g=10.0, **kw):
    """M1: daughter DNA born relaxed (sigma = 0), gyrase restores sigma0 with time constant tau_g.
    lambda = L(sigma_d) / L(sigma0) on both daughter copies (Joyeux 2020 compaction map); parent DNA lambda = 1."""
    rep = cell["rep"]
    if not rep.any():
        return np.ones(topo.n)
    Lref = L_of(np.array(SIGMA0))
    sd = SIGMA0 * (1.0 - np.exp(-np.nan_to_num(cell["ages"], nan=0.0) / tau_g))
    v_beh = (L_of(sd) / Lref) ** 2
    return _nodes(topo, np.where(rep, v_beh, 1.0), v_beh)


def lam_M2(topo, cell, kappa=-0.3, tau_off=110.0, **kw):
    """M2: NAP (HU / GapR) evicted at the fork, daughters re-loaded from a conserved pool with slow exchange
    (tau_off = 110 min); lambda = 1 + kappa (theta_d - 1) on daughters only; parent DNA kept at lambda = 1."""
    rep = cell["rep"]
    if not rep.any():
        return np.ones(topo.n)
    tau_c = cell["t"] - cell["ti"]
    v = 0.5 * (cell["vR"] + cell["vL"])
    ts, th_u, U, k = _p2_tables(tau_off, v)
    ages = np.nan_to_num(cell["ages"], nan=0.0)
    thd = np.exp(-k * tau_c) * (np.interp(tau_c, ts, U) - np.interp(np.maximum(tau_c - ages, 0.0), ts, U))
    lam_d = np.maximum(1.0 + kappa * (thd - 1.0), 0.05)
    return _nodes(topo, np.where(rep, lam_d ** 2, 1.0), lam_d ** 2)


REGISTRY = {"N1": lam_N1, "P1": lam_P1, "P1G": lam_P1G, "P2": lam_P2, "P3": lam_P3, "SUM": lam_sum,
            "M1": lam_M1, "M2": lam_M2}
