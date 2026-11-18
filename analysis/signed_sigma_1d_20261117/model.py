"""One-dimensional signed superhelical density on a replicating chromosome arm.

Units: x in kb (genomic distance from ori along one arm), t in min, sigma
dimensionless (excess linking / relaxed linking). Linking content of a parent
cell of length dx is (1+sigma)*dx in units of 1000/h turns (h = 10.5 bp/turn).

Parent (unreplicated, x > x_f):
    d_t sigma = D d_xx sigma - k_eff(sigma) (sigma - sigma0)_+ ,
    k_eff = k * (1 + (gapr_stim-1) * theta(sigma)),  theta = GapR occupancy proxy.
    Optional topological barriers: interfaces on a lattice (spacing, phase) whose transport
    conductance is multiplied by barrier_perm; replication removes a barrier when the fork passes.
    Fork boundary (continuum): D d_x sigma = -(1-phi) v (1+sigma_f); ter: no flux;
    with a torque cap the fork value is held at sigma_cap (obstacle) and the excess diverted.
    Discretisation: finite volumes with a fork-tracking front cell spanning
    [x_f, (i_f+1)dx] (volume 0.5dx..1.5dx). As the fork consumes a length delta,
    the consumed linking (1+sigma_f)delta is re-injected into the front cell
    except a fraction phi removed at the fork (gyrase/topo IV at the replisome);
    when the front volume drops below 0.5dx it merges with the next cell (the
    passed cell becomes a daughter). This is the conservative discretisation of
    the flux condition above. Optional torque cap: the front cell is clipped at
    sigma_cap, the excess diverted behind the fork (swivelling; ledger only).
Daughters (replicated, x < x_f): born at sigma_born, relax to sigma0 at rate k_d,
    transported with D_d (0: local; finite: diffusion; inf: well-mixed pool).
Exact ledger: parent linking + fork sink + removed + capped = initial parent linking.

Observation: per-cell compaction factor g(sigma) = 1 - c(|sigma - sigma_H|),
    c(s) = c0 * (s / s_ref)^m (clipped at C_MAX), sigma_H = gapr_twist * theta(sigma);
    mean endpoint distance of a window of length s relative to the t=0 state:
    E = sqrt(mean_window g^2) / g(sigma0_t0) - 1   (Gaussian sum of segment sizes).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.linalg import solve_banded

C_MAX = 0.6
KBT = 4.1                 # pN nm
OMEGA0 = 2 * np.pi / 3.57  # rad/nm


@dataclass(frozen=True)
class Params:
    sigma0: float = -0.04
    D: float = 600.0          # kb^2/min
    k: float = 0.1            # 1/min
    phi: float = 0.9
    sigma_cap: float = np.inf
    gapr_stim: float = 3.0    # 1 = off
    gapr_twist: float = 0.013  # 0 = off
    gapr_mid: float = 0.0
    gapr_width: float = 0.01
    sigma_born: float = 0.0
    k_d: float = 0.06         # 1/min
    D_d: float = 0.0          # kb^2/min; np.inf = well-mixed pool
    dx: float = 1.0           # kb
    dt: float = 0.02          # min
    L_half: float = 2025.0    # kb
    barrier_spacing: float = np.inf  # kb; topological barriers on a lattice (inf = none)
    barrier_perm: float = 1.0        # interface conductance multiplier at a barrier (0 = closed)
    barrier_offset: float = 0.0      # kb, lattice phase


def theta(s, p: Params):
    z = np.clip((s - p.gapr_mid) / p.gapr_width, -50, 50)
    return 1.0 / (1.0 + np.exp(-z))


def _implicit(u, a, kdt, rhs_add):
    """Solve (1 + kdt_i) u_i - a (u_{i-1} - 2u_i + u_{i+1}) = u_i^old + rhs_add_i, no-flux ends."""
    n = u.size
    if n == 0:
        return u
    if n == 1 or a == 0.0:
        return (u + rhs_add) / (1.0 + kdt)
    ab = np.zeros((3, n))
    diag = 1.0 + kdt + 2 * a
    diag = np.array(diag, dtype=float, copy=True) if np.ndim(diag) else np.full(n, diag)
    diag[0] -= a
    diag[-1] -= a
    ab[0, 1:] = -a
    ab[1] = diag
    ab[2, :-1] = -a
    return solve_banded((1, 1), ab, u + rhs_add)


def _implicit_parent(u, vol, D, dx, dt, kdt, sigma0, cap=np.inf, gmult=None):
    """Implicit FV diffusion + linear removal with a variable-volume first cell; no-flux ends.

    If the unconstrained solution puts the front cell above `cap`, the step is re-solved with
    the front cell held at `cap` (Dirichlet; fork swivelling removes the excess within the
    step). Returns (new, capped_amount) where capped_amount closes the linking ledger exactly.
    """
    n = u.size
    if n == 1:
        new = (u + kdt * sigma0) / (1.0 + kdt)
        if new[0] > cap:
            c = (u[0] - kdt[0] * (cap - sigma0) - cap) * vol[0]
            return np.array([cap]), float(c)
        return new, 0.0
    G = np.full(n - 1, D / dx)
    G[0] = D / (0.5 * (vol[0] + dx))
    if gmult is not None:
        G = G * gmult
    diag = vol * (1.0 + kdt)
    diag[:-1] += dt * G
    diag[1:] += dt * G
    ab = np.zeros((3, n))
    ab[0, 1:] = -dt * G
    ab[1] = diag
    ab[2, :-1] = -dt * G
    rhs = vol * (u + kdt * sigma0)
    new = solve_banded((1, 1), ab, rhs)
    if not new[0] > cap:
        return new, 0.0
    ab[0, 1] = 0.0
    ab[1, 0] = 1.0
    rhs = rhs.copy()
    rhs[0] = cap
    new = solve_banded((1, 1), ab, rhs)
    # ledger: content_old - removal(new) - content_new = diverted by the cap
    capped = float((vol * u).sum() - (kdt * (new - sigma0) * vol).sum() - (vol * new).sum())
    return new, capped


def run(p: Params, fork_t, fork_x, obs_times, t_end=None):
    """Integrate; return snapshots at obs_times and the ledger history."""
    n = int(round(p.L_half / p.dx))
    xc = (np.arange(n) + 0.5) * p.dx
    sig = np.full(n, p.sigma0)          # parent value (valid for i >= i_f)
    sd = np.full(n, np.nan)             # daughter value (valid for i < i_f)
    i_f = 0                              # front parent cell, spans [xf_cur, (i_f+1)dx]
    xf_cur = 0.0
    t_init = fork_t[0]
    t_end = max(obs_times) if t_end is None else t_end
    grid = np.unique(np.r_[np.arange(0.0, t_end, p.dt), obs_times, t_end])
    led = dict(initial=float(((1 + sig) * p.dx).sum()), fork_sink=0.0, removed=0.0, capped=0.0,
               born=0.0, gyrase_daughters=0.0)
    gmult_all = np.ones(max(n - 1, 0))
    if np.isfinite(p.barrier_spacing):
        b = p.barrier_offset % p.barrier_spacing
        while b < p.L_half:
            ib = int(round(b / p.dx)) - 1  # interface between cells ib and ib+1 at (ib+1)*dx
            if 0 <= ib < n - 1:
                gmult_all[ib] = p.barrier_perm
            b += p.barrier_spacing
    snaps, ledger_err, sigma_front = {}, [], []
    obs = set(float(o) for o in obs_times)
    if 0.0 in obs:
        snaps[0.0] = _snap(0.0, sig, sd, i_f, xc, 0.0, p)
    t = 0.0
    for t1 in grid[1:]:
        dt = t1 - t
        xf = np.interp(t1, fork_t, fork_x) if t1 >= t_init else 0.0
        # 1. fork consumes the front cell; consumed linking re-injected (1-phi), merge at 0.5dx
        while xf > xf_cur + 1e-12 and i_f < n - 1:
            vf = (i_f + 1) * p.dx - xf_cur
            eps = min(xf - xf_cur, vf - 0.5 * p.dx) if vf > 0.5 * p.dx else 0.0
            if eps > 0.0:
                lk = (1.0 + sig[i_f]) * eps
                led["fork_sink"] += p.phi * lk
                content = (1.0 + sig[i_f]) * vf - p.phi * lk
                xf_cur += eps
                vf -= eps
                sig[i_f] = content / vf - 1.0
            if vf <= 0.5 * p.dx + 1e-12:
                # merge front cell into next; cell i_f becomes a daughter (centre passed)
                content = (1.0 + sig[i_f]) * vf + (1.0 + sig[i_f + 1]) * p.dx
                sig[i_f + 1] = content / (vf + p.dx) - 1.0
                sd[i_f] = p.sigma_born
                led["born"] += p.sigma_born * p.dx
                i_f += 1
        # 2. parent transport + removal (implicit; rates lagged)
        u = sig[i_f:]
        vol = np.full(u.size, float(p.dx), dtype=float)
        vol[0] = (i_f + 1) * p.dx - xf_cur
        th = theta(u, p)
        keff = p.k * (1.0 + (p.gapr_stim - 1.0) * th) * (u > p.sigma0)
        # 3. torque cap at the fork enforced inside the implicit step (swivelling)
        new, capped = _implicit_parent(u, vol, p.D, p.dx, dt, keff * dt, p.sigma0, cap=p.sigma_cap,
                                       gmult=gmult_all[i_f:])
        led["removed"] += float((keff * dt * (new - p.sigma0) * vol).sum())
        led["capped"] += capped
        sig[i_f:] = new
        # 4. daughters
        if i_f > 0:
            w = sd[:i_f]
            if np.isinf(p.D_d):
                m = w.mean()
                m_new = p.sigma0 + (m - p.sigma0) * np.exp(-p.k_d * dt)
                led["gyrase_daughters"] += (m_new - m) * i_f * p.dx
                sd[:i_f] = m_new
            elif p.D_d == 0.0:
                w_new = p.sigma0 + (w - p.sigma0) * np.exp(-p.k_d * dt)
                led["gyrase_daughters"] += float((w_new - w).sum() * p.dx)
                sd[:i_f] = w_new
            else:
                w_new = _implicit(w, p.D_d * dt / p.dx**2, np.full(i_f, p.k_d * dt), np.full(i_f, p.k_d * dt * p.sigma0))
                led["gyrase_daughters"] += float((w_new - w).sum() * p.dx)
                sd[:i_f] = w_new
        t = t1
        parent_lk = float(((1 + sig[i_f + 1:]) * p.dx).sum() + (1 + sig[i_f]) * ((i_f + 1) * p.dx - xf_cur))
        ledger_err.append(parent_lk + led["fork_sink"] + led["removed"] + led["capped"] - led["initial"])
        sigma_front.append((t, sig[i_f]))
        if any(abs(t - o) < 1e-9 for o in obs):
            snaps[round(t, 9)] = _snap(t, sig, sd, i_f, xc, xf, p)
    return dict(snaps=snaps, ledger=led, ledger_err=np.array(ledger_err),
                sigma_front=np.array(sigma_front), xc=xc)


def _snap(t, sig, sd, i_f, xc, xf, p):
    s = sig.copy()
    s[:i_f] = sd[:i_f]
    return dict(t=t, sigma=s, i_f=i_f, xf=xf, replicated=np.arange(xc.size) < i_f)


# ---------------------------------------------------------------- observation
def g_of_sigma(s, p: Params, c0: float, m: float, s_ref: float):
    th = theta(s, p)
    centre = p.gapr_twist * th
    c = np.minimum(c0 * (np.abs(s - centre) / s_ref) ** m, C_MAX)
    return 1.0 - c


def window_E(snap, xs, scale_kb, p: Params, c0, m, s_ref, sigma0_t0):
    """E at window centres xs (kb) for endpoint separation scale_kb."""
    s = snap["sigma"]
    g2 = g_of_sigma(s, p, c0, m, s_ref) ** 2
    cs = np.r_[0.0, np.cumsum(g2)]
    dx = p.dx
    lo = np.clip(np.round((np.asarray(xs) - scale_kb / 2) / dx).astype(int), 0, s.size)
    hi = np.clip(np.round((np.asarray(xs) + scale_kb / 2) / dx).astype(int), 0, s.size)
    mean = (cs[hi] - cs[lo]) / np.maximum(hi - lo, 1)
    gref = g_of_sigma(np.array([sigma0_t0]), p, c0, m, s_ref)[0]
    return np.sqrt(mean) / gref - 1.0


def torque_pN_nm(sigma, P_nm=24.0):
    return KBT * P_nm * OMEGA0 * sigma


def steady_front(p: Params, v: float):
    """Analytic fork-frame steady excess for constant v, constant k (GapR off), no cap."""
    ell = 2 * p.D / (v + np.sqrt(v * v + 4 * p.D * p.k))
    q = (1 - p.phi) * v
    delta0 = q * (1 + p.sigma0) / (p.D / ell - q)
    return delta0, ell
