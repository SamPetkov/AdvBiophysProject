"""Phase 23: Independent Scientific Audit of Biophysics.pdf & Claude's Review +
Head-to-Head Fork-Front Compression Profiles C_{40kb}(d) Across Hypotheses H1a-H6.

Strictly local CPU computation. Does not modify any git-tracked file or any file
outside analysis/phase23_teammate_audit_and_fork_profiles_20261206/.

Outputs:
  results/phase23_fork_profiles_and_audit.json
"""
from __future__ import annotations

import json
import math
import pathlib
import sys
import time
from typing import Callable

import numpy as np
import pandas as pd
from scipy import integrate, optimize, special, stats

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "results"

# ---------------------------------------------------------------------------
# Constants from Biophysics.pdf parameter table (pp. 1-4)
# ---------------------------------------------------------------------------
SIGMA0 = -0.025       # resting bacterial superhelical density [3, 4]
B_HELIX = 10.5        # bp/turn [5]
C_WRITHE = 0.7        # writhe fraction [6, 7]
ALPHA_PDF = 0.8       # baseline uncoiled extension factor [3, 9]
L0_PDF = 10_000.0     # bp, mean exponential topological domain size [10, 3]
SIGMA_TG = 0.010      # gyrase activation threshold [1, 2]
EPS_G = 0.025         # gyrase crossover width [1, 2]
SIGMA_TI = -0.040     # Topo I activation threshold [1, 2]
EPS_I = 0.012         # Topo I crossover width [1, 2]
LP_DEFAULT = 50.0     # nm (PDF table: 45-50 nm)
B0_RISE = 0.34        # nm/bp
W_WINDOW = 40_000.0   # bp (Harju et al. n=8 * 2.5 kb each side = 40 kb)

# Fork speeds
V_FORK_ECOLI_KB_MIN = 43.0            # kb/min (~716.67 bp/s, prompt primary)
V_FORK_ECOLI_BP_S = V_FORK_ECOLI_KB_MIN * 1000.0 / 60.0
V_FORK_HARJU_BINS_KB_MIN = 27.54      # kb/min (10-75 min fork bins)
V_FORK_DISP_KB_MIN = 35.2             # kb/min (Hi-C dispersion fit)

# Readout grids & bands
D_GRID_KB = np.arange(0.0, 305.0, 5.0)
D_FIG4D_BINS_KB = np.arange(0.0, 101.0, 10.0)   # exact 11 Harju Fig. 4D bins (0..100 kb)
D_CLAUDE_TM3_KB = np.linspace(10.0, 100.0, 19)  # Claude's tm3_range_variants.py grid
BAND_NEAR = (25.0, 105.0)
BAND_FAR = (195.0, 305.0)


# ===========================================================================
# 1. Core Biophysics.pdf Equations (Eqs. 1-20)
# ===========================================================================
def gyrase_act(sigma: np.ndarray | float) -> np.ndarray | float:
    z = np.clip(-(np.asarray(sigma) - SIGMA_TG) / EPS_G, -500.0, 500.0)
    return 1.0 / (1.0 + np.exp(z))


def topoi_act(sigma: np.ndarray | float) -> np.ndarray | float:
    z = np.clip((np.asarray(sigma) - SIGMA_TI) / EPS_I, -500.0, 500.0)
    return 1.0 / (1.0 + np.exp(z))


A_TOPOI_AMP = float(gyrase_act(SIGMA0) / topoi_act(SIGMA0))  # Eq. (3): A(sigma0) = 0


def net_topo_activity(sigma: np.ndarray | float) -> np.ndarray | float:
    """Eq. (2): A(sigma)."""
    return gyrase_act(sigma) - A_TOPOI_AMP * topoi_act(sigma)


def sigma_star_eq4(rho: float) -> float:
    """Eq. (4): steady-state sigma* neglecting Topo I."""
    return float(SIGMA_TG + EPS_G * math.log(rho / (1.0 - rho)))


def rho_from_sigma_eq4(sigma: float) -> float:
    """Inverse of Eq. (4)."""
    return float(gyrase_act(sigma))


def sigma_star_exact(rho: float) -> float:
    """Exact root of A(sigma*) = rho (Eqs. 1-2 without neglecting Topo I)."""
    return float(optimize.brentq(lambda s: float(net_topo_activity(s)) - rho, -0.5, 0.8, xtol=1e-13, rtol=1e-13))


def rho_from_sigma_exact(sigma: float) -> float:
    """Exact rho = A(sigma) including Topo I."""
    return float(net_topo_activity(sigma))


def k_tilde(lp_nm: float = LP_DEFAULT) -> float:
    """Dimensionless bending constant K/kBT in bp (Eq. 8 & 11)."""
    return float(2.0 * math.pi**2 * lp_nm / B0_RISE)


def sbar_eq11(sigma: float, lp_nm: float = LP_DEFAULT) -> float:
    """Eq. (11): equilibrium plectoneme loop fraction s_bar(|sigma|)."""
    ns = C_WRITHE * abs(sigma) / B_HELIX
    x = ns * k_tilde(lp_nm)
    if x <= 0.0:
        return 0.0
    return float(0.5 * x * (math.sqrt(1.0 + 4.0 / x) - 1.0))


def sbar_eq10_exact_log(sigma: float, lp_nm: float = LP_DEFAULT) -> float:
    """Exact root of Eq. (10) retaining full ln((1-sbar)/(1-sbar-ns)) without small-ns linearization."""
    ns = C_WRITHE * abs(sigma) / B_HELIX
    if ns <= 0.0:
        return 0.0
    kt = k_tilde(lp_nm)

    def f(sb: float) -> float:
        return -(ns**2) * kt / (sb**2) + math.log((1.0 - sb) / (1.0 - sb - ns))

    lo = 1e-12
    hi = 1.0 - ns - 1e-12
    return float(optimize.brentq(f, lo, hi, xtol=1e-13, rtol=1e-13))


def sbar_discrete_finite_L(sigma: float, L_bp: int = 10_000, lp_nm: float = LP_DEFAULT) -> dict:
    """Exact discrete combinatorial minimization of F(S) = Ns^2 K/S - kBT ln C(L-S, Ns) for finite L."""
    kt = k_tilde(lp_nm)
    ns_cont = C_WRITHE * abs(sigma) * L_bp / B_HELIX
    Ns = max(1, int(round(ns_cont)))
    S_vals = np.arange(1, L_bp - Ns + 1, dtype=np.float64)
    # ln C(L-S, Ns) via gammaln
    log_omega = special.gammaln(L_bp - S_vals + 1.0) - special.gammaln(Ns + 1.0) - special.gammaln(L_bp - S_vals - Ns + 1.0)
    F_vals = (Ns**2) * kt / S_vals - log_omega
    idx = int(np.argmin(F_vals))
    S_opt = float(S_vals[idx])
    return dict(
        L_bp=int(L_bp),
        Ns_continuous=float(ns_cont),
        Ns_rounded=int(Ns),
        S_opt_bp=S_opt,
        sbar_discrete=S_opt / L_bp,
        loop_length_bp=S_opt / Ns,
        bending_energy_kBT=float(kt / (S_opt / Ns)),
    )


def sigma_for_sbar(sb: float, lp_nm: float = LP_DEFAULT) -> float:
    """Inverse of Eq. (11): x = sb^2 / (1 - sb) -> |sigma|."""
    x = sb**2 / (1.0 - sb)
    return float(x * B_HELIX / (C_WRITHE * k_tilde(lp_nm)))


# ---------------------------------------------------------------------------
# Remaining-length probability densities & survival functions
# ---------------------------------------------------------------------------
def make_e1_dist(L0: float = L0_PDF) -> tuple[Callable, Callable]:
    def pdf(L: float) -> float:
        return float(special.exp1(L / L0) / L0) if L > 0.0 else 0.0

    def sf(a: float) -> float:
        if a <= 0.0:
            return 1.0
        z = a / L0
        return float(math.exp(-z) - z * special.exp1(z))

    return pdf, sf


def make_exp_dist(L0: float = L0_PDF) -> tuple[Callable, Callable]:
    def pdf(L: float) -> float:
        return float(math.exp(-L / L0) / L0) if L >= 0.0 else 0.0

    def sf(a: float) -> float:
        return float(math.exp(-a / L0)) if a > 0.0 else 1.0

    return pdf, sf


def make_lognorm_rem_dist(mean_bp: float, shape_s: float) -> tuple[Callable, Callable, float]:
    """Correct length-biased remaining-length density p(L) = S_d(L)/E[L'] for lognormal L'."""
    mu = math.log(mean_bp) - 0.5 * shape_s**2
    dist = stats.lognorm(shape_s, scale=math.exp(mu))

    def pdf(L: float) -> float:
        return float(dist.sf(L) / mean_bp) if L >= 0.0 else 0.0

    def sf(a: float) -> float:
        if a <= 0.0:
            return 1.0
        z = (math.log(a) - mu) / shape_s
        return float((mean_bp * stats.norm.sf(z - shape_s) - a * stats.norm.sf(z)) / mean_bp)

    mean_rem = float(math.exp(2.0 * mu + 2.0 * shape_s**2) / (2.0 * mean_bp))
    return pdf, sf, mean_rem


def cw_eq20(x_bp: float, sb: float, pdf: Callable, sf: Callable, base_unc: float = ALPHA_PDF, w_bp: float = W_WINDOW) -> float:
    """Biophysics.pdf Eq. (20): window [x, x+w] ahead of the fork (requires x >= 0)."""
    r = (1.0 - sb) / base_unc
    f_full = math.sqrt(r) - 1.0
    tail = sf(w_bp + x_bp) * f_full
    part, _ = integrate.quad(
        lambda L: (math.sqrt((r - 1.0) * (L / w_bp) + 1.0) - 1.0) * pdf(L + x_bp),
        0.0,
        w_bp,
        epsabs=1e-12,
        epsrel=1e-12,
        limit=400,
    )
    return float(tail + part)


def cw_exact_straddle(
    d_bp: float,
    sb: float,
    pdf: Callable,
    sf: Callable,
    base_unc: float = ALPHA_PDF,
    w_bp: float = W_WINDOW,
    r_behind: float = 1.0,
) -> float:
    """Exact 40-kb window [d - w/2, d + w/2] centered at d >= 0 ahead of the fork.

    For d >= w/2: identical to Eq. (20) with x = d - w/2.
    For 0 <= d < w/2: segment [d - w/2, 0] of length w_beh = w/2 - d lies behind
    the fork (variance multiplier r_behind relative to baseline), and [0, d + w/2]
    of length w_ah = d + w/2 lies ahead, overlapping the active domain over
    L_tilde = min(w_ah, L_rem).
    """
    half_w = 0.5 * w_bp
    if d_bp >= half_w:
        return cw_eq20(d_bp - half_w, sb, pdf, sf, base_unc=base_unc, w_bp=w_bp)
    r = (1.0 - sb) / base_unc
    w_beh = half_w - d_bp
    w_ah = half_w + d_bp
    # Variance ratio = (r_behind * w_beh + r * L_tilde + 1.0 * (w_ah - L_tilde)) / w_bp
    #                = (r_behind * w_beh + w_ah + (r - 1) * L_tilde) / w_bp
    base_term = (r_behind * w_beh + w_ah) / w_bp
    f_full = math.sqrt(base_term + (r - 1.0) * (w_ah / w_bp)) - 1.0
    tail = sf(w_ah) * f_full
    part, _ = integrate.quad(
        lambda L: (math.sqrt(base_term + (r - 1.0) * (L / w_bp)) - 1.0) * pdf(L),
        0.0,
        w_ah,
        epsabs=1e-12,
        epsrel=1e-12,
        limit=400,
    )
    return float(tail + part)


def profile_clipped(d_kb: np.ndarray, sb: float, pdf: Callable, sf: Callable, base_unc: float = ALPHA_PDF) -> np.ndarray:
    """Claude's audit_t1_t2.py / tm3 convention: Cw(max(d - 20, 0))."""
    return np.array([cw_eq20(max(float(d) - 20.0, 0.0) * 1e3, sb, pdf, sf, base_unc=base_unc) for d in d_kb])


def profile_straddle(
    d_kb: np.ndarray, sb: float, pdf: Callable, sf: Callable, base_unc: float = ALPHA_PDF, r_behind: float = 1.0
) -> np.ndarray:
    """Exact Harju centered-window [d - 20, d + 20] convention."""
    return np.array([cw_exact_straddle(float(d) * 1e3, sb, pdf, sf, base_unc=base_unc, r_behind=r_behind) for d in d_kb])


def window_compression_given_L_and_sb(
    d_bp: np.ndarray, L_rem_bp: float, sb: float, base_unc: float = ALPHA_PDF, w_bp: float = W_WINDOW, straddle: bool = True
) -> np.ndarray:
    """Vectorized C_{40kb}(d; L_rem, sbar) for a single realization (L_rem, sbar)."""
    r = (1.0 - sb) / base_unc
    half_w = 0.5 * w_bp
    if straddle:
        lo = np.maximum(d_bp - half_w, 0.0)
        hi = np.minimum(d_bp + half_w, L_rem_bp)
        L_tilde = np.maximum(0.0, hi - lo)
    else:
        x = np.maximum(d_bp - half_w, 0.0)
        L_tilde = np.minimum(w_bp, np.maximum(0.0, L_rem_bp - x))
    return np.sqrt(1.0 + (r - 1.0) * (L_tilde / w_bp)) - 1.0


# ===========================================================================
# 2. H1b (NEW): Dynamic Non-Steady-State Shrinking-Domain ODE
# ===========================================================================
def solve_h1b_model1_const_gyrase_per_domain(
    rho0: float,
    L0_bp: float = L0_PDF,
    v_bp_s: float = V_FORK_ECOLI_BP_S,
    lp_nm: float = LP_DEFAULT,
    exact_one_plus_sigma: bool = False,
) -> dict:
    """Model 1: Constant gyrase per domain -> k_g(t) = gamma_d * b / L(t), rho(t) = rho0 = const.

    Exact change of variables tau = ln(L' / L(t)) in [0, inf):
        d sigma / d tau = (1 + sigma if exact else 1) - (1 / rho0) * A(sigma),  sigma(0) = SIGMA0.
    Universal across all L' and v for fixed rho0!
    """
    tau_max = 12.0

    def rhs(tau: float, y: np.ndarray) -> list[float]:
        s = float(y[0])
        inj = (1.0 + s) if exact_one_plus_sigma else 1.0
        return [inj - float(net_topo_activity(s)) / rho0]

    sol_radau = integrate.solve_ivp(rhs, (0.0, tau_max), [SIGMA0], method="Radau", dense_output=True, rtol=1e-11, atol=1e-13)
    sol_rk45 = integrate.solve_ivp(rhs, (0.0, tau_max), [SIGMA0], method="RK45", dense_output=True, rtol=1e-11, atol=1e-13)

    tau_check = np.linspace(0.0, tau_max, 500)
    ode_method_diff = float(np.max(np.abs(sol_radau.sol(tau_check)[0] - sol_rk45.sol(tau_check)[0])))

    # Steady-state target
    sig_ss = float(
        optimize.brentq(
            lambda s: ((1.0 + s) if exact_one_plus_sigma else 1.0) - float(net_topo_activity(s)) / rho0,
            -0.5,
            0.8,
            xtol=1e-13,
        )
    )

    # Crossing times in tau, u = 1 - exp(-tau), and seconds for L' = L0_bp
    tau_zero = None
    if sig_ss > 0.0:
        tau_zero = float(optimize.brentq(lambda t: float(sol_radau.sol(t)[0]), 0.0, tau_max, xtol=1e-12))
    target_95 = SIGMA0 + 0.95 * (sig_ss - SIGMA0)
    tau_95 = float(optimize.brentq(lambda t: float(sol_radau.sol(t)[0]) - target_95, 0.0, tau_max, xtol=1e-12))
    target_99 = SIGMA0 + 0.99 * (sig_ss - SIGMA0)
    tau_99 = float(optimize.brentq(lambda t: float(sol_radau.sol(t)[0]) - target_99, 0.0, tau_max, xtol=1e-12))

    u_zero = 1.0 - math.exp(-tau_zero) if tau_zero is not None else None
    u_95 = 1.0 - math.exp(-tau_95)
    u_99 = 1.0 - math.exp(-tau_99)
    t_transit_L0 = L0_bp / v_bp_s

    # Exact 2D ensemble integral over (tau, L) with exponential p_d(L') = exp(-L'/L0)/L0:
    # Joint density of (L, tau) under length-biased sampling: f(L, tau) = (L e^tau / L0^2) exp(-L e^tau / L0).
    # Change y = L e^tau / L0 => L = L0 y e^{-tau}, dL = L0 e^{-tau} dy:
    # f(y, tau) dy dtau = y exp(-y) e^{-tau} dy dtau  ==>  y ~ Gamma(2, 1) INDEPENDENT OF tau ~ Exp(1)!!
    # WAIT A SECOND! Verify Jacobian:
    # L' = L0 y (Gamma(2, 1) = length-biased Exp(L0)!), L = L' e^{-tau} => u = L/L' = e^{-tau} ~ Uniform(0,1)!
    # That's EXACTLY L' ~ Gamma(2, L0) and L/L' ~ Uniform(0, 1), i.e., tau = -ln(U) ~ Exp(1)!!
    # Let's integrate over u = L/L' in (0, 1) and y = L'/L0 in (0, inf) with Gauss-Legendre & Gauss-Laguerre!
    u_nodes, u_weights = np.polynomial.legendre.leggauss(96)
    u_pts = 0.5 * (u_nodes + 1.0)
    u_wts = 0.5 * u_weights
    tau_pts = -np.log(u_pts)
    sig_pts = sol_radau.sol(tau_pts)[0]

    # Laguerre nodes for int_0^inf y e^{-y} g(y) dy (exact generalized Laguerre alpha=1!)
    y_pts, y_wts = special.roots_genlaguerre(96, 1.0)
    # Note: int_0^inf y e^{-y} dy = Gamma(2) = 1.0, so sum(y_wts) == 1.0
    norm_check = float(np.sum(y_wts) * np.sum(u_wts))

    d_bp = D_GRID_KB * 1e3
    base_cons = 1.0 - sbar_eq11(SIGMA0, lp_nm)

    prof_alpha_strad = np.zeros_like(d_bp)
    prof_alpha_clip = np.zeros_like(d_bp)
    prof_cons_strad = np.zeros_like(d_bp)
    prof_alpha_posonly_strad = np.zeros_like(d_bp)

    for iu in range(len(u_pts)):
        s_val = float(sig_pts[iu])
        sb_abs = sbar_eq11(abs(s_val), lp_nm)
        sb_pos = sbar_eq11(max(s_val, 0.0), lp_nm)
        wu = float(u_wts[iu])
        L_rems = L0_bp * y_pts * float(u_pts[iu])  # shape (ny,)
        # Vectorize over y_pts and d_bp
        lo_s = np.maximum(d_bp[None, :] - 0.5 * W_WINDOW, 0.0)
        hi_s = np.minimum(d_bp[None, :] + 0.5 * W_WINDOW, L_rems[:, None])
        Lt_s = np.maximum(0.0, hi_s - lo_s) / W_WINDOW

        x_c = np.maximum(d_bp[None, :] - 0.5 * W_WINDOW, 0.0)
        Lt_c = np.minimum(W_WINDOW, np.maximum(0.0, L_rems[:, None] - x_c)) / W_WINDOW

        # 1) Consistent |sigma| with baseline 1 - sbar(|sigma0|)
        r_cons = (1.0 - sb_abs) / base_cons
        prof_cons_strad += wu * (y_wts @ (np.sqrt(1.0 + (r_cons - 1.0) * Lt_s) - 1.0))

        # 2) Positive-only with teammates' alpha=0.8 (if sigma <= 0, active domain stays at baseline alpha -> r = 1)
        r_pos = (1.0 - sb_pos) / ALPHA_PDF if s_val > 0.0 else 1.0
        prof_alpha_posonly_strad += wu * (y_wts @ (np.sqrt(1.0 + (r_pos - 1.0) * Lt_s) - 1.0))

        # 3) Direct Eq. (11) sbar(|sigma|) with alpha=0.8 (for comparison)
        r_abs = (1.0 - sb_abs) / ALPHA_PDF
        prof_alpha_strad += wu * (y_wts @ (np.sqrt(1.0 + (r_abs - 1.0) * Lt_s) - 1.0))
        prof_alpha_clip += wu * (y_wts @ (np.sqrt(1.0 + (r_abs - 1.0) * Lt_c) - 1.0))

    # Sample trajectory for plotting (L' = L0_bp)
    u_traj = np.linspace(0.0, 0.995, 200)
    tau_traj = -np.log(1.0 - u_traj)
    sig_traj = sol_radau.sol(tau_traj)[0]

    return dict(
        rho0=float(rho0),
        L0_bp=float(L0_bp),
        v_bp_s=float(v_bp_s),
        exact_one_plus_sigma=bool(exact_one_plus_sigma),
        sigma_ss=sig_ss,
        t_transit_L0_s=float(t_transit_L0),
        tau_zero=tau_zero,
        u_zero=u_zero,
        t_zero_L0_s=float(u_zero * t_transit_L0) if u_zero is not None else None,
        tau_95=tau_95,
        u_95=float(u_95),
        t_95_L0_s=float(u_95 * t_transit_L0),
        tau_99=tau_99,
        u_99=float(u_99),
        t_99_L0_s=float(u_99 * t_transit_L0),
        gyrase_turns_per_s_required=float((v_bp_s / B_HELIX) / rho0),
        ode_method_max_diff=ode_method_diff,
        quadrature_norm_check=norm_check,
        trajectory_L0=dict(
            u_progress=u_traj.tolist(),
            t_s=(u_traj * t_transit_L0).tolist(),
            L_rem_kb=((1.0 - u_traj) * L0_bp / 1e3).tolist(),
            sigma=sig_traj.tolist(),
        ),
        profiles=dict(
            d_kb=D_GRID_KB.tolist(),
            posonly_alpha08_straddle=prof_alpha_posonly_strad.tolist(),
            abs_alpha08_straddle=prof_alpha_strad.tolist(),
            abs_alpha08_clipped=prof_alpha_clip.tolist(),
            consistent_baseline_straddle=prof_cons_strad.tolist(),
        ),
    )


def dA_dsigma(sigma: float) -> float:
    """Exact derivative dA/dsigma of Eq. (2) for stiff ODE Jacobian."""
    g = float(gyrase_act(sigma))
    t = float(topoi_act(sigma))
    return g * (1.0 - g) / EPS_G + A_TOPOI_AMP * t * (1.0 - t) / EPS_I


def solve_h1b_model2_const_gyrase_density(
    rho0_at_Lcal: float,
    L_cal_bp: float = L0_PDF,
    domain_dist: str = "exp",
    L0_bp: float = L0_PDF,
    lognorm_s: float = 2.0,
    v_bp_s: float = V_FORK_ECOLI_BP_S,
    sigma_cap: float | None = 0.06,
    lp_nm: float = LP_DEFAULT,
    n_Lprime: int = 80,
    n_u: int = 80,
) -> dict:
    """Model 2: Constant gyrase density along DNA -> k_g = const = v / (rho0 * L_cal),
    while fork twist-injection rate k_z(t) = v / L(t) diverges as L(t) -> 0.

    ODE in log-shrinkage s_log = ln(L_start / L) >= 0 (so L = L_start * exp(-s_log)):
        d sigma / d s_log = 1 - (L_start * exp(-s_log) / L_crit) * A(sigma).
    For L > L_qss_switch = 200 * L_crit, relaxation rate (L/L_crit)*A'(sigma0) > 1000,
    so sigma(L) tracks the exact instantaneous QSS sigma_qss(L) to < 1e-8!
    """
    k_g_per_s = v_bp_s / (rho0_at_Lcal * L_cal_bp)
    L_crit_blowup_bp = rho0_at_Lcal * L_cal_bp  # L where k_z(L) == k_g (rho_inst == 1)
    rho_zero_exact = float(net_topo_activity(0.0))
    L_crit_zero_qss_bp = L_crit_blowup_bp / rho_zero_exact  # L where qss sigma == 0
    L_qss_switch = 200.0 * L_crit_blowup_bp
    sig_at_switch = sigma_star_exact(L_crit_blowup_bp / L_qss_switch)

    # Quadrature over length-biased domain size L' (p_biased(L') = L' p_d(L') / E[L'])
    if domain_dist == "exp":
        y_pts, y_wts = special.roots_genlaguerre(n_Lprime, 1.0)
        Lp_pts = y_pts * L0_bp
        Lp_wts = y_wts
    elif domain_dist == "lognorm":
        # Length-biased LogNormal(mu, s) is exact LogNormal(mu + s^2, s).
        # Integrate standard normal z in [-6, 6] via Gauss-Legendre (covers 1 - 2e-9 of mass, avoids 1e15 bp overflow).
        gl_x, gl_w = np.polynomial.legendre.leggauss(n_Lprime)
        z_pts = 6.0 * gl_x
        z_wts = 6.0 * gl_w * np.exp(-0.5 * z_pts**2) / math.sqrt(2.0 * math.pi)
        mu = math.log(L0_bp) - 0.5 * lognorm_s**2
        Lp_pts = np.exp(mu + lognorm_s**2 + lognorm_s * z_pts)
        Lp_wts = z_wts
    else:
        raise ValueError(domain_dist)

    # Quadrature over remaining fraction u = L / L' in (0, 1)
    u_nodes, u_weights = np.polynomial.legendre.leggauss(n_u)
    u_pts = 0.5 * (u_nodes + 1.0)
    u_wts = 0.5 * u_weights

    d_bp = D_GRID_KB * 1e3
    base_cons = 1.0 - sbar_eq11(SIGMA0, lp_nm)

    prof_posonly_alpha = np.zeros_like(d_bp)
    prof_abs_alpha = np.zeros_like(d_bp)
    prof_cons = np.zeros_like(d_bp)
    prof_posonly_clip = np.zeros_like(d_bp)

    frac_positive_sigma = 0.0
    frac_above_abs_sigma0 = 0.0
    frac_at_cap = 0.0
    mean_sigma_active = 0.0
    mean_L_when_positive = 0.0

    # Pre-solve the universal branch starting at L_qss_switch down to L_min = 1e-4 * L_crit
    def solve_branch(L_start: float, sig_init: float, L_eval: np.ndarray) -> np.ndarray:
        s_eval = np.log(L_start / L_eval)
        s_max = float(np.max(s_eval)) + 1e-6
        coef = L_start / L_crit_blowup_bp

        def rhs(slog: float, y: np.ndarray) -> list[float]:
            s = float(y[0])
            val = 1.0 - coef * math.exp(-slog) * float(net_topo_activity(s))
            if sigma_cap is not None and s >= sigma_cap and val > 0.0:
                return [0.0]
            return [val]

        def jac(slog: float, y: np.ndarray) -> np.ndarray:
            s = float(y[0])
            return np.array([[-coef * math.exp(-slog) * dA_dsigma(s)]])

        if sigma_cap is not None:
            def hit_cap(slog: float, y: np.ndarray) -> float:
                return float(y[0]) - sigma_cap

            hit_cap.terminal = True
            hit_cap.direction = 1.0
            sol = integrate.solve_ivp(
                rhs, (0.0, s_max), [sig_init], method="Radau", jac=jac, events=hit_cap, dense_output=True, rtol=1e-9, atol=1e-11
            )
            out = np.empty_like(s_eval)
            t_end = sol.t[-1]
            m_before = s_eval <= t_end
            if m_before.any():
                out[m_before] = sol.sol(s_eval[m_before])[0]
            out[~m_before] = sigma_cap
            return out
        else:
            sol = integrate.solve_ivp(
                rhs, (0.0, s_max), [sig_init], method="Radau", jac=jac, dense_output=True, rtol=1e-9, atol=1e-11
            )
            return sol.sol(s_eval)[0]

    # Universal QSS-matched trajectory for any L' > L_qss_switch (evaluated on-demand for L <= L_qss_switch)
    s_univ_max = math.log(L_qss_switch / max(1.0, float(np.min(Lp_pts) * np.min(u_pts)))) + 1.0
    coef_u = L_qss_switch / L_crit_blowup_bp

    def _rhs_u(slog: float, y: np.ndarray) -> list[float]:
        s = float(y[0])
        val = 1.0 - coef_u * math.exp(-slog) * float(net_topo_activity(s))
        if sigma_cap is not None and s >= sigma_cap and val > 0.0:
            return [0.0]
        return [val]

    def _jac_u(slog: float, y: np.ndarray) -> np.ndarray:
        return np.array([[-coef_u * math.exp(-slog) * dA_dsigma(float(y[0]))]])

    if sigma_cap is not None:
        def _hc_u(slog: float, y: np.ndarray) -> float:
            return float(y[0]) - sigma_cap
        _hc_u.terminal = True
        _hc_u.direction = 1.0
        sol_univ = integrate.solve_ivp(_rhs_u, (0.0, s_univ_max), [sig_at_switch], method="Radau", jac=_jac_u, events=_hc_u, dense_output=True, rtol=1e-9, atol=1e-11)
    else:
        sol_univ = integrate.solve_ivp(_rhs_u, (0.0, s_univ_max), [sig_at_switch], method="Radau", jac=_jac_u, dense_output=True, rtol=1e-9, atol=1e-11)

    def solve_one_domain(Lp: float, L_eval: np.ndarray) -> np.ndarray:
        if Lp <= L_qss_switch:
            return solve_branch(Lp, SIGMA0, L_eval)
        out = np.empty_like(L_eval)
        m_hi = L_eval >= L_qss_switch
        if m_hi.any():
            # Exact instantaneous QSS for L >= 200 * L_crit (error < 1e-8)
            out[m_hi] = np.array([sigma_star_exact(L_crit_blowup_bp / float(lv)) for lv in L_eval[m_hi]])
        m_lo = ~m_hi
        if m_lo.any():
            s_lo = np.log(L_qss_switch / L_eval[m_lo])
            if sigma_cap is not None:
                t_end = sol_univ.t[-1]
                out_lo = np.empty_like(s_lo)
                mb = s_lo <= t_end
                if mb.any():
                    out_lo[mb] = sol_univ.sol(s_lo[mb])[0]
                out_lo[~mb] = sigma_cap
                out[m_lo] = out_lo
            else:
                out[m_lo] = sol_univ.sol(s_lo)[0]
        return out

    for iLp in range(len(Lp_pts)):
        Lp = float(Lp_pts[iLp])
        wLp = float(Lp_wts[iLp])
        L_rem_u = Lp * u_pts
        sig_u = solve_one_domain(Lp, L_rem_u)

        # Ensemble diagnostics
        pos_mask = sig_u > 0.0
        frac_positive_sigma += wLp * float(np.sum(u_wts[pos_mask]))
        frac_above_abs_sigma0 += wLp * float(np.sum(u_wts[sig_u > abs(SIGMA0)]))
        if sigma_cap is not None:
            frac_at_cap += wLp * float(np.sum(u_wts[sig_u >= sigma_cap - 1e-7]))
        mean_sigma_active += wLp * float(np.sum(u_wts * sig_u))
        mean_L_when_positive += wLp * float(np.sum(u_wts[pos_mask] * L_rem_u[pos_mask]))

        # Overlap matrices (n_u, n_d)
        lo_s = np.maximum(d_bp[None, :] - 0.5 * W_WINDOW, 0.0)
        hi_s = np.minimum(d_bp[None, :] + 0.5 * W_WINDOW, L_rem_u[:, None])
        Lt_s = np.maximum(0.0, hi_s - lo_s) / W_WINDOW

        x_c = np.maximum(d_bp[None, :] - 0.5 * W_WINDOW, 0.0)
        Lt_c = np.minimum(W_WINDOW, np.maximum(0.0, L_rem_u[:, None] - x_c)) / W_WINDOW

        sb_abs_u = np.array([sbar_eq11(abs(float(sv)), lp_nm) for sv in sig_u])
        sb_pos_u = np.array([sbar_eq11(max(float(sv), 0.0), lp_nm) for sv in sig_u])

        r_cons = (1.0 - sb_abs_u) / base_cons
        r_pos = np.where(sig_u > 0.0, (1.0 - sb_pos_u) / ALPHA_PDF, 1.0)
        r_abs = (1.0 - sb_abs_u) / ALPHA_PDF

        prof_cons += wLp * (u_wts @ (np.sqrt(1.0 + (r_cons[:, None] - 1.0) * Lt_s) - 1.0))
        prof_posonly_alpha += wLp * (u_wts @ (np.sqrt(1.0 + (r_pos[:, None] - 1.0) * Lt_s) - 1.0))
        prof_posonly_clip += wLp * (u_wts @ (np.sqrt(1.0 + (r_pos[:, None] - 1.0) * Lt_c) - 1.0))
        prof_abs_alpha += wLp * (u_wts @ (np.sqrt(1.0 + (r_abs[:, None] - 1.0) * Lt_s) - 1.0))

    # Representative single-domain trajectories for plotting (L' = 5, 10, 50, 100 kb)
    sample_trajs = {}
    u_tr = np.linspace(0.0, 0.995, 200)
    for Lp_kb in (5.0, 10.0, 50.0, 100.0):
        Lp_val = Lp_kb * 1e3
        L_rem_tr = (1.0 - u_tr) * Lp_val
        s_tr = solve_one_domain(Lp_val, L_rem_tr)
        qss_tr = []
        for lr in L_rem_tr:
            r_inst = L_crit_blowup_bp / lr
            if r_inst < 0.999999:
                qss_tr.append(sigma_star_exact(r_inst))
            else:
                qss_tr.append(None)
        sample_trajs[f"Lp_{int(Lp_kb)}kb"] = dict(
            Lp_kb=Lp_kb,
            t_transit_s=float(Lp_val / v_bp_s),
            u_progress=u_tr.tolist(),
            t_s=(u_tr * Lp_val / v_bp_s).tolist(),
            L_rem_kb=(L_rem_tr / 1e3).tolist(),
            sigma_dyn=s_tr.tolist(),
            sigma_qss=qss_tr,
        )

    return dict(
        rho0_at_Lcal=float(rho0_at_Lcal),
        L_cal_bp=float(L_cal_bp),
        domain_dist=domain_dist,
        L0_bp=float(L0_bp),
        lognorm_s=float(lognorm_s) if domain_dist == "lognorm" else None,
        v_bp_s=float(v_bp_s),
        k_g_per_s=float(k_g_per_s),
        sigma_cap=sigma_cap,
        L_crit_blowup_kb=float(L_crit_blowup_bp / 1e3),
        L_crit_zero_qss_kb=float(L_crit_zero_qss_bp / 1e3),
        quadrature_norm_check=float(np.sum(Lp_wts) * np.sum(u_wts)),
        diagnostics=dict(
            frac_time_sigma_positive=float(frac_positive_sigma),
            frac_time_sigma_above_abs_sigma0=float(frac_above_abs_sigma0),
            frac_time_at_cap=float(frac_at_cap),
            mean_sigma_active_domain=float(mean_sigma_active),
            mean_L_rem_given_positive_kb=float((mean_L_when_positive / frac_positive_sigma) / 1e3) if frac_positive_sigma > 0 else 0.0,
        ),
        sample_trajectories=sample_trajs,
        profiles=dict(
            d_kb=D_GRID_KB.tolist(),
            posonly_alpha08_straddle=prof_posonly_alpha.tolist(),
            posonly_alpha08_clipped=prof_posonly_clip.tolist(),
            abs_alpha08_straddle=prof_abs_alpha.tolist(),
            consistent_baseline_straddle=prof_cons.tolist(),
        ),
    )


# ===========================================================================
# 3. Helpers for Harju Data, H2-H6 Repo Baselines & Band Readouts
# ===========================================================================
def band_mean(d_kb: np.ndarray, y: np.ndarray, lo: float, hi: float) -> float:
    m = (d_kb >= lo) & (d_kb <= hi)
    return float(np.mean(y[m]))


def fig4d_11bin_mean(d_kb: np.ndarray, y: np.ndarray) -> float:
    """Mean on Harju's exact 11 bins d = 0, 10, ..., 100 kb."""
    vals = np.interp(D_FIG4D_BINS_KB, d_kb, y)
    return float(np.mean(vals))


def summarize_profile(d_kb: np.ndarray, y: np.ndarray) -> dict:
    near = band_mean(d_kb, y, *BAND_NEAR)
    far = band_mean(d_kb, y, *BAND_FAR)
    return dict(
        at_d0_pct=float(100.0 * np.interp(0.0, d_kb, y)),
        at_d20_pct=float(100.0 * np.interp(20.0, d_kb, y)),
        at_d50_pct=float(100.0 * np.interp(50.0, d_kb, y)),
        at_d100_pct=float(100.0 * np.interp(100.0, d_kb, y)),
        fig4d_0_100_11bin_pct=float(100.0 * fig4d_11bin_mean(d_kb, y)),
        near_25_105_pct=float(100.0 * near),
        far_195_305_pct=float(100.0 * far),
        near_minus_far_pp=float(100.0 * (near - far)),
    )


def load_harju_measured() -> dict:
    """Load exact Harju deposited 4D-MaxEnt 40-kb profiles and reproduce Fig. 4A/4D."""
    prof = pd.read_csv(ROOT / "Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv")
    forks = pd.read_csv(ROOT / "analysis/reproduction_bridge_tests/inputs/fork_positions.csv")
    ahead_export = pd.read_csv(ROOT / "Reproduction/Figure4/results/20261109/ahead_100kb_raw.csv")

    by_time = {}
    for _, fr in forks.iterrows():
        t = float(fr.time_min)
        if t == 0.0:
            continue
        rb, lb = int(fr.right_fork_bin), int(fr.left_fork_bin)
        p = prof[prof.time_min == t].groupby("bin_one_based").relative_extension.mean()
        b = p.index.to_numpy()
        y = p.to_numpy()

        # Exact Harju Fig. 4D 11-bin windows: rb..rb+10 (right) and lb-10..lb (left)
        r_fig4d = float(p.loc[rb : rb + 10].mean())
        l_fig4d = float(p.loc[lb - 10 : lb].mean())
        row_exp = ahead_export[ahead_export.time_min == t].iloc[0]
        export_err = max(abs(r_fig4d - float(row_exp.right_mean)), abs(l_fig4d - float(row_exp.left_mean)))

        unrep = (b > rb) & (b < lb)
        d_ah = np.minimum(b - rb, lb - b) * 10.0
        far_mask = unrep & (d_ah > 200.0)
        far_val = float(y[far_mask].mean()) if far_mask.any() else None

        # Fork-registered profiles from -100 to +300 kb
        ter = (rb + lb) // 2
        r_bins = np.arange(max(1, rb - 10), min(ter, rb + 30) + 1)
        l_bins = np.arange(max(ter, lb - 30), min(405, lb + 10) + 1)
        r_d = (r_bins - rb) * 10.0
        r_y = np.array([float(p.loc[int(bi)]) for bi in r_bins])
        l_d = (lb - l_bins) * 10.0
        l_y = np.array([float(p.loc[int(bi)]) for bi in l_bins])
        ord_l = np.argsort(l_d)
        l_d, l_y = l_d[ord_l], l_y[ord_l]

        # Arm-averaged on common d grid
        d_common = np.intersect1d(r_d, l_d)
        r_map = dict(zip(r_d, r_y))
        l_map = dict(zip(l_d, l_y))
        mean_y = np.array([0.5 * (r_map[d] + l_map[d]) for d in d_common])

        # Exponential fit over [20, 300] kb on arm-mean and per-arm
        fits = {}
        for nm, dd, yy in (("right", r_d, r_y), ("left", l_d, l_y), ("arm_mean", d_common, mean_y)):
            m = (dd >= 20.0) & (dd <= 300.0)
            if m.sum() >= 6:
                try:
                    popt, pcov = optimize.curve_fit(
                        lambda x, c0, A, lam: c0 + A * np.exp(-(x - 20.0) / lam),
                        dd[m],
                        yy[m],
                        p0=(-0.02, -0.05, 80.0),
                        bounds=([-1.0, -1.0, 1.0], [1.0, 1.0, 2000.0]),
                        maxfev=20000,
                    )
                    se = np.sqrt(np.diag(pcov))
                    rms = float(np.sqrt(np.mean((yy[m] - (popt[0] + popt[1] * np.exp(-(dd[m] - 20.0) / popt[2]))) ** 2)))
                    fits[nm] = dict(
                        c0_pct=float(100 * popt[0]),
                        A_pct=float(100 * popt[1]),
                        lambda_kb=float(popt[2]),
                        lambda_se_kb=float(se[2]),
                        rms_pct=float(100 * rms),
                    )
                except Exception as exc:
                    fits[nm] = dict(error=str(exc))

        by_time[str(int(t))] = dict(
            right_fork_bin=rb,
            left_fork_bin=lb,
            fig4d_right_pct=100.0 * r_fig4d,
            fig4d_left_pct=100.0 * l_fig4d,
            fig4d_arm_mean_pct=50.0 * (r_fig4d + l_fig4d),
            export_repro_max_abs_err=float(export_err),
            far_ahead_gt200kb_pct=float(100.0 * far_val) if far_val is not None else None,
            far_ahead_n_bins=int(far_mask.sum()),
            fork_local_excess_pct=float(50.0 * (r_fig4d + l_fig4d) - 100.0 * far_val) if far_val is not None else None,
            near_minus_far_right_pp=float(100.0 * (band_mean(r_d, r_y, *BAND_NEAR) - band_mean(r_d, r_y, *BAND_FAR))) if (r_d >= 195).any() else None,
            near_minus_far_left_pp=float(100.0 * (band_mean(l_d, l_y, *BAND_NEAR) - band_mean(l_d, l_y, *BAND_FAR))) if (l_d >= 195).any() else None,
            fits_20_300kb=fits,
            profiles=dict(
                right=dict(d_kb=r_d.tolist(), rel_ext=r_y.tolist()),
                left=dict(d_kb=l_d.tolist(), rel_ext=l_y.tolist()),
                arm_mean=dict(d_kb=d_common.tolist(), rel_ext=mean_y.tolist()),
            ),
        )

    gt10_vals = [by_time[k]["fig4d_right_pct"] for k in ("30", "45", "60", "75")] + [by_time[k]["fig4d_left_pct"] for k in ("30", "45", "60", "75")]
    ge10_vals = [by_time["10"]["fig4d_right_pct"], by_time["10"]["fig4d_left_pct"]] + gt10_vals
    return dict(
        fig4d_plateau_t_gt_10_pct=float(np.mean(gt10_vals)),
        fig4d_plateau_t_gt_10_sd_pct=float(np.std(gt10_vals, ddof=1)),
        fig4d_mean_t_ge_10_pct=float(np.mean(ge10_vals)),
        by_time=by_time,
    )


def compute_h2_signed_sigma_profiles() -> dict:
    """Pull H2 (1D signed-sigma supercoiling) profiles directly by running signed_sigma_1d_20261117/model.py
    for exact Regimes A and B (saved configs in final_regimes.json, c0=0.08, m=1, k_d=0.02) + UTCT corrected-D wave."""
    sys.path.insert(0, str(ROOT / "analysis/signed_sigma_1d_20261117"))
    import data as ss_data  # noqa: E402
    import model as ss_model  # noqa: E402

    final_reg = json.loads((ROOT / "analysis/signed_sigma_1d_20261117/results/final_regimes.json").read_text())
    _, n_forks = ss_data.load()
    fork_t, fork_x, _, _ = ss_data.fork_kinematics(n_forks)
    # Exact final_figure.py parameters: c0=0.08, m=1, k_d=0.02
    m_used = 1
    c0_used = 0.08

    out = dict(
        source="analysis/signed_sigma_1d_20261117/results/final_regimes.json + model.py (c0=0.08, m=1, k_d=0.02)",
        m_used=m_used,
        c0_used=c0_used,
        stored_final_regimes=final_reg,
        profiles_45min={},
    )

    for label, key, gapr_on in (
        ("regime_A_diffusive_parent", "A relaxing parent", True),
        ("regime_A_gapr_off", "A relaxing parent | GapR off", False),
        ("regime_B_closed_200kb_domains", "B closed domains at cap", True),
        ("regime_B_gapr_off", "B closed domains at cap | GapR off", False),
    ):
        cfg = final_reg[key]["cfg"]
        p = ss_model.Params(
            sigma0=float(cfg["sigma0"]),
            D=float(cfg["D_kb2_per_s"]) * 60.0,  # kb^2/min
            k=float(cfg["k_per_min"]),
            phi=float(cfg["phi"]),
            sigma_cap=float(cfg["sigma_cap"]),
            gapr_stim=3.0 if gapr_on else 1.0,
            gapr_twist=0.013 if gapr_on else 0.0,
            k_d=0.02,
            D_d=0.0,
            barrier_spacing=float(cfg["barrier_spacing"]),
            barrier_perm=float(cfg["barrier_perm"]),
            dx=1.0,
            dt=0.02,
        )
        # For barrier regime B, average over 4 lattice phases (matching final_figure.py!)
        if math.isfinite(p.barrier_spacing):
            E_list = []
            for off in np.linspace(0.0, p.barrier_spacing, 4, endpoint=False):
                po = ss_model.Params(**{**p.__dict__, "barrier_offset": float(off)})
                ro = ss_model.run(po, fork_t, fork_x, [0.0, 45.0])
                s45 = ro["snaps"][45.0]
                E_list.append(ss_model.window_E(s45, s45["xf"] + D_GRID_KB, 40.0, po, c0_used, m_used, abs(po.sigma0), po.sigma0))
            E45 = np.mean(E_list, axis=0)
        else:
            res = ss_model.run(p, fork_t, fork_x, [0.0, 45.0])
            sn45 = res["snaps"][45.0]
            E45 = ss_model.window_E(sn45, sn45["xf"] + D_GRID_KB, 40.0, p, c0_used, m_used, abs(p.sigma0), p.sigma0)

        out["profiles_45min"][label] = dict(
            cfg=cfg,
            d_kb=D_GRID_KB.tolist(),
            rel_ext=E45.tolist(),
            summary=summarize_profile(D_GRID_KB, E45),
        )

    # Also compute exact UTCT corrected-diffusivity advective-diffusive length (Round-3 review: D = 60 kb^2/min)
    D_utct = 60.0  # kb^2/min (1 kb^2/s)
    utct_scales = {}
    for name, v_kbm in (("harju_bins_27p54", V_FORK_HARJU_BINS_KB_MIN), ("disp_fit_35p2", V_FORK_DISP_KB_MIN), ("ecoli_43p0", V_FORK_ECOLI_KB_MIN)):
        # Upper bound (k = 0): ell_+ = D / v
        ell_k0 = D_utct / v_kbm
        ell_k01 = 2.0 * D_utct / (v_kbm + math.sqrt(v_kbm**2 + 4.0 * D_utct * 0.1))
        utct_scales[name] = dict(v_kb_min=v_kbm, D_kb2_min=D_utct, ell_k0_kb=ell_k0, ell_k0p1_kb=ell_k01)
    out["utct_corrected_diffusion"] = utct_scales
    return out


def load_h3_h5_harju_md_profiles() -> dict:
    """Extract 40-kb fork-registered profiles from Harju's deposited MD ensembles (ori_only, ori_smc,
    ori_extension, ori_smc_extension) plus Phase 13 16-run SMC barrier campaign verdicts."""
    out = dict(md_ensembles_45min={}, md_time_series={}, phase13_16run_retest={})
    times = [0, 10, 30, 45, 60, 75]
    for name, fn in (
        ("ori_only", "ori_only_author_summary.npz"),
        ("ori_smc", "ori_smc_author_summary.npz"),
        ("ori_extension", "ori_extension_author_summary.npz"),
        ("ori_smc_extension", "ori_smc_extension_author_summary.npz"),
    ):
        d = np.load(ROOT / "Reproduction/Figure3/results/20261109" / fn, allow_pickle=False)
        ext = d["mean_local_extensions_different_n"]  # shape (6 ns, 6 times, 3240); idx 1 = 40 kb
        e0 = ext[1, 0, :1620]
        ts = {}
        for ti in range(1, 6):
            t = times[ti]
            rel = 0.5 * (ext[1, ti, :1620] + ext[1, ti, 1620:]) / e0 - 1.0
            rf, lf = int(round(d["mean_forks"][ti, 0])), int(round(d["mean_forks"][ti, 1]))
            ahead_r = float(rel[rf : rf + 41].mean())
            ahead_l = float(rel[lf - 40 : lf + 1].mean())
            far_ah = float(rel[rf + 80 : lf - 80].mean()) if lf - 80 > rf + 80 else None
            beh_r = float(rel[max(0, rf - 120) : max(1, rf - 16)].mean()) if rf > 20 else None
            beh_l = float(rel[min(1619, lf + 16) : min(1620, lf + 120)].mean()) if lf < 1600 else None
            ts[str(t)] = dict(
                ahead_0_100_mean_pct=50.0 * (ahead_r + ahead_l),
                far_ahead_gt200kb_pct=100.0 * far_ah if far_ah is not None else None,
                behind_40_300_mean_pct=50.0 * (beh_r + beh_l) if (beh_r is not None and beh_l is not None) else None,
                all_bins_pct=float(100.0 * rel.mean()),
            )
        out["md_time_series"][name] = ts

        # 45-min arm-averaged profile on 10-kb bins (averaging 4 consecutive 2.5-kb monomers for smoothness)
        rel45 = 0.5 * (ext[1, 3, :1620] + ext[1, 3, 1620:]) / e0 - 1.0
        rf, lf = int(round(d["mean_forks"][3, 0])), int(round(d["mean_forks"][3, 1]))
        d10 = np.arange(-100.0, 301.0, 10.0)
        y10 = []
        for dk in d10:
            c_r = rf + int(round(dk / 2.5))
            c_l = lf - int(round(dk / 2.5))
            # average +-2 monomers (10-kb bin)
            val_r = float(rel45[max(0, c_r - 2) : min(1620, c_r + 3)].mean())
            val_l = float(rel45[max(0, c_l - 2) : min(1620, c_l + 3)].mean())
            y10.append(0.5 * (val_r + val_l))
        y10_arr = np.array(y10)
        pos_mask = d10 >= 0
        out["md_ensembles_45min"][name] = dict(
            d_kb=d10.tolist(),
            rel_ext=y10_arr.tolist(),
            summary_ahead=summarize_profile(d10[pos_mask], y10_arr[pos_mask]),
        )

    # Analytical Harju Eq. (5) springs 40-kb Gaussian readout:
    # spring rest length factor lambda(s) = 1 - 0.10 exp(-s/100) ahead (s>=0), 1 + 0.10 exp(-|s|/600) behind (s<0)
    # 40-kb pair centered at d: RMS over [d-20, d+20]
    y_eq5 = []
    for dk in D_GRID_KB:
        s_grid = np.linspace(dk - 20.0, dk + 20.0, 401)
        lam = np.where(s_grid >= 0.0, 1.0 - 0.10 * np.exp(-s_grid / 100.0), 1.0 + 0.10 * np.exp(s_grid / 600.0))
        y_eq5.append(float(math.sqrt(np.mean(lam**2)) - 1.0))
    y_eq5_arr = np.array(y_eq5)
    out["harju_eq5_springs_analytic"] = dict(
        d_kb=D_GRID_KB.tolist(),
        rel_ext=y_eq5_arr.tolist(),
        summary=summarize_profile(D_GRID_KB, y_eq5_arr),
    )

    # Phase 13 16-run SMC barrier campaign verdicts
    c13 = json.loads((ROOT / "analysis/review_phase13_campaign_20261205/results/campaign_scores_20261205.json").read_text())
    h1_z = next(x for x in c13["H1"]["all_runs"] if x["column"] == "mean_zR_minus_zL")
    h1_p = next(x for x in c13["H1"]["all_runs"] if x["column"] == "p_right_pct")
    h1_r = next(x for x in c13["H1"]["all_runs"] if x["column"] == "mean_R_arm_110_125")
    out["phase13_16run_retest"] = dict(
        source="analysis/review_phase13_campaign_20261205/results/campaign_scores_20261205.json",
        verdicts=c13["verdicts"],
        H1_zR_minus_zL=dict(diff=h1_z["diff"], ci=h1_z["ci"], p_holm=h1_z["p_holm"], nested_F_run=h1_z["nested_anova"]["F_run"], nested_p_run=h1_z["nested_anova"]["p_run"]),
        H1_p_right_pct=dict(diff=h1_p["diff"], ci=h1_p["ci"], p_holm=h1_p["p_holm"]),
        H1_R_arm_lu=dict(diff=h1_r["diff"], ci=h1_r["ci"], p_holm=h1_r["p_holm"]),
    )
    return out


def compute_h6_fork_spread_and_readouts(sig_theirs: float) -> dict:
    """H6: Independent Gaussian-mixture dilution & copy-number contact-map artefact check
    + exact grounded readouts from C1, C2, and TM4."""
    pdf_exp, sf_exp = make_exp_dist(L0_PDF)
    sb_theirs = sbar_eq11(sig_theirs, LP_DEFAULT)

    # 1. Exact linear convolution dilution of single-cell corrected profile over SD = 220 and 355 kb
    d_conv = np.arange(-1500.0, 1500.5, 5.0)
    prof_single = np.zeros_like(d_conv)
    # Include both clipped (matching Claude's proxy) and exact straddle
    pos = d_conv >= 0.0
    prof_single_clip = np.zeros_like(d_conv)
    prof_single_clip[pos] = profile_clipped(d_conv[pos], sb_theirs, pdf_exp, sf_exp, base_unc=ALPHA_PDF)
    prof_single_strad = np.zeros_like(d_conv)
    # For -20 < d < 20, straddling window overlaps ahead domain!
    m_ov = d_conv > -20.0
    for idx in np.flatnonzero(m_ov):
        dd = float(d_conv[idx])
        if dd >= 0.0:
            prof_single_strad[idx] = cw_exact_straddle(dd * 1e3, sb_theirs, pdf_exp, sf_exp)
        else:
            # window [dd-20, dd+20] overlaps ahead [0, dd+20] of width w_ah = dd+20 > 0
            w_ah = (dd + 20.0) * 1e3
            r = (1.0 - sb_theirs) / ALPHA_PDF
            tail = sf_exp(w_ah) * (math.sqrt(1.0 + (r - 1.0) * w_ah / W_WINDOW) - 1.0)
            part, _ = integrate.quad(lambda L: (math.sqrt(1.0 + (r - 1.0) * L / W_WINDOW) - 1.0) * pdf_exp(L), 0.0, w_ah, limit=200)
            prof_single_strad[idx] = tail + part

    # Also test dilution of Harju Eq. 5 springs (-10%/100kb ahead, +10%/600kb behind)
    prof_eq5_full = np.zeros_like(d_conv)
    for idx, dd in enumerate(d_conv):
        s_g = np.linspace(dd - 20.0, dd + 20.0, 81)
        lam = np.where(s_g >= 0.0, 1.0 - 0.10 * np.exp(-s_g / 100.0), 1.0 + 0.10 * np.exp(s_g / 600.0))
        prof_eq5_full[idx] = math.sqrt(np.mean(lam**2)) - 1.0

    dilution = {}
    for sd_kb in (220.0, 355.0):
        k = np.exp(-0.5 * (d_conv / sd_kb) ** 2)
        k /= k.sum()
        c_clip = np.convolve(prof_single_clip, k, mode="same")
        c_strad = np.convolve(prof_single_strad, k, mode="same")
        c_eq5 = np.convolve(prof_eq5_full, k, mode="same")
        mask_out = (d_conv >= 0.0) & (d_conv <= 300.0)
        dilution[f"SD_{int(sd_kb)}kb"] = dict(
            sc10_clipped=dict(
                peak_single_pct=float(100.0 * prof_single_clip.min()),
                peak_spread_pct=float(100.0 * c_clip.min()),
                near_minus_far_single_pp=float(100.0 * (band_mean(d_conv, prof_single_clip, *BAND_NEAR) - band_mean(d_conv, prof_single_clip, *BAND_FAR))),
                near_minus_far_spread_pp=float(100.0 * (band_mean(d_conv, c_clip, *BAND_NEAR) - band_mean(d_conv, c_clip, *BAND_FAR))),
            ),
            sc10_straddle=dict(
                peak_single_pct=float(100.0 * prof_single_strad.min()),
                peak_spread_pct=float(100.0 * c_strad.min()),
                near_minus_far_spread_pp=float(100.0 * (band_mean(d_conv, c_strad, *BAND_NEAR) - band_mean(d_conv, c_strad, *BAND_FAR))),
                d_kb=d_conv[mask_out].tolist(),
                rel_ext=c_strad[mask_out].tolist(),
            ),
            harju_eq5_springs=dict(
                near_minus_far_single_pp=float(100.0 * (band_mean(d_conv, prof_eq5_full, *BAND_NEAR) - band_mean(d_conv, prof_eq5_full, *BAND_FAR))),
                near_minus_far_spread_pp=float(100.0 * (band_mean(d_conv, c_eq5, *BAND_NEAR) - band_mean(d_conv, c_eq5, *BAND_FAR))),
                d_kb=d_conv[mask_out].tolist(),
                rel_ext=c_eq5[mask_out].tolist(),
            ),
        )

    # 2. Analytical no-mechanics Gaussian-mixture contact-map artefact model:
    # A pair at 40-kb separation centered at d relative to mean fork X_bar:
    #   True population has fork X ~ N(X_bar, SD^2).
    #   Probability this locus is replicated in a cell: p_rep(d) = P(X > X_bar + d) = Phi(-d / SD).
    #   In a replicated cell, two sister copies exist (copy number 2, plus inter-sister contacts c_trans),
    #   so raw 40-kb contact count per cell ~ (1 + (1 + c_trans)*p_rep(d)) * C_0(40kb).
    #   In single-fork MaxEnt inference (assuming step function I(d < 0)):
    #     - Ahead of single fork (d > 0), model expects 1 copy -> contact ratio R(d) = 1 + (1 + c_trans)*Phi(-d/SD) > 1
    #       (relative to far ahead where Phi(-d/SD) -> 0).
    #     - Behind single fork (d < 0), model expects 2 copies -> contact ratio R(d) = [1 + (1 + c_trans)*Phi(-d/SD)] / (2 + c_trans) < 1!
    #   Mapping contact excess R to apparent 3D distance via Gaussian scaling P ~ d_40^{-3} (or Harju contact exponent gamma ~ 3):
    #     d_40_app / d_40_0 = R^{-1/3} - 1 (with normalization by single-cell marginal copy factor!).
    #   Careful: Harju SI §2.1 normalizes each bin i by sqrt(m_i m_j) or row-sum ~ (1 + p_rep(d))!
    #   Even AFTER marginal copy-number normalization:
    #     Normalized contact = [2*p_rep*(C_cis + C_trans) + (1 - p_rep)*C_cis] / [ (1 + p_rep)^2 * C_norm ]?
    #     Wait: Harju SI §2.1 does NOT normalize away copy number (they preserve copy number m_i ~ 1 + p_rep(i) so diagonal/near-diagonal
    #     scales as (1 + p_rep) while single-fork model has sharp step 1 (ahead) vs 2 (behind)!).
    #     Let's compute the exact step-mismatch ratio:
    #       M_true(d) = 1 + p_rep(d)  (expected 40-kb contacts per cell with cohesion=0, pure copy-number step smearing!)
    #       M_single(d) = 2 if d < 0 else 1
    #       Contact mismatch ratio = M_true(d) / M_single(d)
    #       => Apparent distance shift (Gaussian 3D contact P ~ r^{-3}): (M_true / M_single)^{-1/3} - 1!
    #   Notice: for d > 0, M_true/M_single = 1 + Phi(-d/SD) in (1, 1.5] => APPARENT COMPACTION (-12.6% at d=0, decaying on scale SD!!).
    #   For d < 0, M_true/M_single = (1 + Phi(-d/SD))/2 in [0.75, 1) => APPARENT EXTENSION (+10.1% at d=0-, decaying on scale SD!!).
    artefact_analytic = {}
    for sd_kb in (220.0, 355.0):
        # Average over 40-kb span [d-20, d+20]
        y_art = []
        for dk in D_GRID_KB:
            p_rep = float(stats.norm.sf(dk / sd_kb))  # fraction of cells already replicated at d > 0
            # Pure copy-number step mismatch (no cohesion): R = (1 + p_rep) / 1
            # With typical MaxEnt effective scaling exponent alpha_c = 1/3 (3D Gaussian) and attenuated 1/6 (since far-field also shifts)
            y_art.append(float((1.0 + p_rep) ** (-1.0 / 3.0) - 1.0))
        y_art_arr = np.array(y_art)
        artefact_analytic[f"SD_{int(sd_kb)}kb"] = dict(
            note="Analytical pure-copy-number step mismatch (1 + Phi(-d/SD))^(-1/3) - 1 for d >= 0 (illustrative forward mechanism; exact MaxEnt numbers come from C1/C2/TM4 below)",
            d_kb=D_GRID_KB.tolist(),
            rel_ext=y_art_arr.tolist(),
            summary=summarize_profile(D_GRID_KB, y_art_arr),
        )

    # 3. Exact grounded readouts directly from C1, C2, and TM4 JSON files
    c1_raw = json.loads((ROOT / "analysis/harju_code_c1_20261118/results/c1_readout.json").read_text())
    c2_raw = json.loads((ROOT / "analysis/harju_code_c2_20261119/results/c2_readout.json").read_text())
    tm4_raw = json.loads((ROOT / "analysis/review_teammate_supercoiling_20261205/tm4/results/tm4_compare.json").read_text())

    def extract_c1_contrasts(entry: dict) -> dict:
        out = {}
        for wkey in ("bands_fork_registered", "bands_fork_registered_previous_window"):
            if wkey in entry:
                b = entry[wkey]
                out[wkey] = {
                    "near_minus_far_R": b["40|near|right"]["mean_pp"] - b["40|far|right"]["mean_pp"],
                    "near_minus_far_L": b["40|near|left"]["mean_pp"] - b["40|far|left"]["mean_pp"],
                    "behind_minus_far_R": b["40|behind|right"]["mean_pp"] - b["40|far|right"]["mean_pp"],
                    "behind_minus_far_L": b["40|behind|left"]["mean_pp"] - b["40|far|left"]["mean_pp"],
                }
        return out

    c1_summary = {k: extract_c1_contrasts(c1_raw[k]) for k in ("theirs_30__sep", "spreadc_30__sep", "theirs_45__sep", "spread_45__sep") if k in c1_raw}

    return dict(
        gaussian_dilution=dilution,
        analytic_step_mismatch=artefact_analytic,
        c1_grounded=c1_summary,
        tm4_grounded=dict(
            contrasts=tm4_raw["contrasts"],
            verdict=tm4_raw["verdict"],
            response=tm4_raw["response"],
        ),
    )


# ===========================================================================
# 4. Main Driver
# ===========================================================================
def main() -> None:
    t0 = time.perf_counter()
    OUT.mkdir(parents=True, exist_ok=True)
    sys.stdout.reconfigure(encoding="utf-8")

    # -----------------------------------------------------------------------
    # PART 1: Independent Audit of Biophysics.pdf (Eqs. 1-20) & Claude's Review
    # -----------------------------------------------------------------------
    pdf_e1, sf_e1 = make_e1_dist(L0_PDF)
    pdf_exp, sf_exp = make_exp_dist(L0_PDF)

    # Exact operating points reproducing teammates' -2.10% (E1, window at fork x=0)
    sig_2p1_lp50 = float(optimize.brentq(lambda s: cw_eq20(0.0, sbar_eq11(s, 50.0), pdf_e1, sf_e1) + 0.021, 1e-7, 0.2, xtol=1e-13))
    sig_2p1_lp45 = float(optimize.brentq(lambda s: cw_eq20(0.0, sbar_eq11(s, 45.0), pdf_e1, sf_e1) + 0.021, 1e-7, 0.2, xtol=1e-13))

    rho_eq4_2p1 = rho_from_sigma_eq4(sig_2p1_lp50)
    rho_exact_2p1 = rho_from_sigma_exact(sig_2p1_lp50)
    topoi_frac_at_2p1 = float((A_TOPOI_AMP * topoi_act(sig_2p1_lp50)) / gyrase_act(sig_2p1_lp50))
    rho_zero_eq4 = rho_from_sigma_eq4(0.0)
    rho_zero_exact = rho_from_sigma_exact(0.0)

    # Verify Claude's rho=0.41 vs true rho=0.4213
    sig_at_rho041 = sigma_star_eq4(0.41)
    cw_e1_at_rho041 = cw_eq20(0.0, sbar_eq11(sig_at_rho041, 50.0), pdf_e1, sf_e1)
    cw_cons_exp_at_rho041 = cw_eq20(0.0, sbar_eq11(sig_at_rho041, 50.0), pdf_exp, sf_exp, base_unc=1.0 - sbar_eq11(SIGMA0, 50.0))
    cw_cons_exp_at_2p1 = cw_eq20(0.0, sbar_eq11(sig_2p1_lp50, 50.0), pdf_exp, sf_exp, base_unc=1.0 - sbar_eq11(SIGMA0, 50.0))
    cw_cons_e1_at_2p1 = cw_eq20(0.0, sbar_eq11(sig_2p1_lp50, 50.0), pdf_e1, sf_e1, base_unc=1.0 - sbar_eq11(SIGMA0, 50.0))

    # Microscopic free-energy checks (Eq. 8-11)
    sb_2p1 = sbar_eq11(sig_2p1_lp50, 50.0)
    sb_2p1_exactlog = sbar_eq10_exact_log(sig_2p1_lp50, 50.0)
    ns_2p1 = C_WRITHE * sig_2p1_lp50 / B_HELIX
    loop_len_2p1_bp = sb_2p1 / ns_2p1
    loop_len_2p1_lp = (loop_len_2p1_bp * B0_RISE) / LP_DEFAULT
    Ns_in_10kb_2p1 = ns_2p1 * L0_PDF
    L_for_one_loop_bp = 1.0 / ns_2p1
    disc_10kb_2p1 = sbar_discrete_finite_L(sig_2p1_lp50, 10_000, 50.0)

    # Baseline consistency checks
    sb0_lp50 = sbar_eq11(SIGMA0, 50.0)
    sb0_lp45 = sbar_eq11(SIGMA0, 45.0)
    sig0_eff_for_alpha08 = sigma_for_sbar(1.0 - ALPHA_PDF, 50.0)
    rho_crossover_eq4 = rho_from_sigma_eq4(abs(SIGMA0))
    rho_crossover_exact = rho_from_sigma_exact(abs(SIGMA0))

    # Renewal inspection paradox Monte Carlo (1,000,000 samples)
    rng = np.random.default_rng(20261206)
    gaps = rng.exponential(L0_PDF, size=2_500_000)
    edges = np.cumsum(gaps)
    pts = rng.uniform(0.0, edges[-1] * 0.99, size=1_000_000)
    idx_nxt = np.searchsorted(edges, pts)
    rem_time_biased = edges[idx_nxt] - pts
    # Also simulate uniform domain-index sampling (what Eq. 18 actually computes!)
    dom_idx = rng.integers(0, len(gaps), size=1_000_000)
    rem_domain_index = gaps[dom_idx] * rng.uniform(0.0, 1.0, size=1_000_000)

    # Exact identity check: C_w^exp(x) == C_w^exp(0) * exp(-x / L0)
    x_check_kb = np.linspace(0.0, 200.0, 41)
    cw_exp_vals = np.array([cw_eq20(x * 1e3, sb_2p1, pdf_exp, sf_exp) for x in x_check_kb])
    cw_exp_analytic = cw_exp_vals[0] * np.exp(-x_check_kb / 10.0)
    exp_identity_err = float(np.max(np.abs(cw_exp_vals - cw_exp_analytic)))

    # Parameter scan over rho in [0.30, 0.95]
    rho_scan = []
    for r in np.round(np.linspace(0.30, 0.95, 66), 4):
        s4 = sigma_star_eq4(float(r))
        se = sigma_star_exact(float(r))
        sb_e = sbar_eq11(abs(se), 50.0)
        rho_scan.append(dict(
            rho=float(r),
            sigma_eq4=s4,
            sigma_exact=se,
            sbar_exact_abs=sb_e,
            cw0_e1_alpha_eq4=cw_eq20(0.0, sbar_eq11(s4, 50.0), pdf_e1, sf_e1) if s4 > 0 else None,
            cw0_exp_alpha_eq4=cw_eq20(0.0, sbar_eq11(s4, 50.0), pdf_exp, sf_exp) if s4 > 0 else None,
            cw0_exp_alpha_exact=cw_eq20(0.0, sbar_eq11(se, 50.0), pdf_exp, sf_exp) if se > 0 else None,
            cw0_exp_consistent_exact=cw_eq20(0.0, sb_e, pdf_exp, sf_exp, base_unc=1.0 - sb0_lp50),
            in_domain_consistent_exact=float(math.sqrt((1.0 - sb_e) / (1.0 - sb0_lp50)) - 1.0),
        ))

    # Window straddling audit (exact 11-bin Fig. 4D vs Claude's clipped 10..100 kb)
    p_e1_strad = profile_straddle(D_GRID_KB, sb_2p1, pdf_e1, sf_e1)
    p_e1_clip = profile_clipped(D_GRID_KB, sb_2p1, pdf_e1, sf_e1)
    p_exp_strad = profile_straddle(D_GRID_KB, sb_2p1, pdf_exp, sf_exp)
    p_exp_clip = profile_clipped(D_GRID_KB, sb_2p1, pdf_exp, sf_exp)

    # -----------------------------------------------------------------------
    # PART 2: Verbatim Harju Fig. 4A & 4D Verification
    # -----------------------------------------------------------------------
    harju_meas = load_harju_measured()

    # -----------------------------------------------------------------------
    # PART 3: H1a Static Profiles Across Parameter Space
    # -----------------------------------------------------------------------
    h1a_profiles = {}
    h1a_specs = [
        ("E1_L10_sig0021_alpha08_straddle", sig_2p1_lp50, "e1", 10.0, ALPHA_PDF, True),
        ("E1_L10_sig0021_alpha08_clipped", sig_2p1_lp50, "e1", 10.0, ALPHA_PDF, False),
        ("Exp_L10_sig0021_alpha08_straddle", sig_2p1_lp50, "exp", 10.0, ALPHA_PDF, True),
        ("Exp_L10_sig0021_alpha08_clipped", sig_2p1_lp50, "exp", 10.0, ALPHA_PDF, False),
        ("Exp_L50_sig0021_alpha08_straddle", sig_2p1_lp50, "exp", 50.0, ALPHA_PDF, True),
        ("Exp_L100_sig0021_alpha08_straddle", sig_2p1_lp50, "exp", 100.0, ALPHA_PDF, True),
        ("Exp_L100_sig0009_alpha08_straddle", 0.000897, "exp", 100.0, ALPHA_PDF, True),
        ("Exp_L200_sig0021_alpha08_straddle", sig_2p1_lp50, "exp", 200.0, ALPHA_PDF, True),
        ("LogNorm_mean10_s2_sig0013_alpha08_straddle", 0.001332, "lognorm", 10.0, ALPHA_PDF, True),
        ("Exp_L10_sig0021_consistent_straddle", sig_2p1_lp50, "exp", 10.0, 1.0 - sb0_lp50, True),
        ("Exp_L10_sig0050_consistent_straddle", 0.050, "exp", 10.0, 1.0 - sb0_lp50, True),
        ("Exp_L100_sig0050_consistent_straddle", 0.050, "exp", 100.0, 1.0 - sb0_lp50, True),
    ]
    for name, sig_v, kind, L0_kb, base_u, strad in h1a_specs:
        if kind == "e1":
            pf, sff = make_e1_dist(L0_kb * 1e3)
        elif kind == "exp":
            pf, sff = make_exp_dist(L0_kb * 1e3)
        else:
            pf, sff, _ = make_lognorm_rem_dist(L0_kb * 1e3, 2.0)
        sb = sbar_eq11(sig_v, 50.0)
        y = profile_straddle(D_GRID_KB, sb, pf, sff, base_unc=base_u) if strad else profile_clipped(D_GRID_KB, sb, pf, sff, base_unc=base_u)
        h1a_profiles[name] = dict(
            sigma_star=sig_v,
            dist=kind,
            L0_kb=L0_kb,
            base_unc=base_u,
            straddle=strad,
            sbar=sb,
            d_kb=D_GRID_KB.tolist(),
            rel_ext=y.tolist(),
            summary=summarize_profile(D_GRID_KB, y),
        )

    # -----------------------------------------------------------------------
    # PART 4: H1b (NEW) Dynamic Non-Steady-State Shrinking-Domain ODE
    # -----------------------------------------------------------------------
    print("Running H1b Model 1 (constant gyrase per domain)...", flush=True)
    h1b_m1_rho_exact = solve_h1b_model1_const_gyrase_per_domain(rho_exact_2p1, L0_PDF, V_FORK_ECOLI_BP_S, exact_one_plus_sigma=False)
    h1b_m1_rho_exact_1ps = solve_h1b_model1_const_gyrase_per_domain(rho_exact_2p1, L0_PDF, V_FORK_ECOLI_BP_S, exact_one_plus_sigma=True)
    h1b_m1_rho050 = solve_h1b_model1_const_gyrase_per_domain(0.50, L0_PDF, V_FORK_ECOLI_BP_S, exact_one_plus_sigma=False)
    h1b_m1_caulobacter = solve_h1b_model1_const_gyrase_per_domain(rho_exact_2p1, L0_PDF, V_FORK_HARJU_BINS_KB_MIN * 1000.0 / 60.0)
    h1b_m1_L100 = solve_h1b_model1_const_gyrase_per_domain(rho_exact_2p1, 100_000.0, V_FORK_ECOLI_BP_S)

    print("Running H1b Model 2 (constant gyrase density along DNA)...", flush=True)
    # 2A: L0 = 10 kb, rho0 = rho_exact_2p1 (~0.3954), swivel cap 0.06, 0.12, and uncapped
    h1b_m2_L10_cap006 = solve_h1b_model2_const_gyrase_density(rho_exact_2p1, L_cal_bp=10_000.0, domain_dist="exp", L0_bp=10_000.0, sigma_cap=0.06)
    h1b_m2_L10_cap012 = solve_h1b_model2_const_gyrase_density(rho_exact_2p1, L_cal_bp=10_000.0, domain_dist="exp", L0_bp=10_000.0, sigma_cap=0.12)
    h1b_m2_L10_uncap = solve_h1b_model2_const_gyrase_density(rho_exact_2p1, L_cal_bp=10_000.0, domain_dist="exp", L0_bp=10_000.0, sigma_cap=None)
    # Quadrature convergence check for Model 2 (n=80 vs n=120)
    h1b_m2_L10_conv120 = solve_h1b_model2_const_gyrase_density(rho_exact_2p1, L_cal_bp=10_000.0, domain_dist="exp", L0_bp=10_000.0, sigma_cap=0.06, n_Lprime=120, n_u=120)
    m2_quad_diff_pos = float(np.max(np.abs(np.array(h1b_m2_L10_cap006["profiles"]["posonly_alpha08_straddle"]) - np.array(h1b_m2_L10_conv120["profiles"]["posonly_alpha08_straddle"]))))
    m2_quad_diff_cons = float(np.max(np.abs(np.array(h1b_m2_L10_cap006["profiles"]["consistent_baseline_straddle"]) - np.array(h1b_m2_L10_conv120["profiles"]["consistent_baseline_straddle"]))))

    # 2B: CRITICAL TEST OF TM3 (L0=100 kb and LogNormal mean 10 kb s=2.0) at FIXED physical gyrase density k_g (L_cal = 10 kb)!
    h1b_m2_L100_fixed_kg = solve_h1b_model2_const_gyrase_density(rho_exact_2p1, L_cal_bp=10_000.0, domain_dist="exp", L0_bp=100_000.0, sigma_cap=0.06)
    h1b_m2_LN_fixed_kg = solve_h1b_model2_const_gyrase_density(rho_exact_2p1, L_cal_bp=10_000.0, domain_dist="lognorm", L0_bp=10_000.0, lognorm_s=2.0, sigma_cap=0.06)
    # 2C: L0=100 kb with 10x lower gyrase density (L_cal = 100 kb, so rho0 = 0.3954 at L=100 kb)
    h1b_m2_L100_rescaled_kg = solve_h1b_model2_const_gyrase_density(rho_exact_2p1, L_cal_bp=100_000.0, domain_dist="exp", L0_bp=100_000.0, sigma_cap=0.06)
    # 2D: Higher rho0 = 0.65 (higher fork/gyrase ratio so consistent baseline can compact!)
    h1b_m2_L10_rho065 = solve_h1b_model2_const_gyrase_density(0.65, L_cal_bp=10_000.0, domain_dist="exp", L0_bp=10_000.0, sigma_cap=0.06)

    for key_m, d_m in (
        ("m1_rho_exact", h1b_m1_rho_exact),
        ("m1_rho_exact_1ps", h1b_m1_rho_exact_1ps),
        ("m1_rho050", h1b_m1_rho050),
        ("m1_caulobacter", h1b_m1_caulobacter),
        ("m1_L100", h1b_m1_L100),
        ("m2_L10_cap006", h1b_m2_L10_cap006),
        ("m2_L10_cap012", h1b_m2_L10_cap012),
        ("m2_L10_uncap", h1b_m2_L10_uncap),
        ("m2_L100_fixed_kg", h1b_m2_L100_fixed_kg),
        ("m2_LN_fixed_kg", h1b_m2_LN_fixed_kg),
        ("m2_L100_rescaled_kg", h1b_m2_L100_rescaled_kg),
        ("m2_L10_rho065", h1b_m2_L10_rho065),
    ):
        d_m["summaries"] = {
            pk: summarize_profile(D_GRID_KB, np.array(pv))
            for pk, pv in d_m["profiles"].items()
            if pk != "d_kb"
        }

    # -----------------------------------------------------------------------
    # PART 5: H2 (Signed-sigma 1D), H3/H5 (Harju MD SMC & Springs), H4 (Additive Global Test), H6 (Fork Spread)
    # -----------------------------------------------------------------------
    print("Computing H2, H3, H4, H5, H6 baselines...", flush=True)
    h2_data = compute_h2_signed_sigma_profiles()
    h3_h5_data = load_h3_h5_harju_md_profiles()
    h6_data = compute_h6_fork_spread_and_readouts(sig_2p1_lp50)

    # H4 Additive test: C_40kb(Biophysics.pdf) + C_global(Fig 4A far_ahead) vs Harju measured 30, 45, 60 min
    h4_additive = {}
    for t_str in ("30", "45", "60"):
        mt = harju_meas["by_time"][t_str]
        c_glob = mt["far_ahead_gt200kb_pct"] / 100.0
        d_m = np.array(mt["profiles"]["arm_mean"]["d_kb"])
        y_m = np.array(mt["profiles"]["arm_mean"]["rel_ext"])
        mask_0_200 = (d_m >= 0.0) & (d_m <= 200.0)
        mask_20_100 = (d_m >= 20.0) & (d_m <= 100.0)
        entry_t = dict(far_ahead_global_pct=100.0 * c_glob, measured_fig4d_pct=mt["fig4d_arm_mean_pct"], variants={})
        for vname, y_local_grid in (
            ("E1_as_written_straddle", p_e1_strad),
            ("Exp_corrected_straddle", p_exp_strad),
            ("Exp_L100_sig0009_straddle", np.array(h1a_profiles["Exp_L100_sig0009_alpha08_straddle"]["rel_ext"])),
            ("Dynamic_M2_L10_cap006_posonly", np.array(h1b_m2_L10_cap006["profiles"]["posonly_alpha08_straddle"])),
        ):
            y_pred_m = np.interp(d_m[mask_0_200], D_GRID_KB, y_local_grid) + c_glob
            y_pred_20_100 = np.interp(d_m[mask_20_100], D_GRID_KB, y_local_grid) + c_glob
            fig4d_pred = fig4d_11bin_mean(D_GRID_KB, y_local_grid) + c_glob
            entry_t["variants"][vname] = dict(
                pred_fig4d_0_100_pct=float(100.0 * fig4d_pred),
                meas_fig4d_0_100_pct=float(mt["fig4d_arm_mean_pct"]),
                fig4d_gap_pp=float(100.0 * fig4d_pred - mt["fig4d_arm_mean_pct"]),
                rms_0_200kb_pp=float(100.0 * np.sqrt(np.mean((y_pred_m - y_m[mask_0_200]) ** 2))),
                rms_20_100kb_pp=float(100.0 * np.sqrt(np.mean((y_pred_20_100 - y_m[mask_20_100]) ** 2))),
                mean_20_100kb_pred_pct=float(100.0 * np.mean(y_pred_20_100)),
                mean_20_100kb_meas_pct=float(100.0 * np.mean(y_m[mask_20_100])),
            )
        h4_additive[t_str] = entry_t

    # Also record TM2 behind-fork NAP eviction result from Claude's JSON (read-only)
    tm2b_raw = json.loads((ROOT / "analysis/review_teammate_supercoiling_20261205/results/tm2b_behind_global.json").read_text())

    # Assemble full master JSON
    result = dict(
        meta=dict(
            date="2026-12-06",
            script=str(pathlib.Path(__file__).relative_to(ROOT)).replace("\\", "/"),
            elapsed_sec=round(time.perf_counter() - t0, 3),
            parameters_pdf=dict(
                sigma0=SIGMA0, b=B_HELIX, c=C_WRITHE, alpha=ALPHA_PDF, L0_bp=L0_PDF,
                sigma_tg=SIGMA_TG, eps_g=EPS_G, sigma_tI=SIGMA_TI, eps_I=EPS_I,
                lp_nm=LP_DEFAULT, b0_nm=B0_RISE, w_bp=W_WINDOW,
            ),
            v_fork_primary_kb_min=V_FORK_ECOLI_KB_MIN,
            v_fork_primary_bp_s=V_FORK_ECOLI_BP_S,
        ),
        audit_biophysics_pdf=dict(
            a_topoi_amplitude=A_TOPOI_AMP,
            K_tilde_lp50_bp=k_tilde(50.0),
            K_tilde_lp45_bp=k_tilde(45.0),
            rho_zero_crossing_eq4=rho_zero_eq4,
            rho_zero_crossing_exact=rho_zero_exact,
            operating_point_minus_2p1_pct=dict(
                lp50=dict(
                    sigma_star=sig_2p1_lp50,
                    rho_eq4=rho_eq4_2p1,
                    rho_exact=rho_exact_2p1,
                    topoi_fraction_of_gyrase=topoi_frac_at_2p1,
                    sbar_eq11=sb_2p1,
                    sbar_eq10_exact_log=sb_2p1_exactlog,
                    ns_per_bp=ns_2p1,
                    Ns_in_10kb_domain=Ns_in_10kb_2p1,
                    L_bp_for_single_loop=L_for_one_loop_bp,
                    loop_contour_length_bp=loop_len_2p1_bp,
                    loop_contour_length_in_lp=loop_len_2p1_lp,
                    loop_bending_energy_kBT=float(k_tilde(50.0) / loop_len_2p1_bp),
                    discrete_finite_10kb=disc_10kb_2p1,
                    cw0_e1_alpha08_pct=100.0 * cw_eq20(0.0, sb_2p1, pdf_e1, sf_e1),
                    cw0_exp_alpha08_pct=100.0 * cw_eq20(0.0, sb_2p1, pdf_exp, sf_exp),
                    cw0_e1_consistent_pct=100.0 * cw_cons_e1_at_2p1,
                    cw0_exp_consistent_pct=100.0 * cw_cons_exp_at_2p1,
                    in_domain_consistent_pct=100.0 * (math.sqrt((1.0 - sb_2p1) / (1.0 - sb0_lp50)) - 1.0),
                ),
                lp45=dict(
                    sigma_star=sig_2p1_lp45,
                    rho_eq4=rho_from_sigma_eq4(sig_2p1_lp45),
                    rho_exact=rho_from_sigma_exact(sig_2p1_lp45),
                ),
                claude_rho041_check=dict(
                    sigma_eq4_at_rho041=sig_at_rho041,
                    cw0_e1_at_rho041_pct=100.0 * cw_e1_at_rho041,
                    cw0_exp_consistent_at_rho041_pct=100.0 * cw_cons_exp_at_rho041,
                    note="Claude TEAM_NOTE wrote rho~0.41 for -2.1%; exact Eq.4 root is rho=0.4213 (exact Eq.2 with Topo I is rho=0.3954). At rho=0.41 Eq.4 gives -1.10% (and +32.9% self-consistent).",
                ),
            ),
            baseline_consistency=dict(
                sbar_at_sigma0_lp50=sb0_lp50,
                uncoiled_at_sigma0_lp50=1.0 - sb0_lp50,
                sbar_at_sigma0_lp45=sb0_lp45,
                uncoiled_at_sigma0_lp45=1.0 - sb0_lp45,
                alpha_pdf=ALPHA_PDF,
                sigma0_eff_needed_for_alpha08=sig0_eff_for_alpha08,
                rho_crossover_eq4=rho_crossover_eq4,
                rho_crossover_exact=rho_crossover_exact,
            ),
            renewal_inspection_paradox=dict(
                mc_samples=1_000_000,
                mean_L_rem_time_biased_mc_bp=float(rem_time_biased.mean()),
                sd_L_rem_time_biased_mc_bp=float(rem_time_biased.std()),
                mean_L_rem_exp_theory_bp=L0_PDF,
                mean_L_rem_domain_index_mc_bp=float(rem_domain_index.mean()),
                mean_L_rem_e1_theory_bp=0.5 * L0_PDF,
                exp_exact_decay_identity_max_err=exp_identity_err,
            ),
            window_straddle_vs_clip_at_sig2p1=dict(
                e1_fig4d_11bin_exact_straddle_pct=100.0 * fig4d_11bin_mean(D_GRID_KB, p_e1_strad),
                e1_fig4d_11bin_clipped_pct=100.0 * fig4d_11bin_mean(D_GRID_KB, p_e1_clip),
                e1_claude_10_100_clipped_pct=float(100.0 * np.mean(profile_clipped(D_CLAUDE_TM3_KB, sb_2p1, pdf_e1, sf_e1))),
                exp_fig4d_11bin_exact_straddle_pct=100.0 * fig4d_11bin_mean(D_GRID_KB, p_exp_strad),
                exp_fig4d_11bin_clipped_pct=100.0 * fig4d_11bin_mean(D_GRID_KB, p_exp_clip),
                exp_claude_10_100_clipped_pct=float(100.0 * np.mean(profile_clipped(D_CLAUDE_TM3_KB, sb_2p1, pdf_exp, sf_exp))),
                exp_d0_straddle_pct=float(100.0 * p_exp_strad[0]),
                exp_d0_clipped_pct=float(100.0 * p_exp_clip[0]),
                exp_d10_straddle_pct=float(100.0 * np.interp(10.0, D_GRID_KB, p_exp_strad)),
                exp_d10_clipped_pct=float(100.0 * np.interp(10.0, D_GRID_KB, p_exp_clip)),
            ),
            rho_scan=rho_scan,
        ),
        harju_measured=harju_meas,
        H1a_static_biophysics=h1a_profiles,
        H1b_dynamic_shrinking_ode=dict(
            quadrature_convergence_m2_n80_vs_n120=dict(
                max_abs_diff_posonly_straddle=m2_quad_diff_pos,
                max_abs_diff_consistent_straddle=m2_quad_diff_cons,
            ),
            model1_const_gyrase_per_domain=dict(
                rho_exact_ecoli=h1b_m1_rho_exact,
                rho_exact_ecoli_1plus_sigma=h1b_m1_rho_exact_1ps,
                rho050_ecoli=h1b_m1_rho050,
                rho_exact_caulobacter=h1b_m1_caulobacter,
                rho_exact_L100=h1b_m1_L100,
            ),
            model2_const_gyrase_density=dict(
                L10_cap006=h1b_m2_L10_cap006,
                L10_cap012=h1b_m2_L10_cap012,
                L10_uncapped=h1b_m2_L10_uncap,
                L100_fixed_kg=h1b_m2_L100_fixed_kg,
                LogNorm_mean10_s2_fixed_kg=h1b_m2_LN_fixed_kg,
                L100_rescaled_kg=h1b_m2_L100_rescaled_kg,
                L10_rho065_cap006=h1b_m2_L10_rho065,
            ),
        ),
        H2_signed_sigma_1d=h2_data,
        H3_H5_smc_and_springs=h3_h5_data,
        H4_nap_and_global_additive=dict(
            additive_test=h4_additive,
            tm2b_behind_fork_grounded=tm2b_raw,
        ),
        H6_fork_spread_artefact=h6_data,
    )

    out_path = OUT / "phase23_fork_profiles_and_audit.json"
    out_path.write_text(json.dumps(result, indent=1), encoding="utf-8")

    # Compact console summary
    print(f"\nWrote {out_path} in {result['meta']['elapsed_sec']:.2f} s")
    op = result["audit_biophysics_pdf"]["operating_point_minus_2p1_pct"]["lp50"]
    print(f"AUDIT: a={A_TOPOI_AMP:.5f}, sigma*(E1=-2.1%)={op['sigma_star']:.6f}, rho_Eq4={op['rho_eq4']:.5f}, rho_exact={op['rho_exact']:.5f}, TopoI/gyr={100*op['topoi_fraction_of_gyrase']:.2f}%")
    print(f"MICROSCOPIC: Ns(10kb)={op['Ns_in_10kb_domain']:.3f} loops, loop_len={op['loop_contour_length_bp']:.0f} bp ({op['loop_contour_length_in_lp']:.1f} lp), e={op['loop_bending_energy_kBT']:.2f} kBT")
    print(f"BASELINE: 1-sbar(|sigma0|)={1-sb0_lp50:.4f} vs alpha=0.8; consistent Cw0(exp)={op['cw0_exp_consistent_pct']:+.2f}%, C_in={op['in_domain_consistent_pct']:+.2f}%")
    rp = result["audit_biophysics_pdf"]["renewal_inspection_paradox"]
    print(f"RENEWAL MC: time-biased mean={rp['mean_L_rem_time_biased_mc_bp']:.1f} bp (theory 10000), domain-idx mean={rp['mean_L_rem_domain_index_mc_bp']:.1f} bp (E1 theory 5000)")
    ws = result["audit_biophysics_pdf"]["window_straddle_vs_clip_at_sig2p1"]
    print(f"FIG4D 11-BIN: E1 straddle={ws['e1_fig4d_11bin_exact_straddle_pct']:+.2f}% (Claude clip={ws['e1_claude_10_100_clipped_pct']:+.2f}%), Exp straddle={ws['exp_fig4d_11bin_exact_straddle_pct']:+.2f}% (Claude clip={ws['exp_claude_10_100_clipped_pct']:+.2f}%)")
    print(f"H1b MODEL 1 (const gyrase/domain, rho={rho_exact_2p1:.4f}, L0=10kb, v=43kb/min): t_transit={h1b_m1_rho_exact['t_transit_L0_s']:.2f}s, t_zero={h1b_m1_rho_exact['t_zero_L0_s']:.2f}s (u={h1b_m1_rho_exact['u_zero']:.3f}), t_95={h1b_m1_rho_exact['t_95_L0_s']:.2f}s (u={h1b_m1_rho_exact['u_95']:.3f}), gyrase_req={h1b_m1_rho_exact['gyrase_turns_per_s_required']:.1f} turns/s")
    print("  M1 posonly Fig4D:", f"{h1b_m1_rho_exact['summaries']['posonly_alpha08_straddle']['fig4d_0_100_11bin_pct']:+.2f}%", "consistent Fig4D:", f"{h1b_m1_rho_exact['summaries']['consistent_baseline_straddle']['fig4d_0_100_11bin_pct']:+.2f}%")
    print(f"H1b MODEL 2 (const gyrase density, rho0={rho_exact_2p1:.4f} at 10kb, cap=0.06): L_blowup={h1b_m2_L10_cap006['L_crit_blowup_kb']:.2f} kb, L_zero_qss={h1b_m2_L10_cap006['L_crit_zero_qss_kb']:.2f} kb, quad_diff={m2_quad_diff_pos:.2e}")
    for nm, dm in (
        ("M2 L10 cap006", h1b_m2_L10_cap006),
        ("M2 L10 cap012", h1b_m2_L10_cap012),
        ("M2 L10 uncap", h1b_m2_L10_uncap),
        ("M2 L100 FIXED kg", h1b_m2_L100_fixed_kg),
        ("M2 LogNorm FIXED kg", h1b_m2_LN_fixed_kg),
        ("M2 L100 rescaled kg", h1b_m2_L100_rescaled_kg),
        ("M2 L10 rho065", h1b_m2_L10_rho065),
    ):
        s_pos = dm["summaries"]["posonly_alpha08_straddle"]
        s_con = dm["summaries"]["consistent_baseline_straddle"]
        dg = dm["diagnostics"]
        print(f"  {nm:20s}: f(sig>0)={dg['frac_time_sigma_positive']:.3f}, f(sig>|s0|)={dg['frac_time_sigma_above_abs_sigma0']:.3f} | posonly: d20={s_pos['at_d20_pct']:+.2f}%, Fig4D={s_pos['fig4d_0_100_11bin_pct']:+.2f}%, n-f={s_pos['near_minus_far_pp']:+.2f}pp | cons: d20={s_con['at_d20_pct']:+.2f}%, Fig4D={s_con['fig4d_0_100_11bin_pct']:+.2f}%, n-f={s_con['near_minus_far_pp']:+.2f}pp")


if __name__ == "__main__":
    main()
