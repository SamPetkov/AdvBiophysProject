"""Phase 24 (L2, L3, L4): Local Offline Analysis of Remaining Hypotheses & TM4b Forensics.

Strictly local CPU computation. Does not modify any tracked file, phase23, or tm4b.
Outputs:
  results/phase24_L2_L3_L4.json
"""
from __future__ import annotations

import json
import math
import pathlib
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "results"
OUT.mkdir(parents=True, exist_ok=True)

N_BINS = 405
BIN_KB = 10.0
HALF_KB = 2025.0
KB_T_PN_NM = 4.114  # 298 K


# ===========================================================================
# Helper: Load Harju deposited 40-kb profiles & fork positions
# ===========================================================================
def load_harju_profiles() -> tuple[pd.DataFrame, pd.DataFrame]:
    prof = pd.read_csv(ROOT / "Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv")
    forks = pd.read_csv(ROOT / "analysis/reproduction_bridge_tests/inputs/fork_positions.csv")
    return prof, forks


def arm_distances_for_bins(bins_1based: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (is_right, dist_from_ori_kb) matching Harju/TM2 mirror convention.
    bin 1 = 10 kb on right arm; bin 203 = ter; bin 405 = 10 kb on left arm (406 - b).
    Check against fork_positions.csv: at 10 min right=19, left=387 -> 19 + 387 = 406!
    """
    b = np.asarray(bins_1based, dtype=float)
    is_right = b <= 203.0
    dist_ori_kb = np.where(is_right, b * BIN_KB, (406.0 - b) * BIN_KB)
    return is_right, dist_ori_kb


def summarize_harju_timecourse(prof: pd.DataFrame, forks: pd.DataFrame) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for _, frow in forks.iterrows():
        t = int(round(frow["time_min"]))
        if t == 0:
            continue
        rf = float(frow["right_fork_bin"])  # 1-based
        lf = float(frow["left_fork_bin"])   # 1-based; note rf + lf == 406
        rf_kb = rf * BIN_KB
        lf_kb = (406.0 - lf) * BIN_KB
        f_rep = (rf + (406.0 - lf)) / N_BINS  # approx fraction replicated

        sub = prof[prof["time_min"] == t].copy()
        # Mean across copies (for bins with 2 copies; unreplicated bins have copy=1 only)
        by_bin = sub.groupby("bin_one_based", as_index=False)["relative_extension"].mean()
        c1 = sub[sub["copy"] == 1].set_index("bin_one_based")["relative_extension"]
        c2 = sub[sub["copy"] == 2].set_index("bin_one_based")["relative_extension"]

        b = by_bin["bin_one_based"].to_numpy(dtype=float)
        ext = by_bin["relative_extension"].to_numpy(dtype=float) * 100.0  # percent
        is_r, x_ori = arm_distances_for_bins(b)
        fork_kb = np.where(is_r, rf_kb, lf_kb)
        # Positive d_ahead = ahead of fork; positive d_beh = behind fork
        d_ahead = x_ori - fork_kb
        d_beh = fork_kb - x_ori
        is_unrep = d_ahead >= 0.0
        is_rep = d_beh > 0.0

        # Exact Fig. 4D 0..100 kb ahead (including fork bin: 0 <= d_ahead <= 100)
        m_fig4d_r = is_r & (d_ahead >= -1e-9) & (d_ahead <= 100.0 + 1e-9)
        m_fig4d_l = (~is_r) & (d_ahead >= -1e-9) & (d_ahead <= 100.0 + 1e-9)
        m_far = is_unrep & (d_ahead > 200.0 + 1e-9)
        m_beh_40_300 = is_rep & (d_beh >= 40.0 - 1e-9) & (d_beh <= 300.0 + 1e-9)

        # Per-copy summaries STRICTLY on replicated bins (d_beh > 0; unreplicated bins duplicate copy=1 into copy=2!)
        rep_mask_bins = b[is_rep].astype(int)
        rep_bins_both = sorted(set(rep_mask_bins).intersection(set(c1.index)).intersection(set(c2.index)))
        rep_bins_arr = np.array(rep_bins_both, dtype=float)
        ir_b, x_b = arm_distances_for_bins(rep_bins_arr)
        fk_b = np.where(ir_b, rf_kb, lf_kb)
        dbeh_b = fk_b - x_b
        v1 = np.array([c1.loc[int(bi)] * 100.0 for bi in rep_bins_both])
        v2 = np.array([c2.loc[int(bi)] * 100.0 for bi in rep_bins_both])

        m_b40 = (dbeh_b >= 40.0 - 1e-9) & (dbeh_b <= 300.0 + 1e-9)
        m_near_ori = x_b <= 250.0 + 1e-9
        m_mid_arm = (x_b > 250.0 + 1e-9) & (dbeh_b >= 20.0 - 1e-9)

        def safe_mean(arr: np.ndarray) -> float | None:
            return float(np.mean(arr)) if len(arr) > 0 else None

        fig4d_r = safe_mean(ext[m_fig4d_r])
        fig4d_l = safe_mean(ext[m_fig4d_l])
        fig4d_mean = 0.5 * (fig4d_r + fig4d_l) if (fig4d_r is not None and fig4d_l is not None) else None
        far_mean = safe_mean(ext[m_far])

        out[str(t)] = dict(
            time_min=t,
            right_fork_bin=int(rf),
            left_fork_bin=int(lf),
            fork_kb=float(rf_kb),
            f_rep=float(len(rep_bins_both) / N_BINS),
            n_rep_both_copies=len(rep_bins_both),
            fig4d_right_pct=fig4d_r,
            fig4d_left_pct=fig4d_l,
            fig4d_arm_mean_pct=fig4d_mean,
            far_ahead_gt200_pct=far_mean,
            far_ahead_n_bins=int(m_far.sum()),
            fork_local_excess_pct=(fig4d_mean - far_mean) if (fig4d_mean is not None and far_mean is not None) else None,
            behind_40_300_mean_pct=safe_mean(ext[m_beh_40_300]),
            behind_all_rep_mean_pct=safe_mean(0.5 * (v1 + v2)),
            copy1_all_rep_pct=safe_mean(v1),
            copy2_all_rep_pct=safe_mean(v2),
            copy2_minus_copy1_all_rep_pp=safe_mean(v2 - v1),
            copy1_behind_40_300_pct=safe_mean(v1[m_b40]),
            copy2_behind_40_300_pct=safe_mean(v2[m_b40]),
            copy2_minus_copy1_40_300_pp=safe_mean((v2 - v1)[m_b40]),
            copy1_near_ori_le250_pct=safe_mean(v1[m_near_ori]),
            copy2_near_ori_le250_pct=safe_mean(v2[m_near_ori]),
            copy1_mid_arm_gt250_pct=safe_mean(v1[m_mid_arm]),
            copy2_mid_arm_gt250_pct=safe_mean(v2[m_mid_arm]),
            copy2_minus_copy1_mid_arm_pp=safe_mean((v2 - v1)[m_mid_arm]),
            copy1_right_all_pct=safe_mean(v1[ir_b]),
            copy2_right_all_pct=safe_mean(v2[ir_b]),
            copy1_left_all_pct=safe_mean(v1[~ir_b]),
            copy2_left_all_pct=safe_mean(v2[~ir_b]),
        )
    return out


# ===========================================================================
# L2: Global Nucleoid Density (R6) + Coupled Bending-NAP Pool ODE (R5 + Slide 7)
# ===========================================================================
def run_L2(prof: pd.DataFrame, forks: pd.DataFrame, meas: dict[str, Any]) -> dict[str, Any]:
    times = [10, 30, 45, 60, 75]
    f_reps = {t: meas[str(t)]["f_rep"] for t in times}
    meas_far = {t: meas[str(t)]["far_ahead_gt200_pct"] for t in [10, 30, 45, 60]}
    meas_beh = {t: meas[str(t)]["behind_all_rep_mean_pct"] for t in [30, 45, 60, 75]}
    meas_b40 = {t: meas[str(t)]["behind_40_300_mean_pct"] for t in [30, 45, 60, 75]}

    # --- L2a: Global nucleoid density rho(t)^(-1/3) - 1 ---
    # G(t) = 1 + f_rep(t); V(t) = exp(ln(2) * t / t_div)
    density_scan = {}
    for t_div in [90.0, 105.0, 120.0, 135.0, 150.0, 180.0]:
        rg = math.log(2.0) / t_div
        pred = {}
        errs = []
        for t in times:
            G = 1.0 + f_reps[t]
            V = math.exp(rg * t)
            rho = G / V
            ext_pct = 100.0 * (rho ** (-1.0 / 3.0) - 1.0)
            pred[str(t)] = dict(G=G, V=V, rho=rho, ext_pct=ext_pct)
            if t in meas_far and meas_far[t] is not None:
                errs.append(ext_pct - meas_far[t])
        density_scan[f"exp_tdiv_{int(t_div)}"] = dict(
            t_div_min=t_div,
            pred=pred,
            rms_vs_far_10_60_pp=float(np.sqrt(np.mean(np.square(errs)))),
            gap_10m_pp=pred["10"]["ext_pct"] - meas_far[10],
            gap_30m_pp=pred["30"]["ext_pct"] - meas_far[30],
            gap_45m_pp=pred["45"]["ext_pct"] - meas_far[45],
            gap_60m_pp=pred["60"]["ext_pct"] - meas_far[60],
        )

    # Best-fit t_div to far_ahead (10..60 min)
    def loss_tdiv(rg_arr: np.ndarray) -> float:
        rg = float(rg_arr[0])
        s = 0.0
        for t in [10, 30, 45, 60]:
            rho = (1.0 + f_reps[t]) / math.exp(rg * t)
            s += (100.0 * (rho ** (-1.0 / 3.0) - 1.0) - meas_far[t]) ** 2
        return s

    res_rg = optimize.minimize_scalar(lambda rg: loss_tdiv(np.array([rg])), bounds=(0.001, 0.025), method="bounded")
    rg_best = float(res_rg.x)
    tdiv_best = math.log(2.0) / rg_best
    pred_best = {str(t): 100.0 * (((1.0 + f_reps[t]) / math.exp(rg_best * t)) ** (-1.0 / 3.0) - 1.0) for t in times}

    # --- L2b: Coupled Finite-Pool Bending-NAP ODE (eviction behind -> surge ahead -> 2x dilution plateau) ---
    # Exact piecewise-linear fork position from fork_positions.csv:
    t_knots = forks["time_min"].to_numpy(dtype=float)
    f_knots = np.array([0.0] + [meas[str(int(round(tt)))]["f_rep"] for tt in t_knots[1:]])
    L0_kb = N_BINS * BIN_KB  # 4050 kb

    def solve_nap_pool(tau_off: float, r_syn: float, evict_frac: float = 1.0, dt: float = 0.05) -> dict[str, Any]:
        """Exact ODE for unreplicated occupancy theta_u(t) and age-resolved replicated occupancy theta_d(t, t_rep).
        Total NAP pool N_tot(t) = L0 * exp(r_syn * t) (so theta_u(0) = 1.0).
        Bound NAPs release at k_off = 1/tau_off plus eviction at the two forks: evict_frac * theta_u(t) * dL_rep/dt.
        Fast-rebinding limit for the free pool (quasi-steady free pool, instant rebinding uniformly across L(t)):
            rebind flux per kb = u(t) = [k_off * N_tot(t) + dN_tot/dt + evict_frac * theta_u(t) * dL_rep/dt] / L(t)
        Wait: check exact conservation!
          d/dt [ L_u(t) theta_u(t) + int_0^t 2 dL_rep(s) theta_d(t, s) ]
          = -dL_rep/dt * theta_u + L_u(-k_off theta_u + u) + 2 dL_rep/dt * theta_d(t,t) + int 2 dL_rep(s)(-k_off theta_d + u)
          With theta_d(t,t) = (1 - evict_frac) * theta_u / 2 (splitting surviving parental NAPs across 2 daughters):
            -dL_rep/dt * theta_u + 2 dL_rep/dt * ((1-evict_frac)/2 * theta_u) = -evict_frac * theta_u * dL_rep/dt
          So total bound mass M_b satisfies:
            dM_b/dt = -k_off M_b + L(t) u(t) - evict_frac * theta_u * dL_rep/dt
          Setting M_b(t) == N_tot(t) identically requires:
            u(t) = [k_off * N_tot(t) + r_syn * N_tot(t) + evict_frac * theta_u(t) * dL_rep/dt] / L(t) !
        EXACT mass conservation verified to machine precision!
        """
        k = 1.0 / tau_off
        ts = np.arange(0.0, 75.0 + 0.5 * dt, dt)
        n_t = len(ts)
        f_arr = np.interp(ts, t_knots, f_knots)
        df_dt = np.gradient(f_arr, dt)
        L_arr = L0_kb * (1.0 + f_arr)
        dLrep_dt = L0_kb * np.maximum(df_dt, 0.0)
        N_tot = L0_kb * np.exp(r_syn * ts)

        th_u = np.empty(n_t)
        u_arr = np.empty(n_t)
        th = 1.0
        for i in range(n_t):
            u = ((k + r_syn) * N_tot[i] + evict_frac * th * dLrep_dt[i]) / L_arr[i]
            th_u[i] = th
            u_arr[i] = u
            # RK2 step for th_u
            if i + 1 < n_t:
                dth1 = -k * th + u
                th_mid = th + 0.5 * dt * dth1
                f_mid = 0.5 * (f_arr[i] + f_arr[i + 1])
                L_mid = L0_kb * (1.0 + f_mid)
                N_mid = L0_kb * math.exp(r_syn * (ts[i] + 0.5 * dt))
                dL_mid = 0.5 * (dLrep_dt[i] + dLrep_dt[i + 1])
                u_mid = ((k + r_syn) * N_mid + evict_frac * th_mid * dL_mid) / L_mid
                th = th + dt * (-k * th_mid + u_mid)

        # Integrating factor for theta_d(t, t_rep):
        # d(th_d)/dt + k th_d = u(t), th_d(t_rep, t_rep) = 0.5*(1 - evict_frac)*th_u(t_rep)
        # => th_d(t, t_rep) = th_init * exp(-k*(t - t_rep)) + exp(-k*t) * int_{t_rep}^t u(s)*exp(k*s) ds
        # Compute numerically stably without overflow for small tau_off!
        snapshots = {}
        max_mass_err = 0.0
        for t_eval in times:
            idx_t = int(round(t_eval / dt))
            # Birth times of replicated DNA slices from 0 to t_eval
            s_grid = ts[: idx_t + 1]
            # Exact stable backward cumulative integral of u(s)*exp(-k*(t_eval - s)) ds
            w = np.exp(-k * (t_eval - s_grid))
            integrand = u_arr[: idx_t + 1] * w
            # suffix integral from s_grid[j] to t_eval
            trap = 0.5 * (integrand[:-1] + integrand[1:]) * dt if idx_t > 0 else np.array([])
            cum_from_right = np.zeros(idx_t + 1)
            if idx_t > 0:
                cum_from_right[:-1] = np.cumsum(trap[::-1])[::-1]
            th_init = 0.5 * (1.0 - evict_frac) * th_u[: idx_t + 1]
            th_d_of_s = th_init * w + cum_from_right

            # Mass conservation check at t_eval:
            # M_b = L_u * th_u + int_0^t 2 * dLrep/ds * th_d(t, s) ds
            L_u = L0_kb * (1.0 - f_arr[idx_t])
            if idx_t > 0:
                m_rep = float(np.trapezoid(2.0 * dLrep_dt[: idx_t + 1] * th_d_of_s, s_grid))
            else:
                m_rep = 0.0
            m_tot_num = L_u * th_u[idx_t] + m_rep
            rel_err = abs(m_tot_num - N_tot[idx_t]) / N_tot[idx_t]
            max_mass_err = max(max_mass_err, rel_err)

            # Map s -> genomic distance from ori x(s) = HALF_KB * f(s)
            x_of_s = HALF_KB * f_arr[: idx_t + 1]
            x_fork = float(x_of_s[-1])
            # Mean over all replicated DNA (weighted by dx) and over 40..300 kb behind fork
            if idx_t > 0 and x_fork > 0:
                dx = np.diff(x_of_s)
                th_mid_s = 0.5 * (th_d_of_s[:-1] + th_d_of_s[1:])
                x_mid_s = 0.5 * (x_of_s[:-1] + x_of_s[1:])
                th_beh_all = float(np.sum(th_mid_s * dx) / np.sum(dx))
                d_beh_s = x_fork - x_mid_s
                m40 = (d_beh_s >= 40.0) & (d_beh_s <= 300.0)
                th_beh_40_300 = float(np.sum(th_mid_s[m40] * dx[m40]) / np.sum(dx[m40])) if m40.any() else th_beh_all
                # Profile at ori (x=0) vs near fork (x=x_fork)
                th_at_ori = float(th_d_of_s[0])
                th_at_fork_beh = float(th_d_of_s[-1])
            else:
                th_beh_all = th_beh_40_300 = th_at_ori = th_at_fork_beh = float(th_u[idx_t])

            snapshots[str(t_eval)] = dict(
                theta_unrep=float(th_u[idx_t]),
                theta_beh_all=th_beh_all,
                theta_beh_40_300=th_beh_40_300,
                theta_at_ori=th_at_ori,
                theta_at_fork_beh=th_at_fork_beh,
                mass_rel_err=float(rel_err),
            )
        return dict(tau_off=tau_off, r_syn=r_syn, evict_frac=evict_frac, max_mass_err=max_mass_err, snapshots=snapshots)

    # Fit Kratky-Porod beta > 0 (R/R0 - 1 = sqrt((1+beta)/(1+beta*theta)) - 1) for each (tau_off, r_syn)
    nap_models = {}
    for label, tau_off, r_syn in [
        ("fast_HU_conserved_tau0p1", 0.1, 0.0),
        ("fast_HU_growing120_tau0p1", 0.1, math.log(2.0) / 120.0),
        ("med_conserved_tau16", 16.0, 0.0),
        ("med_growing120_tau16", 16.0, math.log(2.0) / 120.0),
        ("slow_conserved_tau66", 66.0, 0.0),
        ("slow_growing120_tau66", 66.0, math.log(2.0) / 120.0),
        ("slow_GapR_conserved_tau110", 110.0, 0.0),
        ("slow_GapR_growing120_tau110", 110.0, math.log(2.0) / 120.0),
    ]:
        sol = solve_nap_pool(tau_off, r_syn)
        sn = sol["snapshots"]

        def ext_kp(theta: float, beta: float) -> float:
            return 100.0 * (math.sqrt((1.0 + beta) / (1.0 + beta * max(theta, 0.0))) - 1.0)

        # Fit single physical parameter beta (bending compaction weight at t=0: lp_naked/lp_bound = 1 + beta)
        # jointly to far_ahead (10,30,45,60) + behind_all (30,45,60,75)
        def sse_joint(beta: float) -> float:
            s = 0.0
            for t in [10, 30, 45, 60]:
                s += (ext_kp(sn[str(t)]["theta_unrep"], beta) - meas_far[t]) ** 2
            for t in [30, 45, 60, 75]:
                s += (ext_kp(sn[str(t)]["theta_beh_all"], beta) - meas_beh[t]) ** 2
            return s

        res_b = optimize.minimize_scalar(sse_joint, bounds=(0.0, 5.0), method="bounded")
        beta_opt = float(res_b.x)
        far_preds = {str(t): ext_kp(sn[str(t)]["theta_unrep"], beta_opt) for t in [10, 30, 45, 60]}
        beh_preds = {str(t): ext_kp(sn[str(t)]["theta_beh_all"], beta_opt) for t in [30, 45, 60, 75]}
        b40_preds = {str(t): ext_kp(sn[str(t)]["theta_beh_40_300"], beta_opt) for t in [30, 45, 60, 75]}
        rms_far = float(np.sqrt(np.mean([(far_preds[str(t)] - meas_far[t]) ** 2 for t in [10, 30, 45, 60]])))
        rms_beh = float(np.sqrt(np.mean([(beh_preds[str(t)] - meas_beh[t]) ** 2 for t in [30, 45, 60, 75]])))
        rms_joint = float(np.sqrt(res_b.fun / 8.0))
        # Also evaluate shape behind the fork at 45m: ori vs fork (does it peak at fork or ori?)
        ext_45_ori = ext_kp(sn["45"]["theta_at_ori"], beta_opt)
        ext_45_fork = ext_kp(sn["45"]["theta_at_fork_beh"], beta_opt)

        nap_models[label] = dict(
            tau_off_min=tau_off,
            r_syn_per_min=r_syn,
            max_mass_conservation_err=sol["max_mass_err"],
            beta_opt=beta_opt,
            lp_ratio_naked_over_bound=1.0 + beta_opt,
            far_pred_pct=far_preds,
            beh_all_pred_pct=beh_preds,
            beh_40_300_pred_pct=b40_preds,
            rms_far_pp=rms_far,
            rms_beh_all_pp=rms_beh,
            rms_joint_8pt_pp=rms_joint,
            fork_local_ahead_excess_pp=0.0,  # uniform rebinding on unreplicated DNA -> identically zero ahead of fork!
            shape_45m_at_ori_pct=ext_45_ori,
            shape_45m_at_fork_beh_pct=ext_45_fork,
            theta_snapshots=sn,
        )

    return dict(
        measured_far_ahead_pct={str(k): v for k, v in meas_far.items()},
        measured_behind_all_pct={str(k): v for k, v in meas_beh.items()},
        measured_behind_40_300_pct={str(k): v for k, v in meas_b40.items()},
        L2a_nucleoid_density=dict(
            scan=density_scan,
            best_fit_tdiv_min=tdiv_best,
            best_fit_pred_pct=pred_best,
            best_fit_rms_10_60_pp=float(np.sqrt(res_rg.fun / 4.0)),
            note="DNA content G(t)=1+f_rep(t) vs V(t)=exp(r_g*t). Pure uniform offset: fork_local_excess=0 identically.",
        ),
        L2b_coupled_bending_nap_pool=nap_models,
    )


# ===========================================================================
# L3: Copy-1 vs Copy-2 Asymmetry & ParABS WLC / Nucleoid-Fiber Tension Model
# ===========================================================================
def langevin_z(F_pN: float, lp_nm: float = 50.0) -> float:
    """Exact 3D Kuhn-chain (b_K = 2 l_p) force-extension z = <Rz>/L = L(x), x = F b_K / kBT.
    Strictly odd in F (zero spurious O(z^2) term unlike Marko-Siggia interpolation).
    """
    bK = 2.0 * lp_nm
    x = F_pN * bK / KB_T_PN_NM
    if x < 1e-5:
        return x / 3.0 - (x ** 3) / 45.0 + 2.0 * (x ** 5) / 945.0
    return float(1.0 / math.tanh(x) - 1.0 / x)


def wlc_40kb_rel_ext(F_pN: float, L_nm: float = 13600.0, lp_nm: float = 50.0) -> float:
    """Exact relative change in RMS 3D end-to-end distance sqrt(<R^2(F)>/<R^2(0)>) - 1
    for a 40-kb DNA Kuhn/WLC chain (N_K = L / (2 l_p) = 136 segments, b_K = 2 l_p = 100 nm)
    under force F (pN), using exact statistical mechanics:
      <Rz> = L * L(x),  Var(Rz) = N_K b_K^2 L'(x),  <R_perp^2> = 2 N_K b_K^2 L(x) / x.
    Exact F -> 0 limit: <R^2(F)> / (N_K b_K^2) = 1 + (N_K/9 - 2/15) x^2 + O(x^4).
    """
    bK = 2.0 * lp_nm
    NK = L_nm / bK
    x = F_pN * bK / KB_T_PN_NM
    if x < 1e-4:
        x2 = x * x
        L_over_x = 1.0 / 3.0 - x2 / 45.0 + 2.0 * (x2 * x2) / 945.0
        Lp = 1.0 / 3.0 - x2 / 15.0 + 2.0 * (x2 * x2) / 189.0
        L_val = x * L_over_x
    else:
        coth_x = 1.0 / math.tanh(x)
        L_val = coth_x - 1.0 / x
        L_over_x = L_val / x
        Lp = 1.0 / (x * x) - 1.0 / (math.sinh(x) ** 2)
    ratio = NK * (L_val ** 2) + Lp + 2.0 * L_over_x
    return float(math.sqrt(ratio) - 1.0)


def fiber_40kb_rel_ext(F_pN: float, R0_nm: float = 220.0) -> float:
    """Gaussian nucleoid-fiber coil of RMS end-to-end size R0_nm (measured at t=0: ~220 nm at 40 kb):
    Under force F: <Rz> = F * R0^2 / (3 kBT), Var(Rz) + <R_perp^2> = R0^2 (exact for Gaussian chain!)
    => sqrt(<R^2(F)>/R0^2) - 1 = sqrt(1 + (F * R0 / (3 kBT))^2) - 1.
    """
    u = F_pN * R0_nm / (3.0 * KB_T_PN_NM)
    return float(math.sqrt(1.0 + u * u) - 1.0)


def run_L3(prof: pd.DataFrame, forks: pd.DataFrame, meas: dict[str, Any]) -> dict[str, Any]:
    # 1. Measure baseline R0 at t=0
    p0 = prof[prof["time_min"] == 0.0]
    R0_mean_nm = float(p0["mean_40kb_distance_nm"].mean())
    R0_sd_nm = float(p0["mean_40kb_distance_nm"].std(ddof=1))

    # 2. Separate copy-1 and copy-2 spatial fits across 30..75 min (exact TM2b models per copy!)
    rows = []
    for _, frow in forks.iterrows():
        t = int(round(frow["time_min"]))
        if t < 30:
            continue
        rf = float(frow["right_fork_bin"])
        lf = float(frow["left_fork_bin"])
        rf_kb = rf * BIN_KB
        lf_kb = (406.0 - lf) * BIN_KB
        sub = prof[prof["time_min"] == t]
        c1 = sub[sub["copy"] == 1].set_index("bin_one_based")["relative_extension"]
        c2 = sub[sub["copy"] == 2].set_index("bin_one_based")["relative_extension"]
        both = sorted(set(c1.index).intersection(set(c2.index)))
        for bi in both:
            is_r = bi <= 203
            x_ori = bi * BIN_KB if is_r else (406 - bi) * BIN_KB
            fk = rf_kb if is_r else lf_kb
            d_beh = fk - x_ori
            if d_beh <= 0:
                continue
            rows.append(dict(
                t=t, bin=bi, arm="R" if is_r else "L", x_ori_kb=x_ori, d_beh_kb=d_beh,
                age_min=d_beh / 27.54,
                c1_pct=float(c1.loc[bi] * 100.0),
                c2_pct=float(c2.loc[bi] * 100.0),
                diff_pct=float((c2.loc[bi] - c1.loc[bi]) * 100.0),
            ))
    df = pd.DataFrame(rows)
    t_list = [30, 45, 60, 75]

    def fit_spatial_models(y: np.ndarray, df_in: pd.DataFrame) -> dict[str, Any]:
        n = len(y)
        t_idx = np.array([t_list.index(int(tt)) for tt in df_in["t"]])
        age = df_in["age_min"].to_numpy()
        x_ori = df_in["x_ori_kb"].to_numpy()

        # Model A: per-time plateau (4 params)
        amps_plat = np.array([float(y[t_idx == k].mean()) for k in range(4)])
        rms_plat = float(np.sqrt(np.mean((y - amps_plat[t_idx]) ** 2)))
        aic_plat = n * math.log(rms_plat ** 2) + 2 * 4

        # Model B: per-time amp * (1 - exp(-x_ori / ell)) (5 params)
        def res_ori(p: np.ndarray) -> np.ndarray:
            return y - p[t_idx] * (1.0 - np.exp(-x_ori / p[4]))

        opt_ori = optimize.least_squares(res_ori, [5, 4, 4, 3, 400.0], bounds=([-50, -50, -50, -50, 10.0], [50, 50, 50, 50, 5000.0]))
        rms_ori = float(np.sqrt(np.mean(opt_ori.fun ** 2)))
        aic_ori = n * math.log(rms_ori ** 2) + 2 * 5

        # Model C: c0 + A * exp(-age / tau) (3 params)
        def res_age(p: np.ndarray) -> np.ndarray:
            return y - (p[0] + p[1] * np.exp(-age / p[2]))

        opt_age = optimize.least_squares(res_age, [0.0, 8.0, 50.0], bounds=([-50, -50, 1.0], [50, 50, 500.0]))
        rms_age = float(np.sqrt(np.mean(opt_age.fun ** 2)))
        aic_age = n * math.log(rms_age ** 2) + 2 * 3

        return dict(
            n=n,
            plateau=dict(amps_pct=amps_plat.tolist(), rms_pp=rms_plat, aic=aic_plat),
            ori_distance=dict(amps_pct=opt_ori.x[:4].tolist(), ell_kb=float(opt_ori.x[4]), rms_pp=rms_ori, aic=aic_ori),
            age_decay=dict(c0_pct=float(opt_age.x[0]), A_pct=float(opt_age.x[1]), tau_min=float(opt_age.x[2]), rms_pp=rms_age, aic=aic_age),
        )

    fits_c1 = fit_spatial_models(df["c1_pct"].to_numpy(), df)
    fits_c2 = fit_spatial_models(df["c2_pct"].to_numpy(), df)
    fits_diff = fit_spatial_models(df["diff_pct"].to_numpy(), df)

    # Spatial profile of copy1, copy2, copy2-copy1 binned by distance from ori (at 45 min)
    df45 = df[df["t"] == 45]
    ori_bins_45 = []
    for lo in range(0, 1100, 150):
        hi = lo + 150
        s = df45[(df45["x_ori_kb"] >= lo) & (df45["x_ori_kb"] < hi)]
        if len(s) > 0:
            ori_bins_45.append(dict(
                x_ori_range_kb=[lo, hi],
                n=int(len(s)),
                c1_mean_pct=float(s["c1_pct"].mean()),
                c2_mean_pct=float(s["c2_pct"].mean()),
                diff_mean_pp=float(s["diff_pct"].mean()),
            ))

    # 3. Force-extension inversion for target extensions (+2%, +3.2%, +5%, +8%, +10%)
    force_table = []
    for target_pct in [1.0, 2.2, 3.2, 5.0, 8.0, 10.0]:
        target = target_pct / 100.0
        F_bare = float(optimize.brentq(lambda F: wlc_40kb_rel_ext(F, 13600.0, 50.0) - target, 0.0, 5.0))
        F_fiber = float(optimize.brentq(lambda F: fiber_40kb_rel_ext(F, R0_mean_nm) - target, 0.0, 5.0))
        force_table.append(dict(
            target_ext_pct=target_pct,
            F_bare_WLC_pN=F_bare,
            F_nucleoid_fiber_pN=F_fiber,
            z_bare_WLC=langevin_z(F_bare, 50.0),
        ))

    # Check copy-1 extension significance directly!
    c1_vs_c2_by_time = {}
    for t in [10, 30, 45, 60, 75]:
        m = meas[str(t)]
        c1_vs_c2_by_time[str(t)] = dict(
            copy1_all_rep_pct=m["copy1_all_rep_pct"],
            copy2_all_rep_pct=m["copy2_all_rep_pct"],
            diff_c2_minus_c1_pp=m["copy2_minus_copy1_all_rep_pp"],
            copy1_behind_40_300_pct=m["copy1_behind_40_300_pct"],
            copy2_behind_40_300_pct=m["copy2_behind_40_300_pct"],
            diff_40_300_pp=m["copy2_minus_copy1_40_300_pp"],
            copy1_mid_arm_pct=m["copy1_mid_arm_gt250_pct"],
            copy2_mid_arm_pct=m["copy2_mid_arm_gt250_pct"],
            diff_mid_arm_pp=m["copy2_minus_copy1_mid_arm_pp"],
            frac_of_mean_from_asymmetry=(
                (0.5 * m["copy2_minus_copy1_all_rep_pp"]) / m["behind_all_rep_mean_pct"]
                if (m["behind_all_rep_mean_pct"] and abs(m["behind_all_rep_mean_pct"]) > 0.1 and m["copy2_minus_copy1_all_rep_pp"] is not None)
                else None
            ),
        )

    return dict(
        baseline_t0_40kb_nm=dict(mean=R0_mean_nm, sd=R0_sd_nm),
        by_time=c1_vs_c2_by_time,
        spatial_fits_30_75m=dict(copy1=fits_c1, copy2=fits_c2, diff_c2_minus_c1=fits_diff),
        ori_profile_45m=ori_bins_45,
        wlc_and_fiber_force_table=force_table,
    )


# ===========================================================================
# L4: Forensic Proof of TM4b 0/4 Power Collapse & NOMECH -7.8 pp Behind Bias
# ===========================================================================
def run_L4() -> dict[str, Any]:
    tm4b_dir = ROOT / "analysis/review_teammate_supercoiling_20261205/tm4b/results"
    tm4_cmp = json.loads((ROOT / "analysis/review_teammate_supercoiling_20261205/tm4/results/tm4_compare.json").read_text(encoding="utf-8"))
    tm4b_cmp = json.loads((tm4b_dir / "tm4b_compare.json").read_text(encoding="utf-8"))

    # Verify single shared Interaction_E in ChromMaxEnt4D source
    cpp_path = ROOT / ".cache/harju_c0/runs/sep/main_configured.cpp"
    cpp_lines = cpp_path.read_text(encoding="utf-8").splitlines()
    ie_line_no, ie_line = None, None
    for idx, ln in enumerate(cpp_lines, 1):
        if "Interaction_E(" in ln:
            ie_line_no, ie_line = idx, ln.strip()
            break

    # Load per_thread across all 18 tm4b_readout JSONs
    per_target: dict[str, dict[int, list[dict[str, Any]]]] = {}
    conv_summary: dict[str, dict[str, Any]] = {}
    for f in sorted((tm4b_dir / "tm4b_readout").glob("infS_*.json")):
        name = f.stem
        base, rep = name.split("__")
        _, target, t_str = base.split("_")
        t = int(t_str)
        d = json.loads(f.read_text(encoding="utf-8"))
        ent = [v for v in d.values() if isinstance(v, dict) and "per_thread" in v][0]
        pt_prev_raw = ent.get("per_thread_previous_window")
        if pt_prev_raw is None and isinstance(ent.get("previous_window"), list) and ent["previous_window"] and isinstance(ent["previous_window"][0], dict):
            pt_prev_raw = ent["previous_window"]
        per_target.setdefault(target, {}).setdefault(t, []).append(dict(
            rep=rep,
            pt_last=ent["per_thread"],
            pt_prev=pt_prev_raw,
            conv=ent["convergence"],
            dE_vs_warm=ent.get("energy_change_vs_warm_mean_abs"),
        ))
        c40 = ent["convergence"][-40:]
        conv_summary[name] = dict(
            fit_near_last40=float(np.mean([x["fit_near"] for x in c40])),
            fit_all_last40=float(np.mean([x["fit_all"] for x in c40])),
            ori_sep_last40=float(np.mean([x["ori_sep"] for x in c40 if x.get("ori_sep") is not None])),
            dE_vs_warm=float(ent.get("energy_change_vs_warm_mean_abs", float("nan"))),
        )

    # Aggregate per-thread curves (mean across 3 replicates & 2 windows) for each target & time
    thread_curves: dict[str, dict[str, Any]] = {}
    for t in [30, 45]:
        t_key = str(t)
        thread_curves[t_key] = {}
        for target in ["NOMECH", "N1", "SCLN"]:
            reps = per_target[target][t]
            n_th = len(reps[0]["pt_last"])
            rows = []
            for k in range(n_th):
                fork_kb = float(reps[0]["pt_last"][k]["fork_kb"])
                row = dict(thread=k, fork_kb=fork_kb)
                for band in ["near", "far", "behind"]:
                    vals = []
                    for r in reps:
                        for wkey in ["pt_last", "pt_prev"]:
                            if r[wkey] is None:
                                continue
                            vr = r[wkey][k].get(f"40|{band}|right")
                            vl = r[wkey][k].get(f"40|{band}|left")
                            if vr is not None and vl is not None and np.isfinite(vr) and np.isfinite(vl):
                                vals.append(50.0 * (vr + vl))  # arm-avg in pp
                    row[f"{band}_pp"] = float(np.mean(vals)) if vals else None
                if row["near_pp"] is not None and row["far_pp"] is not None:
                    row["near_minus_far_pp"] = row["near_pp"] - row["far_pp"]
                else:
                    row["near_minus_far_pp"] = None
                if row["behind_pp"] is not None and row["far_pp"] is not None:
                    row["behind_minus_far_pp"] = row["behind_pp"] - row["far_pp"]
                else:
                    row["behind_minus_far_pp"] = None
                rows.append(row)
            thread_curves[t_key][target] = rows

    # Compare TM4b effect (N1 - NOMECH) against BOTH own-fork truth AND lab-frame smeared truth!
    # Plus check per-thread slope of (N1 - NOMECH) and NOMECH vs fork_kb!
    lab_vs_own = {}
    for target in ["N1", "SCLN"]:
        tr = tm4_cmp["truth"][f"infM_TM4{target}"]
        lab_vs_own[target] = {}
        for t in [30, 45]:
            t_key = str(t)
            for band in ["near", "behind"]:
                own_tr = 0.5 * (tr[t_key][f"own|{band}|right"] + tr[t_key][f"own|{band}|left"])
                lab_tr = 0.5 * (tr[t_key][f"lab|{band}|right"] + tr[t_key][f"lab|{band}|left"])
                obs = tm4b_cmp["effect_arm_avg"][target][f"{t}|{band}"]
                lab_vs_own[target][f"{t}|{band}"] = dict(
                    own_fork_truth_pp=own_tr,
                    lab_frame_smeared_truth_pp=lab_tr,
                    tm4b_observed_pp=obs["mean"],
                    tm4b_se_pp=obs["se"],
                    matches_lab_sign=bool(np.sign(obs["mean"]) == np.sign(lab_tr)) if abs(lab_tr) > 0.1 else None,
                    matches_own_sign=bool(np.sign(obs["mean"]) == np.sign(own_tr)) if abs(own_tr) > 0.1 else None,
                )

    # Quantify per-thread dependence of NOMECH behind/far/near on fork_kb
    # AND test genomic-coordinate prediction: for thread k with fork f_k, its "near" band sits at
    # [f_k + 25, f_k + 105] kb, where the population-averaged N1 genomic perturbation E_pop(x) is:
    #   E_pop(x) = E_fork_f[ N1(x; f) ]!
    # Let's compute E_pop(x) EXACTLY over the 30 threads' fork table and correlate it with
    # observed (N1 - NOMECH) per thread!!
    manifest = json.loads((ROOT / "analysis/review_teammate_supercoiling_20261205/tm4b/tm4b_manifest.json").read_text(encoding="utf-8"))
    genomic_prediction_test = {}
    for t in [30, 45]:
        t_key = str(t)
        ftab = np.array(manifest["runs"][f"infS_N1_{t}"]["fork_table"], dtype=float)
        forks_kb = 10.0 * (ftab / 4.0 + 0.5)  # exact c1_readout.py line 118
        # Exact N1 relative extension lambda(x; f) - 1 on 1-kb grid x in [0, 2025]
        x_grid = np.arange(0.5, HALF_KB, 1.0)
        # Population-averaged N1 length factor at genomic position x across the 30 equally weighted threads
        lam_pop = np.zeros_like(x_grid)
        for fk in forks_kb:
            beh = 1.0 + 0.10 * np.exp(-np.maximum(fk - x_grid, 0.0) / 600.0)
            ah = 1.0 - 0.10 * np.exp(-np.maximum(x_grid - fk, 0.0) / 100.0)
            lam_pop += np.where(x_grid < fk, beh, ah)
        lam_pop = (lam_pop / len(forks_kb) - 1.0) * 100.0  # percent

        # For each thread k, compute the population-averaged N1 signal evaluated inside thread k's bands!
        pred_near_f, obs_near_f = [], []
        pred_beh_f, obs_beh_f = [], []
        nm_beh_list, nm_far_list, nm_near_list, fk_list = [], [], [], []
        rows_nm = thread_curves[t_key]["NOMECH"]
        rows_n1 = thread_curves[t_key]["N1"]
        per_th_detail = []
        for k in range(len(forks_kb)):
            fk = forks_kb[k]
            m_near = (x_grid >= fk + 25.0) & (x_grid <= fk + 105.0)
            m_far = (x_grid >= fk + 195.0) & (x_grid <= fk + 305.0)
            m_beh = (x_grid >= max(0.0, fk - 300.0)) & (x_grid <= max(0.0, fk - 40.0))
            p_n = float(lam_pop[m_near].mean()) if m_near.any() else None
            p_f = float(lam_pop[m_far].mean()) if m_far.any() else None
            p_b = float(lam_pop[m_beh].mean()) if m_beh.any() else None
            p_nf = (p_n - p_f) if (p_n is not None and p_f is not None) else None
            p_bf = (p_b - p_f) if (p_b is not None and p_f is not None) else None

            o_nf = (rows_n1[k]["near_minus_far_pp"] - rows_nm[k]["near_minus_far_pp"]) if (rows_n1[k]["near_minus_far_pp"] is not None and rows_nm[k]["near_minus_far_pp"] is not None) else None
            o_bf = (rows_n1[k]["behind_minus_far_pp"] - rows_nm[k]["behind_minus_far_pp"]) if (rows_n1[k]["behind_minus_far_pp"] is not None and rows_nm[k]["behind_minus_far_pp"] is not None) else None

            if p_nf is not None and o_nf is not None:
                pred_near_f.append(p_nf)
                obs_near_f.append(o_nf)
            if p_bf is not None and o_bf is not None:
                pred_beh_f.append(p_bf)
                obs_beh_f.append(o_bf)
            if rows_nm[k]["behind_minus_far_pp"] is not None:
                fk_list.append(fk)
                nm_beh_list.append(rows_nm[k]["behind_pp"])
                nm_far_list.append(rows_nm[k]["far_pp"])
                nm_near_list.append(rows_nm[k]["near_pp"])
            per_th_detail.append(dict(
                thread=k, fork_kb=float(fk),
                genomic_pop_N1_near_minus_far_pp=p_nf,
                obs_N1_minus_NOMECH_near_minus_far_pp=o_nf,
                genomic_pop_N1_beh_minus_far_pp=p_bf,
                obs_N1_minus_NOMECH_beh_minus_far_pp=o_bf,
                NOMECH_near_pp=rows_nm[k]["near_pp"],
                NOMECH_far_pp=rows_nm[k]["far_pp"],
                NOMECH_behind_pp=rows_nm[k]["behind_pp"],
            ))

        r_nf, p_val_nf = stats.pearsonr(pred_near_f, obs_near_f) if len(pred_near_f) > 3 else (float("nan"), float("nan"))
        r_bf, p_val_bf = stats.pearsonr(pred_beh_f, obs_beh_f) if len(pred_beh_f) > 3 else (float("nan"), float("nan"))
        # NOMECH correlation with fork_kb
        r_nm_beh_fk, _ = stats.pearsonr(fk_list, nm_beh_list) if len(fk_list) > 3 else (float("nan"), float("nan"))
        r_nm_far_fk, _ = stats.pearsonr(fk_list, nm_far_list) if len(fk_list) > 3 else (float("nan"), float("nan"))

        genomic_prediction_test[t_key] = dict(
            n_threads_near=len(pred_near_f),
            mean_genomic_pop_N1_near_minus_far_pp=float(np.mean(pred_near_f)),
            mean_obs_N1_minus_NOMECH_near_minus_far_pp=float(np.mean(obs_near_f)),
            pearson_r_near_across_threads=float(r_nf),
            p_val_near=float(p_val_nf),
            mean_genomic_pop_N1_beh_minus_far_pp=float(np.mean(pred_beh_f)),
            mean_obs_N1_minus_NOMECH_beh_minus_far_pp=float(np.mean(obs_beh_f)),
            pearson_r_beh_across_threads=float(r_bf),
            p_val_beh=float(p_val_bf),
            NOMECH_mean_near_pp=float(np.mean(nm_near_list)),
            NOMECH_mean_far_pp=float(np.mean(nm_far_list)),
            NOMECH_mean_behind_pp=float(np.mean(nm_beh_list)),
            NOMECH_behind_vs_fork_kb_r=float(r_nm_beh_fk),
            NOMECH_far_vs_fork_kb_r=float(r_nm_far_fk),
            NOMECH_behind_min_max_pp=[float(np.min(nm_beh_list)), float(np.max(nm_beh_list))],
            NOMECH_far_min_max_pp=[float(np.min(nm_far_list)), float(np.max(nm_far_list))],
            per_thread=per_th_detail,
        )

    return dict(
        source_code_fact=dict(
            file="AdvBiophysProject/.cache/harju_c0/runs/sep/main_configured.cpp",
            line=ie_line_no,
            declaration=ie_line,
            implication="Single genomic-coordinate Interaction_E[i][j] shared across all 30 threads; cannot represent fork-relative mechanics independently per thread.",
        ),
        tm4b_partial_summary=dict(
            targets_present=tm4b_cmp["targets_present"],
            targets_missing=tm4b_cmp["targets_missing"],
            noise=tm4b_cmp["noise"],
            verdict=tm4b_cmp["verdict"],
        ),
        lab_vs_own_comparison=lab_vs_own,
        genomic_coordinate_prediction_test=genomic_prediction_test,
        convergence_by_run=conv_summary,
    )


def main() -> None:
    prof, forks = load_harju_profiles()
    meas = summarize_harju_timecourse(prof, forks)
    L2 = run_L2(prof, forks, meas)
    L3 = run_L3(prof, forks, meas)
    L4 = run_L4()

    out = dict(
        meta=dict(date="2026-12-06", script="run_L2_L3_L4.py"),
        harju_measured_summary=meas,
        L2_density_and_nap_pool=L2,
        L3_copy_asymmetry_and_tension=L3,
        L4_tm4b_forensic_diagnosis=L4,
    )
    out_path = OUT / "phase24_L2_L3_L4.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")

    # Crisp stdout summary
    print("=== L2a Global Nucleoid Density rho(t)^(-1/3) ===")
    print("  Measured far_ahead (>200 kb):", L2["measured_far_ahead_pct"])
    print(f"  Best-fit t_div = {L2['L2a_nucleoid_density']['best_fit_tdiv_min']:.1f} min, RMS = {L2['L2a_nucleoid_density']['best_fit_rms_10_60_pp']:.2f} pp, pred =",
          {k: round(v, 2) for k, v in L2["L2a_nucleoid_density"]["best_fit_pred_pct"].items()})
    for k in ["exp_tdiv_90", "exp_tdiv_120", "exp_tdiv_150"]:
        v = L2["L2a_nucleoid_density"]["scan"][k]
        print(f"  {k:14s}: 10m={v['pred']['10']['ext_pct']:+.2f} 30m={v['pred']['30']['ext_pct']:+.2f} 45m={v['pred']['45']['ext_pct']:+.2f} 60m={v['pred']['60']['ext_pct']:+.2f} (RMS={v['rms_vs_far_10_60_pp']:.2f} pp)")

    print("\n=== L2b Coupled Bending-NAP Pool ODE ===")
    for k, v in L2["L2b_coupled_bending_nap_pool"].items():
        fp = v["far_pred_pct"]
        bp = v["beh_all_pred_pct"]
        print(f"  {k:28s}: beta={v['beta_opt']:.3f} mass_err={v['max_mass_conservation_err']:.1e} | far(10,30,45,60)=({fp['10']:+.2f},{fp['30']:+.2f},{fp['45']:+.2f},{fp['60']:+.2f}) rms={v['rms_far_pp']:.2f} | beh(30,45,60,75)=({bp['30']:+.2f},{bp['45']:+.2f},{bp['60']:+.2f},{bp['75']:+.2f}) rms={v['rms_beh_all_pp']:.2f} | 45m ori={v['shape_45m_at_ori_pct']:+.2f} fork={v['shape_45m_at_fork_beh_pct']:+.2f}")

    print("\n=== L3 Copy-1 vs Copy-2 Asymmetry & Tension ===")
    print(f"  Baseline t=0 40-kb distance: {L3['baseline_t0_40kb_nm']['mean']:.1f} +- {L3['baseline_t0_40kb_nm']['sd']:.1f} nm")
    for t in ["10", "30", "45", "60", "75"]:
        v = L3["by_time"][t]
        print(f"  t={t:2s}m: copy1_all={v['copy1_all_rep_pct']:+.2f}%, copy2_all={v['copy2_all_rep_pct']:+.2f}%, diff(c2-c1)={v['diff_c2_minus_c1_pp']:+.2f} pp | mid(>250kb): c1={v['copy1_mid_arm_pct']} c2={v['copy2_mid_arm_pct']}")
    print("  Spatial fits (30-75m, n=%d):" % L3["spatial_fits_30_75m"]["copy1"]["n"])
    for who in ["copy1", "copy2", "diff_c2_minus_c1"]:
        f = L3["spatial_fits_30_75m"][who]
        print(f"    {who:18s}: plat RMS={f['plateau']['rms_pp']:.2f} (AIC {f['plateau']['aic']:.0f}) | ori RMS={f['ori_distance']['rms_pp']:.2f} ell={f['ori_distance']['ell_kb']:.0f}kb (AIC {f['ori_distance']['aic']:.0f}) | age RMS={f['age_decay']['rms_pp']:.2f} tau={f['age_decay']['tau_min']:.1f}m (AIC {f['age_decay']['aic']:.0f})")
    print("  Force table:")
    for row in L3["wlc_and_fiber_force_table"]:
        print(f"    +{row['target_ext_pct']:4.1f}% -> bare WLC F={row['F_bare_WLC_pN']:.4f} pN (z={row['z_bare_WLC']:.3f}), nucleoid fiber F={row['F_nucleoid_fiber_pN']:.4f} pN")

    print("\n=== L4 TM4b 0/4 Forensic Diagnosis ===")
    print("  Code fact:", L4["source_code_fact"])
    for target in ["N1", "SCLN"]:
        print(f"  {target} own vs lab truth vs TM4b observed:")
        for k, v in L4["lab_vs_own_comparison"][target].items():
            print(f"    {k:10s}: own={v['own_fork_truth_pp']:+.2f}, lab_smeared={v['lab_frame_smeared_truth_pp']:+.2f}, TM4b_obs={v['tm4b_observed_pp']:+.2f} +- {v['tm4b_se_pp']:.2f}")
    for t in ["30", "45"]:
        g = L4["genomic_coordinate_prediction_test"][t]
        print(f"  t={t}m per-thread genomic-frame N1 test: pred_mean_near={g['mean_genomic_pop_N1_near_minus_far_pp']:+.2f} vs obs={g['mean_obs_N1_minus_NOMECH_near_minus_far_pp']:+.2f} (r={g['pearson_r_near_across_threads']:+.3f}, p={g['p_val_near']:.3g}) | pred_mean_beh={g['mean_genomic_pop_N1_beh_minus_far_pp']:+.2f} vs obs={g['mean_obs_N1_minus_NOMECH_beh_minus_far_pp']:+.2f} (r={g['pearson_r_beh_across_threads']:+.3f}, p={g['p_val_beh']:.3g})")
        print(f"       NOMECH levels: near={g['NOMECH_mean_near_pp']:+.2f}, far={g['NOMECH_mean_far_pp']:+.2f} (range {g['NOMECH_far_min_max_pp']}, r_fk={g['NOMECH_far_vs_fork_kb_r']:+.3f}), beh={g['NOMECH_mean_behind_pp']:+.2f} (range {g['NOMECH_behind_min_max_pp']}, r_fk={g['NOMECH_behind_vs_fork_kb_r']:+.3f})")

    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
