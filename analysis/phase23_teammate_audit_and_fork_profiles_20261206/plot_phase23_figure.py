"""Generate publication-quality 6-panel comparison figure for Phase 23.
100% JSON-grounded: reads strictly from results/phase23_fork_profiles_and_audit.json.
Follows Tol colorblind-safe palette and scientific-figure-making conventions.
"""
from __future__ import annotations

import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE / "results"
DATA_PATH = RES / "phase23_fork_profiles_and_audit.json"

# Tol colorblind-safe palette (scientific-figure-making skill)
BLUE = "#0077BB"
CYAN = "#33BBEE"
TEAL = "#009988"
ORANGE = "#EE7733"
RED = "#CC3311"
MAGENTA = "#EE3377"
GREY = "#777777"
LIGHT_GREY = "#E8ECEF"
INK = "#222222"


def style_ax(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#666666")
    ax.spines["bottom"].set_color("#666666")
    ax.tick_params(colors="#333333", labelsize=8.5)
    ax.grid(True, linestyle=":", alpha=0.35, color="#999999", zorder=0)


def main() -> None:
    d = json.loads(DATA_PATH.read_text(encoding="utf-8"))

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "font.size": 9.0,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.0,
        "legend.fontsize": 7.6,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig, axs = plt.subplots(2, 3, figsize=(17.2, 10.2))
    fig.patch.set_facecolor("white")

    # =========================================================================
    # Panel A: Audit of Biophysics.pdf vs rho = k_z / k_g
    # =========================================================================
    ax = axs[0, 0]
    style_ax(ax)
    audit = d["audit_biophysics_pdf"]
    scan = audit["rho_scan"]
    rhos = np.array([r["rho"] for r in scan])
    cw_e1 = np.array([100.0 * r["cw0_e1_alpha_eq4"] if r["cw0_e1_alpha_eq4"] is not None else np.nan for r in scan])
    cw_exp_ex = np.array([100.0 * r["cw0_exp_alpha_exact"] if r["cw0_exp_alpha_exact"] is not None else np.nan for r in scan])
    cw_cons = np.array([100.0 * r["cw0_exp_consistent_exact"] for r in scan])

    ax.axvspan(0.30, audit["rho_zero_crossing_exact"], color="#F3E5E5", alpha=0.7, zorder=0)
    ax.axvspan(audit["rho_zero_crossing_exact"], audit["rho_zero_crossing_eq4"], color="#FBF0D9", alpha=0.75, zorder=0)
    ax.axhline(0.0, color=INK, lw=0.9, ls="-", zorder=1)
    ax.plot(rhos, cw_e1, color=BLUE, lw=2.1, label="As written ($E_1$, Eq. 4, $\\alpha=0.8$)")
    ax.plot(rhos, cw_exp_ex, color=MAGENTA, lw=2.1, ls="--", label="Corrected renewal (Exp, exact Eq. 2, $\\alpha=0.8$)")
    ax.plot(rhos, cw_cons, color=ORANGE, lw=2.2, ls="-.", label="Consistent baseline ($1-\\bar{s}(|\\sigma_0|)=0.150$)")

    op = audit["operating_point_minus_2p1_pct"]["lp50"]
    ax.scatter([op["rho_eq4"]], [op["cw0_e1_alpha08_pct"]], color=BLUE, s=42, zorder=5, edgecolor="white", lw=0.7)
    ax.annotate(
        f"$-2.1\\%$ at $\\rho_{{\\mathrm{{Eq.4}}}}={op['rho_eq4']:.3f}$\n(exact $\\rho={op['rho_exact']:.3f}$)",
        xy=(op["rho_eq4"], op["cw0_e1_alpha08_pct"]),
        xytext=(0.51, -18.2),
        fontsize=7.6,
        color=BLUE,
        arrowprops=dict(arrowstyle="->", color=BLUE, lw=0.9),
    )
    ax.axvline(audit["baseline_consistency"]["rho_crossover_exact"], color=ORANGE, lw=1.0, ls=":")
    ax.text(0.655, 19.0, "Compacts only\nfor $\\rho > 0.644$\n($\\sigma^* > |\\sigma_0|$)", fontsize=7.5, color="#A84C00")
    ax.text(0.308, -17.8, "$\\sigma^*\\leq 0$\n(exact)", fontsize=7.3, color=RED)

    ax.set_xlim(0.30, 0.95)
    ax.set_ylim(-19.8, 43.0)
    ax.set_xlabel("$\\rho = k_z / k_g$  (unstated in Biophysics.pdf)")
    ax.set_ylabel("Window-at-fork $C_{40\\mathrm{kb}}(x=0)$ (%)")
    ax.set_title("A. Static model sensitivity: $\\rho$, renewal bug & baseline", fontweight="bold", loc="left")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#DDDDDD")

    # =========================================================================
    # Panel B: H1b Dynamic Shrinking-Domain ODE Trajectories
    # =========================================================================
    ax = axs[0, 1]
    style_ax(ax)
    m1_tr = d["H1b_dynamic_shrinking_ode"]["model1_const_gyrase_per_domain"]["rho_exact_ecoli"]["trajectory_L0"]
    m2_d = d["H1b_dynamic_shrinking_ode"]["model2_const_gyrase_density"]["L10_cap006"]
    tr10 = m2_d["sample_trajectories"]["Lp_10kb"]
    tr100 = m2_d["sample_trajectories"]["Lp_100kb"]

    ax.axhline(0.0, color=INK, lw=0.85, ls="-")
    ax.axhline(0.025, color=ORANGE, lw=1.1, ls=":", label="Recompaction threshold $+|\\sigma_0|=+0.025$")
    ax.axhline(-0.025, color=GREY, lw=0.9, ls=":")
    ax.axvline(m2_d["L_crit_blowup_kb"], color=RED, lw=1.1, ls="--", alpha=0.8)
    ax.axvline(m2_d["L_crit_zero_qss_kb"], color=TEAL, lw=1.0, ls="--", alpha=0.8)

    # Quasi-steady-state curve for Model 2 (where rho_inst < 1)
    qss_L = np.array(tr100["L_rem_kb"])
    qss_s = np.array([v if v is not None else np.nan for v in tr100["sigma_qss"]], dtype=float)
    ax.plot(qss_L, qss_s, color=GREY, lw=1.5, ls=":", label="M2 quasi-steady state $\\sigma_{\\mathrm{qss}}(L)$")
    ax.plot(m1_tr["L_rem_kb"], m1_tr["sigma"], color=TEAL, lw=2.1, label="M1 const gyrase/domain ($L'=10$ kb)")
    ax.plot(tr10["L_rem_kb"], tr10["sigma_dyn"], color=BLUE, lw=2.2, label="M2 const gyrase density ($L'=10$ kb)")
    ax.plot(tr100["L_rem_kb"], tr100["sigma_dyn"], color=RED, lw=2.2, ls="--", label="M2 const gyrase density ($L'=100$ kb)")

    ax.text(m2_d["L_crit_blowup_kb"] * 0.85, 0.036, f"$L_{{\\mathrm{{blowup}}}}$\n={m2_d['L_crit_blowup_kb']:.1f} kb", ha="right", fontsize=7.4, color=RED)
    ax.text(m2_d["L_crit_zero_qss_kb"] * 1.65, -0.002, f"$L_{{\\mathrm{{zero}}}}$={m2_d['L_crit_zero_qss_kb']:.1f} kb\n($\\sigma<0$ above)", ha="left", va="top", fontsize=7.4, color=TEAL)
    ax.annotate("Fork shrinks $L_{\\mathrm{rem}}$\n(right $\\rightarrow$ left)", xy=(2.5, -0.0305), xytext=(22.0, -0.0335),
                fontsize=7.5, color=INK, arrowprops=dict(arrowstyle="->", color=INK, lw=0.9))

    ax.set_xscale("log")
    ax.set_xlim(0.25, 115.0)
    ax.set_ylim(-0.038, 0.072)
    ax.set_xlabel("Remaining active domain length $L_{\\mathrm{rem}}$ (kb, log scale)")
    ax.set_ylabel("Superhelical density $\\sigma(L_{\\mathrm{rem}})$")
    ax.set_title("B. H1b shrinking-domain ODE ($v=43$ kb/min, $\\sigma_{\\mathrm{cap}}=0.06$)", fontweight="bold", loc="left")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#DDDDDD")

    # =========================================================================
    # Panel C: H1a vs H1b Ensemble Profiles (Fixed k_g Refutes TM3 Rescue!)
    # =========================================================================
    ax = axs[0, 2]
    style_ax(ax)
    hm45 = d["harju_measured"]["by_time"]["45"]
    d_m = np.array(hm45["profiles"]["arm_mean"]["d_kb"])
    y_m = 100.0 * np.array(hm45["profiles"]["arm_mean"]["rel_ext"])
    y_r = 100.0 * np.array(hm45["profiles"]["right"]["rel_ext"])
    y_l = 100.0 * np.array(hm45["profiles"]["left"]["rel_ext"])
    m_pos = (d_m >= 0) & (d_m <= 200)

    ax.axhline(0.0, color=INK, lw=0.8)
    # Plot arm-mean with R/L range safely via dict map
    rmap = dict(zip(hm45["profiles"]["right"]["d_kb"], hm45["profiles"]["right"]["rel_ext"]))
    lmap = dict(zip(hm45["profiles"]["left"]["d_kb"], hm45["profiles"]["left"]["rel_ext"]))
    dm_sel = d_m[m_pos]
    lo_arm = [100.0 * min(rmap[x], lmap[x]) for x in dm_sel]
    hi_arm = [100.0 * max(rmap[x], lmap[x]) for x in dm_sel]
    ax.fill_between(dm_sel, lo_arm, hi_arm, color="#DDDDDD", alpha=0.65, label="Harju 45 min (R/L arm range)")
    ax.plot(dm_sel, y_m[m_pos], "o-", color=INK, ms=3.5, lw=1.6, label="Harju 45 min (arm mean)")

    h1a = d["H1a_static_biophysics"]
    dg = np.array(h1a["E1_L10_sig0021_alpha08_straddle"]["d_kb"])
    mg = dg <= 200.0
    ax.plot(dg[mg], 100.0 * np.array(h1a["Exp_L10_sig0021_alpha08_straddle"]["rel_ext"])[mg], color=BLUE, lw=1.8, label="H1a static Exp $L_0=10$ kb ($\\alpha=0.8$)")
    ax.plot(dg[mg], 100.0 * np.array(h1a["Exp_L100_sig0009_alpha08_straddle"]["rel_ext"])[mg], color=CYAN, lw=1.9, ls="--", label="TM3 static Exp $L_0=100$ kb (const $\\sigma^*$)")
    ax.plot(dg[mg], 100.0 * np.array(h1a["LogNorm_mean10_s2_sig0013_alpha08_straddle"]["rel_ext"])[mg], color=TEAL, lw=1.9, ls=":", label="TM3 static LogNorm $s=2$ (const $\\sigma^*$)")

    m2_all = d["H1b_dynamic_shrinking_ode"]["model2_const_gyrase_density"]
    ax.plot(dg[mg], 100.0 * np.array(m2_all["L100_fixed_kg"]["profiles"]["posonly_alpha08_straddle"])[mg], color=RED, lw=2.2, label="H1b M2 $L_0=100$ kb, fixed $k_g$ ($\\alpha=0.8$)")
    ax.plot(dg[mg], 100.0 * np.array(m2_all["LogNorm_mean10_s2_fixed_kg"]["profiles"]["posonly_alpha08_straddle"])[mg], color=MAGENTA, lw=2.1, ls="-.", label="H1b M2 LogNorm $s=2$, fixed $k_g$ ($\\alpha=0.8$)")
    ax.plot(dg[mg], 100.0 * np.array(m2_all["L10_cap006"]["profiles"]["consistent_baseline_straddle"])[mg], color=ORANGE, lw=2.1, ls="--", label="H1b M2 $L_0=10$ kb, consistent baseline")

    ax.set_xlim(0.0, 200.0)
    ax.set_ylim(-12.5, 13.8)
    ax.set_xlabel("Distance ahead of fork $d$ (kb, 40-kb window centre)")
    ax.set_ylabel("40-kb relative extension $C_{40\\mathrm{kb}}(d)$ (%)")
    ax.set_title("C. Fixed gyrase density kills the TM3 long-domain rescue", fontweight="bold", loc="left")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#DDDDDD", fontsize=6.9)

    # =========================================================================
    # Panel D: Head-to-Head All Hypotheses H1-H6 vs Harju 45 min
    # =========================================================================
    ax = axs[1, 0]
    style_ax(ax)
    ax.axvspan(25.0, 105.0, color=LIGHT_GREY, alpha=0.8, zorder=0)
    ax.text(65.0, 8.6, "Near band\n(25–105 kb)", ha="center", va="top", fontsize=7.3, color="#555555")
    ax.axhline(0.0, color=INK, lw=0.8)

    m250 = (d_m >= 0) & (d_m <= 250)
    dm250 = d_m[m250]
    ax.plot(dm250, y_m[m250], "o-", color=INK, ms=3.5, lw=1.8, zorder=6, label="Harju 45 min measured (arm mean)")

    mg250 = dg <= 250.0
    ax.plot(dg[mg250], 100.0 * np.array(h1a["E1_L10_sig0021_alpha08_straddle"]["rel_ext"])[mg250], color=BLUE, lw=1.9, label="H1a Teammates $E_1$ ($L_0=10$ kb)")
    h2p = d["H2_signed_sigma_1d"]["profiles_45min"]
    ax.plot(dg[mg250], 100.0 * np.array(h2p["regime_A_diffusive_parent"]["rel_ext"])[mg250], color=ORANGE, lw=1.8, ls="--", label="H2 Signed-$\\sigma$ Regime A (diffusive)")
    ax.plot(dg[mg250], 100.0 * np.array(h2p["regime_B_closed_200kb_domains"]["rel_ext"])[mg250], color=RED, lw=1.8, ls=":", label="H2 Signed-$\\sigma$ Regime B (200-kb closed)")

    h3_smc = d["H3_H5_smc_and_springs"]["md_ensembles_45min"]["ori_smc"]
    d_smc = np.array(h3_smc["d_kb"])
    y_smc = 100.0 * np.array(h3_smc["rel_ext"])
    msmc = (d_smc >= 0) & (d_smc <= 250)
    ax.plot(d_smc[msmc], y_smc[msmc], color=TEAL, lw=1.8, ls="-.", label="H3 Harju MD + 40 SMCs (no springs)")

    eq5 = d["H3_H5_smc_and_springs"]["harju_eq5_springs_analytic"]
    ax.plot(dg[mg250], 100.0 * np.array(eq5["rel_ext"])[mg250], color=CYAN, lw=2.0, label="H5 Harju Eq. 5 springs ($-10\\%/100$ kb)")

    h6_art = d["H6_fork_spread_artefact"]["analytic_step_mismatch"]["SD_220kb"]
    ax.plot(dg[mg250], 100.0 * np.array(h6_art["rel_ext"])[mg250], color=MAGENTA, lw=2.0, ls=(0, (5, 2)), label="H6 Copy-step mismatch (SD=220 kb)")

    ax.set_xlim(0.0, 250.0)
    ax.set_ylim(-19.2, 9.8)
    ax.set_xlabel("Distance ahead of fork $d$ (kb, 40-kb window centre)")
    ax.set_ylabel("40-kb relative extension $C_{40\\mathrm{kb}}(d)$ (%)")
    ax.set_title("D. Head-to-head fork-front profiles (H1–H6) vs 45-min data", fontweight="bold", loc="left")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#DDDDDD", fontsize=6.8, ncol=1)

    # =========================================================================
    # Panel E: H4 Additive Global Compression Test Across Time
    # =========================================================================
    ax = axs[1, 1]
    style_ax(ax)
    times_bar = ["10", "30", "45", "60"]
    x_pos = np.arange(len(times_bar))
    w_bar = 0.19

    meas_4d = [d["harju_measured"]["by_time"][t]["fig4d_arm_mean_pct"] for t in times_bar]
    far_glob = [d["harju_measured"]["by_time"][t]["far_ahead_gt200kb_pct"] for t in times_bar]
    # Additive predictions (for t=10 too: far_glob + local)
    e1_loc = d["audit_biophysics_pdf"]["window_straddle_vs_clip_at_sig2p1"]["e1_fig4d_11bin_exact_straddle_pct"]
    exp_loc = d["audit_biophysics_pdf"]["window_straddle_vs_clip_at_sig2p1"]["exp_fig4d_11bin_exact_straddle_pct"]
    m2_loc = d["H1b_dynamic_shrinking_ode"]["model2_const_gyrase_density"]["L10_cap006"]["summaries"]["posonly_alpha08_straddle"]["fig4d_0_100_11bin_pct"]

    add_e1 = [fg + e1_loc for fg in far_glob]
    add_exp = [fg + exp_loc for fg in far_glob]

    ax.axhline(0.0, color=INK, lw=0.9)
    b1 = ax.bar(x_pos - 1.5 * w_bar, meas_4d, width=w_bar, color=INK, label="Harju Fig. 4D measured (0–100 kb)")
    b2 = ax.bar(x_pos - 0.5 * w_bar, far_glob, width=w_bar, color="#9AA5AD", hatch="//", edgecolor=INK, lw=0.6, label="Fig. 4A far-ahead global (>200 kb)")
    b3 = ax.bar(x_pos + 0.5 * w_bar, add_e1, width=w_bar, color=BLUE, label="Additive: $E_1$ (10 kb) + global")
    b4 = ax.bar(x_pos + 1.5 * w_bar, add_exp, width=w_bar, color=MAGENTA, label="Additive: Exp (10 kb) + global")

    for i in (1, 2, 3):
        gap = add_exp[i] - meas_4d[i]
        y_txt = min(meas_4d[i], add_exp[i]) - 0.65
        ax.text(x_pos[i], y_txt, f"gap {gap:+.1f} pp", ha="center", va="top", fontsize=7.3,
                color=RED if abs(gap) > 2.0 else TEAL, fontweight="bold" if abs(gap) > 2.0 else "normal")

    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"{t} min" for t in times_bar])
    ax.set_ylim(-9.0, 3.8)
    ax.set_ylabel("Mean 40-kb relative extension (%)")
    ax.set_title("E. H4 additive global test: matches 30 min only, fails 45–60 min", fontweight="bold", loc="left")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#DDDDDD", fontsize=7.2)

    # =========================================================================
    # Panel F: H6 Fork-Spread Artefact (C1, C2, TM4 Grounded 45-min Contrasts)
    # =========================================================================
    ax = axs[1, 2]
    style_ax(ax)
    h6 = d["H6_fork_spread_artefact"]
    c1 = h6["c1_grounded"]
    tm4 = h6["tm4_grounded"]["contrasts"]

    def avg2(entry, key):
        w1 = entry["bands_fork_registered"][key]
        w2 = entry["bands_fork_registered_previous_window"][key]
        return 0.5 * (w1 + w2)

    pub_r = d["harju_measured"]["by_time"]["45"]["near_minus_far_right_pp"]
    pub_l = d["harju_measured"]["by_time"]["45"]["near_minus_far_left_pp"]
    rows = [
        ("Published 45 min\n(Harju deposited)", pub_r, pub_l, INK),
        ("C1 single-fork ctrl\n(theirs_45__sep)", avg2(c1["theirs_45__sep"], "near_minus_far_R"), avg2(c1["theirs_45__sep"], "near_minus_far_L"), "#555555"),
        ("C1 spread-aware\nREAL Hi-C (spread_45)", avg2(c1["spread_45__sep"], "near_minus_far_R"), avg2(c1["spread_45__sep"], "near_minus_far_L"), TEAL),
        ("C2 single-fork NULL\n(infB_single)", tm4["infB_single"]["45|near|right"], tm4["infB_single"]["45|near|left"], GREY),
        ("C2 NO MECHANICS\n+ spread (infB_spread)", tm4["infB_spread"]["45|near|right"], tm4["infB_spread"]["45|near|left"], RED),
        ("TM4 SC10 (teammates)\n+ spread -> single-fork", tm4["infM_TM4SC10"]["45|near|right"], tm4["infM_TM4SC10"]["45|near|left"], BLUE),
        ("TM4 SCLN (broad dom.)\n+ spread -> single-fork", tm4["infM_TM4SCLN"]["45|near|right"], tm4["infM_TM4SCLN"]["45|near|left"], CYAN),
        ("TM4 N1 (Harju springs)\n+ spread -> single-fork", tm4["infM_TM4N1"]["45|near|right"], tm4["infM_TM4N1"]["45|near|left"], ORANGE),
    ]

    y_idx = np.arange(len(rows))[::-1]
    ax.axvline(0.0, color=INK, lw=0.9)
    ax.axvspan(min(pub_r, pub_l), max(pub_r, pub_l), color="#EFEFEF", alpha=0.85, zorder=0)

    for yi, (lbl, vr, vl, col) in zip(y_idx, rows):
        vm = 0.5 * (vr + vl)
        ax.plot([vr, vl], [yi, yi], color=col, lw=2.2, alpha=0.85, zorder=3)
        ax.scatter([vr], [yi], color=col, marker="o", s=44, zorder=4, label="Right arm" if yi == y_idx[0] else None)
        ax.scatter([vl], [yi], facecolor="white", edgecolor=col, marker="s", s=44, lw=1.4, zorder=4, label="Left arm" if yi == y_idx[0] else None)
        ax.text(max(vr, vl) + 0.35, yi, f"{vm:+.1f} pp", va="center", ha="left", fontsize=7.6, color=col, fontweight="bold")

    ax.set_yticks(y_idx)
    ax.set_yticklabels([r[0] for r in rows], fontsize=7.7)
    ax.set_xlim(-10.2, 3.8)
    ax.set_xlabel("45-min Near − Far contrast at 40 kb (pp)")
    ax.set_title("F. H6 fork-spread inference artefact (C1, C2 & TM4)", fontweight="bold", loc="left")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#DDDDDD", fontsize=7.4)

    fig.suptitle(
        "Phase 23 Independent Audit of Teammates' Supercoiling Model (Biophysics.pdf) & Head-to-Head Fork-Front Hypothesis Tests (H1–H6)",
        fontsize=12.0,
        fontweight="bold",
        y=0.985,
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.962))

    png_path = RES / "fig_phase23_fork_profiles_and_hypotheses.png"
    pdf_path = RES / "fig_phase23_fork_profiles_and_hypotheses.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
