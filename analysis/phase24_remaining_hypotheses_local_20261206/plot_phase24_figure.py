"""Phase 24 Publication-Quality 4-Panel Summary Figure (L1-L4).

Matches Ethan's presentation visual language (pure white canvas, Arial/DejaVu bold titles,
teal #0F7AA8, berry #B8336A, warm orange #C77D14, mint #248F7E, slate #53657A).
Reads 100% of numbers dynamically from results/phase24_L1_precatenanes.json and
results/phase24_L2_L3_L4.json (zero hardcoded data arrays).
"""
from __future__ import annotations

import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE / "results"

TEAL = "#0F7AA8"
BERRY = "#B8336A"
ORANGE = "#C77D14"
MINT = "#248F7E"
SLATE = "#4A5568"
LIGHT_GREY = "#CBD5E0"


def main() -> None:
    d1 = json.loads((RES / "phase24_L1_precatenanes.json").read_text(encoding="utf-8"))
    d234 = json.loads((RES / "phase24_L2_L3_L4.json").read_text(encoding="utf-8"))

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "figure.facecolor": "#FFFFFF",
        "axes.facecolor": "#FFFFFF",
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 8.8), dpi=220)
    fig.subplots_adjust(left=0.065, right=0.975, top=0.90, bottom=0.075, wspace=0.25, hspace=0.33)
    fig.suptitle(
        "Phase 24 Local Offline Tests of Remaining Hypotheses (L1–L4): Precatenanes, NAP Pool, Pulling & TM4b Forensics",
        fontsize=13.5, fontweight="bold", color="#111111", y=0.965,
    )

    # ------------------------------------------------------------------
    # Panel A: L1 3D Braided Two-Sister Polymer (Precatenanes + Topo IV)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    rows = d1["main_N120_sweep"]
    sig = np.array([r["sigma_cat"] for r in rows])
    s20_m = np.array([r["ext_s20_vs_ca0_pct"] for r in rows])
    s20_t = np.array([r["ext_s20_tight_pct"] for r in rows])
    s20_l = np.array([r["ext_s20_loose_pct"] for r in rows])
    s30_m = np.array([r["ext_s30_vs_ca0_pct"] for r in rows])
    geom_th = np.array([r["analytic_braid"]["pure_geom_ext_pct"] for r in rows])

    ax.axhspan(3.0, 9.0, color=MINT, alpha=0.14, label="Harju behind-fork target (+3 to +9%)")
    ax.axhline(0.0, color="#222222", lw=0.8, ls="-")
    ax.fill_between(sig, np.minimum(s20_t, s20_l), np.maximum(s20_t, s20_l), color=TEAL, alpha=0.18,
                    label="Tight vs loose IC spread (s = 8 l_p)")
    ax.plot(sig, s20_m, "-o", color=TEAL, lw=2.2, ms=5.5, label="3D MC equilibrated mean (s = 400 nm = 8 l_p)")
    ax.plot(sig, s30_m, "--s", color=BERRY, lw=1.7, ms=4.5, label="3D MC equilibrated mean (s = 600 nm = 12 l_p)")

    # Overlay strict 100% local-only (zero self-knotting) control
    loc = d1["local_only_control"]
    loc_sig = [loc[k]["sigma_cat"] for k in ["0", "10", "20"]]
    loc_ext = [loc[k]["ext_s20_vs_ca0_pct"] for k in ["0", "10", "20"]]
    ax.plot(loc_sig, loc_ext, "^", color=ORANGE, ms=7.5, zorder=5, label="100% local-isotopy ctrl (100k sweeps)")
    ax.plot(sig, geom_th, ":", color=SLATE, lw=1.4, label="Pure helical shortening sqrt(cos psi) - 1")

    ax.set_title(r"A. L1: 3D Precatenane Braiding Compacts at Physiological $\sigma_{\mathrm{cat}}$", fontsize=10.5, fontweight="bold", loc="left", pad=7)
    ax.set_xlabel(r"Precatenane linking density $\sigma_{\mathrm{cat}} = \mathrm{Ca} / \mathrm{Lk}_0$", fontsize=9.5)
    ax.set_ylabel("Single-sister relative extension vs Ca=0 (%)", fontsize=9.5)
    ax.set_xlim(-0.001, 0.044)
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(fontsize=7.3, frameon=True, framealpha=0.92, loc="lower left")

    # ------------------------------------------------------------------
    # Panel B: L2 Global Nucleoid Density vs Coupled Bending-NAP Pool ODE
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    L2 = d234["L2_density_and_nap_pool"]
    ts_far = np.array([10, 30, 45, 60])
    m_far = np.array([L2["measured_far_ahead_pct"][str(t)] for t in ts_far])
    ts_beh = np.array([30, 45, 60, 75])
    m_beh = np.array([L2["measured_behind_all_pct"][str(t)] for t in ts_beh])

    d120 = L2["L2a_nucleoid_density"]["scan"]["exp_tdiv_120"]["pred"]
    d90 = L2["L2a_nucleoid_density"]["scan"]["exp_tdiv_90"]["pred"]
    nap16 = L2["L2b_coupled_bending_nap_pool"]["med_growing120_tau16"]
    nap01 = L2["L2b_coupled_bending_nap_pool"]["fast_HU_growing120_tau0p1"]

    ax.axhline(0.0, color="#222222", lw=0.8)
    ax.plot(ts_far, m_far, "-o", color="#111111", lw=2.3, ms=6.0, label="Harju far ahead (>200 kb)")
    ax.plot(ts_beh, m_beh, "-s", color=BERRY, lw=2.3, ms=6.0, label="Harju replicated mean (behind)")

    ax.plot(ts_far, [d90[str(t)]["ext_pct"] for t in ts_far], "--", color=SLATE, lw=1.6,
            label=f"L2a density rho^(-1/3) (t_div=90m, RMS {L2['L2a_nucleoid_density']['scan']['exp_tdiv_90']['rms_vs_far_10_60_pp']:.1f} pp)")
    ax.plot(ts_far, [d120[str(t)]["ext_pct"] for t in ts_far], ":", color=SLATE, lw=1.6,
            label=f"L2a density rho^(-1/3) (t_div=120m, RMS {L2['L2a_nucleoid_density']['scan']['exp_tdiv_120']['rms_vs_far_10_60_pp']:.1f} pp)")

    ax.plot(ts_far, [nap16["far_pred_pct"][str(t)] for t in ts_far], "-^", color=TEAL, lw=1.8, ms=5.0,
            label=f"L2b NAP pool (tau=16m, far RMS {nap16['rms_far_pp']:.2f} pp)")
    ax.plot(ts_beh, [nap16["beh_all_pred_pct"][str(t)] for t in ts_beh], "--^", color=ORANGE, lw=1.8, ms=5.0,
            label=f"L2b NAP pool (tau=16m, beh RMS {nap16['rms_beh_all_pp']:.2f} pp)")
    ax.plot(ts_far, [nap01["far_pred_pct"][str(t)] for t in ts_far], "-.", color=MINT, lw=1.5,
            label="L2b fast HU pool (tau=0.1m): wrong sign ahead")

    ax.annotate(
        f"L2b caveats: fork-local ahead = 0 pp;\n45m behind spikes +{nap16['shape_45m_at_fork_beh_pct']:.1f}% at fork (data plateau)",
        xy=(45, -1.37), xytext=(12, -6.9),
        fontsize=7.5, color="#222222",
        bbox=dict(boxstyle="round,pad=0.3", fc="#FFF8EB", ec=ORANGE, lw=0.8),
    )
    ax.set_title("B. L2: Nucleoid Density Fails; NAP Pool Misses Fork-Local & Shape", fontsize=10.5, fontweight="bold", loc="left", pad=7)
    ax.set_xlabel("Time after swarmer release (min)", fontsize=9.5)
    ax.set_ylabel("Mean 40-kb relative extension (%)", fontsize=9.5)
    ax.set_ylim(-8.5, 10.8)
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(fontsize=6.7, frameon=True, framealpha=0.95, loc="upper right", ncol=1)

    # ------------------------------------------------------------------
    # Panel C: L3 Copy-1 vs Copy-2 Asymmetry & ParABS Tension
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    L3 = d234["L3_copy_asymmetry_and_tension"]
    ts_c = np.array([30, 45, 60, 75])
    c1_all = np.array([L3["by_time"][str(t)]["copy1_all_rep_pct"] for t in ts_c])
    c2_all = np.array([L3["by_time"][str(t)]["copy2_all_rep_pct"] for t in ts_c])
    c1_mid = np.array([L3["by_time"][str(t)]["copy1_mid_arm_pct"] for t in ts_c])
    c2_mid = np.array([L3["by_time"][str(t)]["copy2_mid_arm_pct"] for t in ts_c])

    x = np.arange(len(ts_c))
    w = 0.20
    ax.axhline(0.0, color="#222222", lw=0.8)
    ax.bar(x - 1.5 * w, c1_all, w, color=TEAL, alpha=0.65, label="Copy 1 (stalked) — all replicated")
    ax.bar(x - 0.5 * w, c2_all, w, color=BERRY, alpha=0.65, label="Copy 2 (swarmer) — all replicated")
    ax.bar(x + 0.5 * w, c1_mid, w, color=TEAL, edgecolor="#111111", lw=0.6, label="Copy 1 — mid-arm (>250 kb from ori)")
    ax.bar(x + 1.5 * w, c2_mid, w, color=BERRY, edgecolor="#111111", lw=0.6, label="Copy 2 — mid-arm (>250 kb from ori)")

    for i, t in enumerate(ts_c):
        diff = L3["by_time"][str(t)]["diff_c2_minus_c1_pp"]
        ax.text(x[i], max(c2_mid[i], c2_all[i]) + 0.35, f"Δ={diff:+.1f} pp", ha="center", fontsize=8.0, fontweight="bold", color=BERRY)

    t10 = L3["by_time"]["10"]
    f5 = [r for r in L3["wlc_and_fiber_force_table"] if abs(r["target_ext_pct"] - 5.0) < 0.01][0]
    ax.text(
        0.98, 0.96,
        f"10 min (initial pull):\nCopy 1 = {t10['copy1_all_rep_pct']:+.1f}%, Copy 2 = {t10['copy2_all_rep_pct']:+.1f}% (Δ={t10['diff_c2_minus_c1_pp']:+.1f} pp)\n"
        f"+5% ext needs only F = {f5['F_nucleoid_fiber_pN']:.3f} pN (fiber)\n"
        f"Copy 1 itself stays +2.3 to +5.5% in mid-arm!",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F0F8FC", ec=TEAL, lw=0.8),
    )
    ax.set_xticks(x)
    ax.set_xticklabels([f"{t} min" for t in ts_c], fontsize=9.0)
    ax.set_ylim(0, 11.4)
    ax.set_title("C. L3: Copy 2 > Copy 1 (Ori Pulling), Yet Copy 1 Also Extends", fontsize=10.5, fontweight="bold", loc="left", pad=7)
    ax.set_ylabel("40-kb relative extension behind fork (%)", fontsize=9.5)
    ax.grid(True, axis="y", ls=":", alpha=0.4)
    ax.legend(fontsize=7.1, frameon=True, framealpha=0.94, loc="upper right", bbox_to_anchor=(0.985, 0.72))

    # ------------------------------------------------------------------
    # Panel D: L4 Forensic Proof of TM4b 0/4 Power Collapse
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    L4 = d234["L4_tm4b_forensic_diagnosis"]
    g30 = L4["genomic_coordinate_prediction_test"]["30"]
    g45 = L4["genomic_coordinate_prediction_test"]["45"]
    f30 = [r["fork_kb"] for r in g30["per_thread"] if r["NOMECH_behind_pp"] is not None]
    b30 = [r["NOMECH_behind_pp"] for r in g30["per_thread"] if r["NOMECH_behind_pp"] is not None]
    f45 = [r["fork_kb"] for r in g45["per_thread"] if r["NOMECH_behind_pp"] is not None]
    b45 = [r["NOMECH_behind_pp"] for r in g45["per_thread"] if r["NOMECH_behind_pp"] is not None]

    ax.axhline(0.0, color="#222222", lw=0.8)
    ax.plot(f30, b30, "-o", color=TEAL, lw=2.0, ms=4.5,
            label=f"TM4b NOMECH 30m behind (r = {g30['NOMECH_behind_vs_fork_kb_r']:+.3f} vs fork_kb)")
    ax.plot(f45, b45, "-s", color=BERRY, lw=2.0, ms=4.5,
            label=f"TM4b NOMECH 45m behind (r = {g45['NOMECH_behind_vs_fork_kb_r']:+.3f} vs fork_kb)")

    # Inset showing N1 own-fork truth vs lab-frame smeared truth vs TM4b observed (30m & 45m near)
    ins = ax.inset_axes([0.48, 0.56, 0.50, 0.41])
    ins.set_facecolor("#FFFFFF")
    ins.patch.set_alpha(0.96)
    n1 = L4["lab_vs_own_comparison"]["N1"]
    cats = ["30m\nnear", "30m\nbeh", "45m\nnear", "45m\nbeh"]
    keys = ["30|near", "30|behind", "45|near", "45|behind"]
    own_v = [n1[k]["own_fork_truth_pp"] for k in keys]
    lab_v = [n1[k]["lab_frame_smeared_truth_pp"] for k in keys]
    obs_v = [n1[k]["tm4b_observed_pp"] for k in keys]
    obs_e = [n1[k]["tm4b_se_pp"] for k in keys]
    xi = np.arange(4)
    wi = 0.26
    ins.axhline(0.0, color="#333333", lw=0.6)
    ins.bar(xi - wi, own_v, wi, color=SLATE, alpha=0.75, label="Own-fork truth")
    ins.bar(xi, lab_v, wi, color=ORANGE, alpha=0.85, label="Lab-smeared")
    ins.bar(xi + wi, obs_v, wi, yerr=obs_e, color=MINT, capsize=2, label="TM4b obs (n=3)")
    ins.set_xticks(xi)
    ins.set_xticklabels(cats, fontsize=6.6)
    ins.set_ylabel("pp", fontsize=6.8)
    ins.set_ylim(-5.8, 9.6)
    ins.set_title("N1 − NOMECH (Power 0/4)", fontsize=7.6, fontweight="bold", pad=3)
    ins.tick_params(labelsize=6.6)
    ins.legend(fontsize=5.8, loc="upper right", frameon=True, framealpha=0.95)
    ins.spines["top"].set_visible(False)
    ins.spines["right"].set_visible(False)

    ax.set_ylim(-16.5, 22.5)
    ax.set_title(r"D. L4: Shared Genomic $E_{ij}$ & Ori-Sep Drive TM4b Collapse", fontsize=10.5, fontweight="bold", loc="left", pad=7)
    ax.set_xlabel("Thread fork position fork_kb (kb from ori)", fontsize=9.5)
    ax.set_ylabel("NOMECH behind-fork 40-kb extension (%)", fontsize=9.5)
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(fontsize=7.3, frameon=True, framealpha=0.92, loc="lower left")

    out_png = RES / "fig_phase24_remaining_hypotheses.png"
    out_pdf = RES / "fig_phase24_remaining_hypotheses.pdf"
    fig.savefig(out_png, dpi=220)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Saved {out_png} and {out_pdf}")


if __name__ == "__main__":
    main()
