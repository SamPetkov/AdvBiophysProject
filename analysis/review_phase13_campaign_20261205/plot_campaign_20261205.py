"""Figures for the Phase 13 hypothesis campaign (our review, 5 Dec 2026). One figure per hypothesis.

Reads results/campaign_scores_20261205.json (or the PARTIAL file with --partial); writes results/figures/H*.png.
"""
from __future__ import annotations

import json
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
PARTIAL = "--partial" in sys.argv
SRC = HERE / "results" / ("campaign_scores_PARTIAL_DO_NOT_USE.json" if PARTIAL else "campaign_scores_20261205.json")
FIG = HERE / "results" / ("figures_PARTIAL" if PARTIAL else "figures")
D = json.loads(SRC.read_text())
REGS = ["soft22_w00", "soft22_w02", "soft22_w04", "soft22_w08", "hard_eps5", "hard_eps0p5", "hard_eps0p05"]
MODELS = ["B_hk_p1_z2", "B_hk_p2_z2", "B_smooth_k32_z2", "B_smooth_k26_z2", "B_hk_no38_z2"]
SHORT = {"B_hk_p1_z2": "B_hk p=1", "B_hk_p2_z2": "B_hk^2", "B_smooth_k32_z2": "smooth κ32", "B_smooth_k26_z2": "smooth κ26",
         "B_hk_no38_z2": "B_hk no38", "B_hk_p1p5": "p=1.5", "B_hk_p2p5": "p=2.5", "B_hk_p3p0": "p=3", "B_hk_p2p0_no38": "B_hk^2 no38"}
COL = dict(zip(MODELS, ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#8c564b"]))
TAG = " (PARTIAL — code test only)" if PARTIAL else ""


def mean_ci(v):
    v = np.asarray(v, float)
    from scipy import stats
    se = v.std(ddof=1) / np.sqrt(len(v))
    return v.mean(), stats.t.ppf(0.975, len(v) - 1) * se


def vals(src, reg, m, k):
    return np.array([s[k] for s in D["per_run_scores"][src][reg][m]])


def h1():
    cols = [("mean_zR_minus_zL", "z_R − z_L (lu)"), ("p_right_pct", "p_R (%)"), ("mean_R_arm_110_125", "R_arm 110–125 (lu)")]
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.6))
    tests = {t["column"]: t for t in D["H1"]["all_runs"]}
    for ax, (c, lab) in zip(axs, cols):
        for x, m in enumerate(("B_hk_p1_z2", "B_hk_p2_z2")):
            v = np.array(D["run_means"][m][c])
            jit = np.linspace(-0.12, 0.12, len(v))
            ax.scatter(x + jit[:1], v[:1], marker="*", s=80, color="k", zorder=3, label="Gemini original" if x == 0 else None)
            ax.scatter(x + jit[1:4], v[1:4], marker="s", s=22, color="0.5", zorder=3, label="28 Nov reseeds" if x == 0 else None)
            ax.scatter(x + jit[4:], v[4:], s=18, color=COL[m], alpha=0.8, zorder=3, label="campaign" if x == 0 else None)
            mu, hw = mean_ci(v)
            ax.errorbar(x + 0.3, mu, yerr=hw, fmt="o", color="k", capsize=4)
        t = tests[c]
        ax.set_title(f"{lab}\nΔ = {t['diff']:.3g} [{t['ci'][0]:.3g}, {t['ci'][1]:.3g}], p_Holm = {t['p_holm']:.2g}", fontsize=9)
        ax.set_xticks([0, 1], [SHORT["B_hk_p1_z2"], SHORT["B_hk_p2_z2"]])
    axs[0].legend(fontsize=7, loc="best")
    fig.suptitle(f"H1: run means (one point per run, 16 replicas each); mean ± 95% CI{TAG}", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "H1_localization_run_means.png", dpi=150)
    plt.close(fig)


def h2():
    cols = ["mean_zR_minus_zL", "p_right_pct", "mean_R_arm_110_125"]
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
    from scipy import stats
    for ax, c in zip(axs, cols):
        e = D["H2"]["new_runs"][c]
        names = list(e["per_set"])
        F = [e["per_set"][n]["F"] for n in names]
        ax.bar(range(len(names)), F, color="0.6")
        crit = [stats.f.ppf(0.99, *e["per_set"][n]["df"]) for n in names]
        ax.scatter(range(len(names)), crit, marker="_", s=200, color="r", label="F₀.₉₉ per set")
        ax.axhline(1.0, color="k", lw=0.8)
        ax.set_xticks(range(len(names)), [SHORT.get(n, n) for n in names], rotation=60, ha="right", fontsize=7)
        ax.set_title(f"{c}\npooled F({e['df'][0]},{e['df'][1]}) = {e['F']:.2f}, p_Holm = {e['p_holm']:.2g}", fontsize=9)
    axs[0].set_ylabel("between-run / within-run variance (F)")
    axs[0].legend(fontsize=7)
    fig.suptitle(f"H2: between-run variance, new runs only{TAG}", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "H2_between_run_F.png", dpi=150)
    plt.close(fig)


def h3():
    reg = "soft22_w04"
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.9))
    ax = axs[0]
    dose = [(1.0, "B_hk_p1_z2"), (1.5, "B_hk_p1p5"), (2.0, "B_hk_p2_z2"), (2.5, "B_hk_p2p5"), (3.0, "B_hk_p3p0")]
    for p, m in dose:
        v = vals("vs_static_p1", reg, m, "cliff_drop")
        ax.scatter(np.full(len(v), p) + np.linspace(-0.06, 0.06, len(v)), v, s=12, color="0.5")
        mu, hw = mean_ci(v)
        ax.errorbar(p, mu, yerr=hw, fmt="o", color="k", capsize=4)
    for m, c in (("B_hk_no38_z2", "#8c564b"), ("B_hk_p2p0_no38", "#e377c2"), ("B_smooth_k26_z2", "#9467bd")):
        mu, hw = mean_ci(vals("vs_static_p1", reg, m, "cliff_drop"))
        ax.axhspan(mu - hw, mu + hw, color=c, alpha=0.25, label=SHORT[m])
    ax.set_xlabel("power p in B_hk^p (κ26, total mass fixed)")
    ax.set_ylabel(f"cliff drop ({reg}, vs static p=1)")
    ax.legend(fontsize=7)
    ax.set_title("(a) dose series; bands = mean ± 95% CI", fontsize=9)
    ax = axs[2]
    for e in D["H3"]["descriptive_drop_vs_bin38_share"][reg]:
        mu, hw = mean_ci(vals("vs_static_p1", reg, e["model"], "cliff_drop"))
        ax.errorbar(e["bin38_share"], mu, yerr=hw, fmt="o", capsize=3)
        ax.annotate(SHORT[e["model"]], (e["bin38_share"], mu), fontsize=7, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel("bin-38 share of the total barrier")
    ax.set_title("(c) drop vs bin-38 share, all κ26 models", fontsize=9)
    ax = axs[1]
    kof = D["H3"]["b_knockout_fraction"]
    x = np.arange(len(kof))
    ax.errorbar(x, [k["f"] for k in kof], yerr=[[k["f"] - k["ci"][0] for k in kof], [k["ci"][1] - k["f"] for k in kof]], fmt="o", capsize=4)
    ax.axhline(0.5, color="r", lw=0.8, ls="--")
    ax.axhline(1.0, color="k", lw=0.6)
    ax.axhline(0.0, color="k", lw=0.6)
    ax.set_xticks(x, [k["regulariser"] for k in kof], rotation=45, ha="right", fontsize=7)
    ax.set_title("(b) knockout fraction f, 95% bootstrap CI", fontsize=9)
    fig.suptitle(f"H3: cliff drop. Verdicts (a) {D['H3']['a_verdict']}, (b) {D['H3']['b_verdict']}, (c) {D['H3']['c_verdict']}"
                 f" → {D['H3']['verdict']}{TAG}", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "H3_cliff_drop.png", dpi=150)
    plt.close(fig)


def h4():
    reg = "soft22_w04"
    mets = ["grid81_rms", "shift10_rms", "quad4_rms", "sec7_rms", "armRL7_rms", "cliff_6zone_rms"]
    fig, axs = plt.subplots(1, 6, figsize=(17, 3.3))
    for ax, k in zip(axs, mets):
        for m in MODELS:
            e = D["H4"]["cells"][reg][m][k]
            ns = np.array(sorted(int(n) for n in e["mean_rms_by_n"]))
            y = np.array([e["mean_rms2_by_n"][str(n)] for n in ns])
            ax.plot(1 / ns, y, "o", color=COL[m], ms=4, label=SHORT[m])
            xx = np.linspace(0, 1, 20)
            ax.plot(xx, e["a"] + e["c"] * xx, "-", color=COL[m], lw=0.8)
        ax.set_xlabel("1/n (runs pooled)")
        ax.set_title(k, fontsize=9)
    axs[0].set_ylabel(f"mean RMS² over subsets ({reg})")
    axs[0].legend(fontsize=6)
    fig.suptitle(f"H4: score of maps pooled over n runs; lines = fit RMS² = a + c/n. c resolved > 0 in "
                 f"{D['H4']['n_c_resolved_pos']}/{D['H4']['n_cells']} cells; best-model changes: {len(D['H4']['best_model_changes'])}{TAG}", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "H4_pooled_maps_vs_n.png", dpi=150)
    plt.close(fig)


def per_reg_plot(metric: str, title: str, fname: str):
    fig, ax = plt.subplots(figsize=(9, 3.8))
    w = 0.15
    for j, m in enumerate(MODELS):
        mus, hws = zip(*[mean_ci(vals("own_denominator", r, m, metric)) for r in REGS])
        ax.errorbar(np.arange(len(REGS)) + (j - 2) * w, mus, yerr=hws, fmt="o", ms=4, capsize=2, color=COL[m], label=SHORT[m])
    ax.set_xticks(range(len(REGS)), REGS, fontsize=8)
    ax.set_ylabel(f"{metric} (mean ± 95% CI over runs)")
    ax.legend(fontsize=7, ncol=5)
    ax.set_title(title + TAG, fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / fname, dpi=150)
    plt.close(fig)


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    h1()
    h2()
    h3()
    h4()
    per_reg_plot("grid81_rms", f"H5: 81-block RMS (lower is better). Verdict: {D['H5']['verdict']}", "H5_grid81.png")
    per_reg_plot("sec7_rms", f"H6: SEC7 RMS. B_hk^2 worse than both smooth models in "
                 f"{D['H6']['n_resolved_positive']}/{D['H6']['n_cells']} cells → {D['H6']['verdict']}", "H6_sec7.png")
    print(f"wrote figures to {FIG}")


if __name__ == "__main__":
    main()
