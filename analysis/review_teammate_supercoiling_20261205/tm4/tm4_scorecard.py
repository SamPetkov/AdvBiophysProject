"""Mechanism scorecard (BRIEF.md S2): every TM4 candidate after the authors' single-fork inference, against the
same inference on the real Hi-C maps. Reads results/tm4_compare.json; writes results/tm4_scorecard.png / .pdf.
Our work, 6 Dec 2026.
"""
from __future__ import annotations

import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ROWS = [("infB_single", "no mechanics, single fork"),
        ("infB_spread", "no mechanics, fork spread"),
        ("infM_TM4GLOB", "global compaction only"),
        ("infM_TM4SC10", "supercoiling, 10-kb domains (teammates)"),
        ("infM_TM4SC100", "supercoiling, 100-kb domains"),
        ("infM_TM4SCLN", "supercoiling, broad domain sizes"),
        ("infM_TM4NAP16", "NAP eviction, 16-min reload"),
        ("infM_TM4PLAT", "+5 % on replicated DNA"),
        ("infM_TM4PULL", "+10 % on one sister"),
        ("infM_TM4SCLNNAP16", "broad supercoiling + NAP eviction"),
        ("infM_TM4SCLNPLATGLOB", "broad supercoiling + plateau + global"),
        ("infM_TM4N1", "authors' springs (positive control)")]
PANELS = [("near", 30, "ahead of fork, 30 min"), ("near", 45, "ahead of fork, 45 min"),
          ("behind", 30, "behind fork, 30 min"), ("behind", 45, "behind fork, 45 min")]
INK, MUTED, BAND, BLUE = "#1f2328", "#6b7280", "#e5e7eb", "#2f6fb0"


def main():
    d = json.loads((HERE / "results/tm4_compare.json").read_text(encoding="utf-8"))
    tol = d["tolerance_pp"]
    plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.spines.top": False,
                         "axes.spines.right": False, "axes.spines.left": False})
    fig, axes = plt.subplots(1, 4, figsize=(12.5, 5.2), sharey=True)
    y = list(range(len(ROWS)))[::-1]
    for ax, (c, t, title) in zip(axes, PANELS):
        real = [d["contrasts"]["inf_real"][f"{t}|{c}|{a}"] for a in ("right", "left")]
        ax.axvspan(min(real) - tol, max(real) + tol, color=BAND, lw=0)
        for r in real:
            ax.axvline(r, color=MUTED, lw=1)
        ax.axvline(0, color=MUTED, lw=0.6, ls=":")
        for yy, (run, _) in zip(y, ROWS):
            v = d["contrasts"][run]
            xr, xl = v[f"{t}|{c}|right"], v[f"{t}|{c}|left"]
            ax.plot([xr, xl], [yy, yy], color=BLUE, lw=1, zorder=2)
            ax.plot(xr, yy, "o", ms=6, color=BLUE, zorder=3)
            ax.plot(xl, yy, "o", ms=6, mfc="white", mec=BLUE, mew=1.5, zorder=3)
        ax.set_title(title, fontsize=9.5, color=INK, loc="left")
        ax.set_xlabel("band minus far band (pp)", color=MUTED)
        ax.tick_params(axis="y", length=0)
        ax.tick_params(axis="x", colors=MUTED)
        ax.grid(axis="y", color="#f0f0f0", lw=0.6)
        ax.set_axisbelow(True)
    labels = []
    for run, lab in ROWS:
        v = d["verdict"][run]
        labels.append(f"{lab}   [{v['n_within']}/{v['n']}]")
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(labels, color=INK)
    fig.suptitle("Candidate mechanisms after the authors' single-fork inference, 40-kb extension", x=0.01, ha="left",
                 fontsize=11.5, color=INK)
    fig.text(0.01, 0.005, f"Grey lines: the same inference on the real Hi-C maps (two arms); grey band: within {tol:.0f} pp of either "
             f"arm. Filled dot: right arm; open dot: left arm. [k/8]: contrasts within {tol:.0f} pp of the same arm (declared rule). "
             "Near band 25–105 kb ahead, behind band 40–300 kb behind, far band 195–305 kb ahead.",
             fontsize=7.5, color=MUTED, wrap=True)
    fig.tight_layout(rect=(0, 0.04, 1, 0.95))
    for ext in ("png", "pdf"):
        fig.savefig(HERE / f"results/tm4_scorecard.{ext}", dpi=200)
    print("wrote", HERE / "results/tm4_scorecard.png")


if __name__ == "__main__":
    main()
