"""V5: the fork-spread artefact and the final result, as a 24 s slide video for our slide 13. Our work, 6 Dec 2026.

Everything quantitative is read from files, nothing is typed in except the paper's -5.4 %:
  fork positions of the cells   tm4b/tm4b_manifest.json, the 30 per-thread forks used in the 30-min runs (x 2.5 kb)
  one-fork bars                 tm4/results/tm4_compare.json, infB_spread (no mechanics; single runs)
  spread-given bars             tm4b/results/tm4b_compare.json, NOMECH (3 runs, +/- SE)
  real minus reference          tm4b/results/tm4b_compare.json, REAL - NOMECH (3 runs each)
The cell cartoons are schematic (one arm, straight line); the fork positions and the copy-number curve are the measured ones.

Output: V5_fork_spread_result.mp4 (1440x810, 24 fps, H.264 yuv420p) and V5_poster.png (last frame). Needs ffmpeg on PATH.
"""
from __future__ import annotations

import json
import pathlib
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import animation  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
REV = HERE.parents[1] / "analysis/review_teammate_supercoiling_20261205"
TEAL, BERRY, ORANGE, INK, GREY, MUTED = "#0F7AA8", "#B8336A", "#C77D14", "#1F2328", "#A9B3B8", "#5B6470"
FPS, DUR, ARM = 24, 24.0, 1700.0
MINUS = "−"

MAN = json.loads((REV / "tm4b/tm4b_manifest.json").read_text())["runs"]["infS_NOMECH_30"]
FORKS = np.sort(np.array(MAN["fork_table"], float) * 2.5)            # kb from ori, 30 cells
ASSUMED = float(MAN["stage_lin_length"]) * 2.5                        # the authors' single fork, kb
C = json.loads((REV / "tm4b/results/tm4b_compare.json").read_text(encoding="utf-8"))
C4 = json.loads((REV / "tm4/results/tm4_compare.json").read_text(encoding="utf-8"))
KS = [f"{t}|near|{a}" for t in (30, 45) for a in ("right", "left")]
ONE = [C4["contrasts"]["infB_spread"][k] for k in KS]
AWARE = [C["contrasts"]["NOMECH"][k]["mean"] for k in KS]
AWARE_SE = [C["contrasts"]["NOMECH"][k]["se"] for k in KS]
DIFF = {b: [C["contrasts"]["REAL"][f"{t}|{b}|{a}"]["mean"] - C["contrasts"]["NOMECH"][f"{t}|{b}|{a}"]["mean"]
            for t in (30, 45) for a in ("right", "left")] for b in ("near", "behind")}
SHOWN = FORKS[np.linspace(0, len(FORKS) - 1, 14).round().astype(int)]  # 14 of the 30 cells are drawn
RNG = np.random.default_rng(3)
ORDER = RNG.permutation(len(SHOWN))
LABELS = ["30 min\nright", "30 min\nleft", "45 min\nright", "45 min\nleft"]


def ease(t, a, b):
    x = np.clip((t - a) / (b - a), 0, 1)
    return x * x * (3 - 2 * x)


def num(v, plus=False):
    return (f"{v:+.1f}" if plus else f"{v:.1f}").replace("-", MINUS)


def cell(ax, y, fork, alpha=1.0, lw=3.4):
    gap = 0.17
    ax.plot([0, fork], [y + gap] * 2, color=TEAL, lw=lw, alpha=alpha, solid_capstyle="round")
    ax.plot([0, fork], [y - gap] * 2, color=BERRY, lw=lw, alpha=alpha, solid_capstyle="round")
    ax.plot([fork, ARM], [y, y], color=GREY, lw=lw, alpha=alpha, solid_capstyle="round")
    ax.plot([fork], [y], "o", ms=8, color=INK, mec="white", mew=1.5, alpha=alpha, zorder=4)
    ax.plot([0], [y], "o", ms=9, color=ORANGE, alpha=alpha, zorder=4)


def clean(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(MUTED)
    ax.spines["bottom"].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=12)


CAPS = [(0.0, "Cells are not synchronised: each one has its fork at a different position."),
        (5.0, "The authors' inference assumes ONE fork for all cells."),
        (9.0, "Hi-C maps made with NO fork mechanics, analysed as one fork:"),
        (14.0, "Same maps, with the measured fork spread given to the inference:"),
        (18.5, "Real maps, fork spread modelled: nothing ahead of the fork beyond the reference.")]


def frame(fig, t):
    fig.clf()
    fig.patch.set_facecolor("white")
    cap = [c for s, c in CAPS if t >= s][-1]
    fig.text(0.04, 0.93, cap, fontsize=23, color=INK, ha="left", va="center", fontweight="bold")
    fig.text(0.04, 0.02, "Fork positions: the 30 forks of our 30-min runs (measured spread, SD about 220 kb). Bars: 40-kb distance, band ahead of "
             "the fork minus far band;" + chr(10) + "one-fork bars are single runs, the others 3 runs each. Cells are schematic. Paper: Harju, Messelink et al., bioRxiv 10.1101/2025.04.03.647011.",
             fontsize=10.5, color=MUTED, ha="left")

    # ---------------- cells ----------------
    left_w = 0.92 if t < 9.0 else 0.92 - 0.44 * ease(t, 9.0, 9.8)
    ax = fig.add_axes([0.07, 0.50, left_w - 0.03, 0.37])
    ax.set_xlim(-60, ARM + 40)
    ax.set_ylim(-1.2, len(SHOWN) - 0.2)
    ax.axis("off")
    grow = ease(t, 0.2, 3.2)                       # forks advance from ori to their measured positions
    n_vis = int(np.clip(np.floor(t / 0.12) + 1, 0, len(SHOWN)))
    for k in range(n_vis):
        i = ORDER[k]
        cell(ax, i, 40 + (SHOWN[i] - 40) * grow)
    ax.text(0, len(SHOWN) - 0.1, "ori", color=ORANGE, fontsize=14, ha="center", va="bottom")
    ax.text(ARM, len(SHOWN) - 0.1, "towards ter", color=MUTED, fontsize=14, ha="right", va="bottom")
    if t >= 5.0:
        a = ease(t, 5.0, 5.7)
        ax.axvline(ASSUMED, color=INK, ls="--", lw=2, alpha=a)
        ax.text(ASSUMED + 18, -1.0, "the one fork assumed", fontsize=14, color=INK, alpha=a, va="center",
                bbox=dict(fc="white", ec="none", pad=1.5))

    # ---------------- copy number ----------------
    if t >= 6.0:
        a = ease(t, 6.0, 6.8)
        axc = fig.add_axes([0.07, 0.14, left_w - 0.03, 0.28])
        x = np.linspace(0, ARM, 500)
        pop = 1 + (FORKS[None, :] > x[:, None]).mean(axis=1)
        single = np.where(x < ASSUMED, 2.0, 1.0)
        axc.plot(x, single, color=INK, ls="--", lw=2, alpha=a)
        axc.plot(x, pop, color=TEAL, lw=3, alpha=a)
        axc.fill_between(x, pop, single, where=x > ASSUMED, color=BERRY, alpha=0.28 * a, lw=0)
        axc.fill_between(x, pop, single, where=x < ASSUMED, color=TEAL, alpha=0.20 * a, lw=0)
        b = ease(t, 7.2, 7.9)
        axc.text(ASSUMED + 40, 1.62, "more DNA ahead\nthan assumed", color=BERRY, fontsize=13, alpha=b, fontweight="bold")
        axc.text(30, 1.18, "less DNA behind\nthan assumed", color=TEAL, fontsize=13, alpha=b, fontweight="bold")
        axc.text(ARM, 2.06, "assumed", color=INK, fontsize=12, ha="right", alpha=a)
        axc.text(ARM, 1.12, "measured population", color=TEAL, fontsize=12, ha="right", alpha=a)
        axc.set_xlim(-60, ARM + 40)
        axc.set_ylim(0.85, 2.2)
        axc.set_yticks([1, 2])
        axc.set_ylabel("DNA copies", fontsize=13, color=MUTED)
        axc.set_xlabel("position from ori (kb)", fontsize=13, color=MUTED)
        clean(axc)

    # ---------------- bars: no-mechanics maps ----------------
    if 9.0 <= t < 18.5:
        a = ease(t, 9.4, 10.0)
        axb = fig.add_axes([0.585, 0.16, 0.385, 0.68])
        x = np.arange(4)
        g1, g2 = ease(t, 10.0, 12.0), ease(t, 14.4, 16.2)
        axb.bar(x - 0.2, np.array(ONE) * g1, 0.38, color=BERRY, alpha=a)
        axb.bar(x + 0.2, np.array(AWARE) * g2, 0.38, color=TEAL, alpha=a)
        if g1 > 0.98:
            for xx, v in zip(x - 0.2, ONE):
                axb.text(xx, v + 0.3, num(v), ha="center", va="bottom", fontsize=14, color="white", fontweight="bold")
        if g2 > 0.98:
            axb.errorbar(x + 0.2, AWARE, yerr=AWARE_SE, fmt="none", ecolor=INK, capsize=4, lw=1.5)
            for xx, v, s in zip(x + 0.2, AWARE, AWARE_SE):
                axb.text(xx, 0.35, num(v), ha="center", va="bottom", fontsize=14, color=TEAL, fontweight="bold")
        axb.axhline(0, color=MUTED, lw=1)
        p = ease(t, 12.2, 12.9)
        axb.axhline(-5.4, color=ORANGE, lw=2, ls="--", alpha=p)
        axb.text(3.62, -5.2, "paper: " + MINUS + "5.4 %", color=ORANGE, ha="left", va="bottom", fontsize=14, fontweight="bold", alpha=p)
        axb.text(-0.5, -9.9, "analysed as ONE fork", color=BERRY, fontsize=15, fontweight="bold", alpha=a)
        axb.text(1.5, 1.45, "fork spread given", color=TEAL, fontsize=15, fontweight="bold", alpha=ease(t, 14.0, 14.6), ha="center")
        axb.set_xlim(-0.6, 4.95)
        axb.set_ylim(-10.6, 2.4)
        axb.set_xticks(x)
        axb.set_xticklabels(LABELS, fontsize=13, color=INK)
        axb.set_ylabel("apparent compaction ahead of fork (pp)", fontsize=13, color=MUTED)
        clean(axb)

    # ---------------- bars: real maps minus reference ----------------
    if t >= 18.5:
        a = ease(t, 18.5, 19.2)
        x = np.arange(4)
        for j, (band, title, col, t0) in enumerate((("near", "Ahead of the fork", GREY, 19.2), ("behind", "Behind the fork", TEAL, 20.6))):
            axr = fig.add_axes([0.585 + j * 0.2, 0.16, 0.185, 0.62])
            g = ease(t, t0, t0 + 1.2)
            axr.bar(x, np.array(DIFF[band]) * g, 0.6, color=col, alpha=a)
            if g > 0.98:
                for xx, v in zip(x, DIFF[band]):
                    axr.text(xx, max(v, 0) + 0.2, num(v, plus=True), ha="center", va="bottom", fontsize=13, color=INK, fontweight="bold")
            axr.axhline(0, color=MUTED, lw=1)
            axr.set_ylim(-1.2, 6.2)
            axr.set_xticks(x)
            axr.set_xticklabels([s.replace(" min", "'") for s in LABELS], fontsize=11, color=INK)
            axr.set_title(title, fontsize=15, color=INK, fontweight="bold", loc="left", alpha=a)
            if j == 0:
                axr.set_ylabel("real maps − no-mechanics maps (pp)", fontsize=13, color=MUTED)
            else:
                axr.set_yticklabels([])
            clean(axr)
        fig.text(0.585, 0.845, "Behind the fork about +4 pp remain, unexplained.", fontsize=17, color=TEAL, fontweight="bold",
                 alpha=ease(t, 21.8, 22.4))


def main():
    ff = shutil.which("ffmpeg")
    assert ff, "ffmpeg not found on PATH"
    plt.rcParams["animation.ffmpeg_path"] = ff
    plt.rcParams["font.family"] = "Arial"
    fig = plt.figure(figsize=(14.4, 8.1), dpi=100)
    n = int(DUR * FPS)
    writer = animation.FFMpegWriter(fps=FPS, codec="libx264", bitrate=-1,
                                    extra_args=["-pix_fmt", "yuv420p", "-crf", "20", "-preset", "medium"])
    out = HERE / "V5_fork_spread_result.mp4"
    with writer.saving(fig, str(out), dpi=100):
        for k in range(n):
            frame(fig, k / FPS)
            writer.grab_frame()
    for name, t in (("V5_key_08s", 8.5), ("V5_key_13s", 13.5), ("V5_key_18s", 18.2), ("V5_poster", DUR - 0.01)):
        frame(fig, t)
        fig.savefig(HERE / f"{name}.png", dpi=100)
    print("wrote", out, out.stat().st_size, "bytes,", n, "frames; forks kb", FORKS.min(), FORKS.max(), "assumed", ASSUMED,
          "SD", round(float(FORKS.std()), 1))


if __name__ == "__main__":
    main()
