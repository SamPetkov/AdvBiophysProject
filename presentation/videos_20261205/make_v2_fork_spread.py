"""V2: the fork-spread artefact (our C1/C2 result), as a ~20 s slide video. Our work, 5 Dec 2026.

Numbers shown are copied from docs/HARJU_CODE_C2_RESULTS_20261119.md (30 min, truth A, last window, mean of the
right and left arm) and docs/HARJU_CODE_C1_RESULTS_20261118.md (fork SD ~220 kb from the Hi-C coverage fit).
The schematic cells and copy-number curves are illustrations (12 cells at quantiles of N(730 kb, 220 kb)).

Output: V2_fork_spread_artefact.mp4 (1440x810, 24 fps) and V2_poster.png (last frame).
"""
from __future__ import annotations

import pathlib
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import animation  # noqa: E402
from scipy.stats import norm  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
TEAL, BERRY, ORANGE, INK, GREY, MUTED = "#0F7AA8", "#B8336A", "#C77D14", "#2B2B2B", "#A9B3B8", "#7A858B"
FPS, DUR = 24, 21.0
MEAN_FORK, SD_FORK, ARM = 730.0, 220.0, 1600.0
N_CELLS = 12
FORKS = norm.ppf((np.arange(N_CELLS) + 0.5) / N_CELLS, MEAN_FORK, SD_FORK)
RNG = np.random.default_rng(7)
ORDER = RNG.permutation(N_CELLS)          # cells appear in shuffled order
# C2, 30 min, truth A (authors' model, t = 0 energies, no sister-sister energy); last window, mean of R and L arms
BARS = {"ahead\n(near − far)": {"truth": (0.7 + 1.7) / 2, "spread": (-5.2 - 5.6) / 2, "single": (-0.1 + 0.6) / 2,
                                "published": (-0.9 - 3.1) / 2},
        "behind\n(behind − far)": {"truth": (2.9 + 1.7) / 2, "spread": (4.1 + 4.6) / 2, "single": (0.4 + 1.9) / 2,
                                   "published": (12.3 + 10.4) / 2}}


def ease(t, a, b):
    """0 before a, 1 after b, smoothstep in between."""
    x = np.clip((t - a) / (b - a), 0, 1)
    return x * x * (3 - 2 * x)


def draw_cell(ax, y, fork, alpha=1.0, lw=3.2):
    gap = 0.16
    x_rep = np.linspace(0, fork, 2)
    ax.plot(x_rep, [y + gap] * 2, color=TEAL, lw=lw, alpha=alpha, solid_capstyle="round")
    ax.plot(x_rep, [y - gap] * 2, color=BERRY, lw=lw, alpha=alpha, solid_capstyle="round")
    ax.plot([fork, ARM], [y, y], color=GREY, lw=lw, alpha=alpha, solid_capstyle="round")
    ax.plot([fork], [y], "o", ms=8, color=INK, mec="white", mew=1.5, alpha=alpha, zorder=4)
    ax.plot([0], [y], "o", ms=9, color=ORANGE, alpha=alpha, zorder=4)


def frame(fig, t):
    fig.clf()
    fig.patch.set_facecolor("white")
    # ---------------- caption ----------------
    caps = [(0.0, "One cell: one replication fork. DNA behind it is doubled."),
            (3.5, "A population: forks sit at different positions in different cells (SD ≈ 220 kb)."),
            (8.0, "The inference assumes one sharp fork. Near the fork the data do not look like that."),
            (12.0, "Hi-C made with NO fork mechanics, analysed with the authors' own single-fork inference:"),
            (17.5, "Spreading the forks alone creates 'compaction ahead' and part of the 'extension behind'.")]
    cap = [c for s, c in caps if t >= s][-1]
    fig.text(0.04, 0.93, cap, fontsize=21, color=INK, ha="left", va="center")
    fig.text(0.04, 0.025, "Our runs of the authors' ChromMaxEnt4D (C1/C2, Nov 2026): 30 min, mean of both arms; "
             "single runs, 2–4 pp window noise. Cells and copy-number curves are schematic.",
             fontsize=11, color=MUTED, ha="left")
    # ---------------- cells panel ----------------
    show_pop = ease(t, 3.5, 4.2)
    ax = fig.add_axes([0.04, 0.49, 0.92, 0.38])
    ax.set_xlim(-60, ARM + 40)
    ax.set_ylim(-0.8, N_CELLS - 0.2)
    ax.axis("off")
    if t < 3.5:
        fork = 80 + (MEAN_FORK - 80) * ease(t, 0.3, 3.0)
        draw_cell(ax, N_CELLS / 2 - 0.5, fork, lw=5)
        ax.text(0, N_CELLS / 2 + 0.6, "ori", color=ORANGE, fontsize=15, ha="center")
        ax.text(ARM, N_CELLS / 2 + 0.6, "towards ter", color=MUTED, fontsize=15, ha="right")
        ax.text(fork, N_CELLS / 2 - 1.7, "fork", color=INK, fontsize=15, ha="center")
    else:
        n_vis = int(np.clip(np.floor((t - 3.6) / 0.28) + 1, 0, N_CELLS))
        for k in range(n_vis):
            i = ORDER[k]
            draw_cell(ax, i, FORKS[i], alpha=0.95)
        if t >= 7.0:
            a = ease(t, 7.0, 7.6)
            ax.axvline(MEAN_FORK, color=INK, ls="--", lw=1.6, alpha=a)
            ax.text(MEAN_FORK + 15, -0.75, "the one fork the inference assumes", fontsize=14, color=INK,
                    alpha=a, va="center", bbox=dict(fc="white", ec="none", pad=1.5))
    # ---------------- copy number panel ----------------
    if 8.0 <= t:
        a = ease(t, 8.0, 8.8)
        w = 0.92 if t < 12.0 else 0.42
        axc = fig.add_axes([0.07, 0.15, w - 0.03, 0.27])
        x = np.linspace(0, ARM, 400)
        pop = 1 + norm.sf(x, MEAN_FORK, SD_FORK)
        single = np.where(x < MEAN_FORK, 2.0, 1.0)
        axc.plot(x, single, color=INK, ls="--", lw=2, alpha=a, label="one sharp fork (assumed)")
        axc.plot(x, pop, color=TEAL, lw=3, alpha=a, label="population average")
        axc.fill_between(x, pop, single, where=x > MEAN_FORK, color=BERRY, alpha=0.25 * a, lw=0)
        axc.fill_between(x, pop, single, where=x < MEAN_FORK, color=TEAL, alpha=0.20 * a, lw=0)
        if t >= 9.5:
            b = ease(t, 9.5, 10.2)
            axc.text(MEAN_FORK + 160, 1.55, "more DNA than\nassumed ahead", color=BERRY, fontsize=13, alpha=b)
            axc.text(20, 1.25, "less DNA than\nassumed behind", color=TEAL, fontsize=13, alpha=b)
        axc.set_xlim(-60, ARM + 40)
        axc.set_ylim(0.85, 2.15)
        axc.set_yticks([1, 2])
        axc.set_ylabel("copies", fontsize=13)
        axc.set_xlabel("genome position from ori (kb)", fontsize=13)
        axc.tick_params(labelsize=11)
        for s in ("top", "right"):
            axc.spines[s].set_visible(False)
        axc.legend(fontsize=11, frameon=False, loc="upper right")
    # ---------------- bars panel ----------------
    if t >= 12.0:
        a = ease(t, 12.0, 12.6)
        axb = fig.add_axes([0.55, 0.15, 0.42, 0.27])
        groups = list(BARS)
        series = [("truth", "truth: no mechanics", GREY), ("single", "inferred, one fork in the truth", INK),
                  ("spread", "inferred, forks spread in the truth", BERRY)]
        grow = {"truth": ease(t, 12.6, 13.6), "single": ease(t, 13.8, 14.8), "spread": ease(t, 15.0, 16.4)}
        wbar = 0.22
        for j, (key, lab, col) in enumerate(series):
            xs = np.arange(len(groups)) + (j - 1) * (wbar + 0.03)
            ys = [BARS[g][key] * grow[key] for g in groups]
            axb.bar(xs, ys, width=wbar, color=col, alpha=a, label=lab)
            if grow[key] > 0.98:
                for xx, g in zip(xs, groups):
                    v = BARS[g][key]
                    axb.text(xx, v + (0.5 if v >= 0 else -0.5), f"{v:+.1f}", ha="center",
                             va="bottom" if v >= 0 else "top", fontsize=12, color=INK)
        if t >= 16.8:
            b = ease(t, 16.8, 17.4)
            for k, g in enumerate(groups):
                v = BARS[g]["published"]
                axb.plot([k - 0.42, k + 0.42], [v, v], color=ORANGE, lw=2.5, ls=":", alpha=b,
                         label="published (real Hi-C)" if k == 0 else None)
                axb.text(k + 0.44, v, f"{v:+.1f}", fontsize=11, color=MUTED, va="center", alpha=b)
        axb.axhline(0, color="#999999", lw=1)
        axb.set_xticks(range(len(groups)), groups, fontsize=13)
        axb.set_ylim(-8, 24)
        axb.set_yticks([-5, 0, 5, 10])
        axb.set_xlim(-0.5, 1.75)
        axb.set_ylabel("40-kb contrast (pp)", fontsize=13)
        axb.tick_params(labelsize=11)
        for s in ("top", "right"):
            axb.spines[s].set_visible(False)
        axb.legend(fontsize=10.5, frameon=False, loc="upper left", ncol=2)


def main():
    ff = shutil.which("ffmpeg")
    assert ff, "ffmpeg not found on PATH"
    plt.rcParams["animation.ffmpeg_path"] = ff
    plt.rcParams["font.family"] = "DejaVu Sans"
    fig = plt.figure(figsize=(14.4, 8.1), dpi=100)
    n = int(DUR * FPS)
    writer = animation.FFMpegWriter(fps=FPS, codec="libx264", bitrate=-1,
                                    extra_args=["-pix_fmt", "yuv420p", "-crf", "20", "-preset", "medium"])
    out = HERE / "V2_fork_spread_artefact.mp4"
    with writer.saving(fig, str(out), dpi=100):
        for k in range(n):
            frame(fig, k / FPS)
            writer.grab_frame()
    frame(fig, DUR - 0.01)
    fig.savefig(HERE / "V2_poster.png", dpi=100)
    print("wrote", out, out.stat().st_size, "bytes,", n, "frames")


if __name__ == "__main__":
    main()
