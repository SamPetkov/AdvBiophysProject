"""Looping animation for the fork-spread slide: hypothesis, data, and how the spread accounts for the data.
Our work, 7 Dec 2026.

One layout throughout, so the loop is seamless:
  left top     model cells as lines (origin left, fork = black dot); the forks move between "all at one place" and
               their measured positions (the 30 forks of our 30-min runs, tm4b_manifest.json);
  left bottom  DNA copies along the chromosome for that population against the single step the analysis assumes;
  right        apparent compaction ahead of the fork returned by the authors' analysis.
Measured states (mean over 30/45 min and both arms; read from the result files):
  S1  forks aligned, one fork assumed        tm4 infB_single  (single runs)
  S2  forks spread, one fork assumed         tm4 infB_spread  (single runs)
  S3  forks spread, each cell's own fork     tm4b NOMECH      (3 runs each)
Between states the bar and the curves are interpolated for the animation only; the paper's -5.4 % is quoted from
Harju, Messelink et al. (bioRxiv 10.1101/2025.04.03.647011). The last caption quotes REAL - NOMECH from tm4b.
Output: LOOP_fork_spread.mp4 (1440x810, 24 fps), LOOP_fork_spread.gif (960x540, 12 fps, loops), LOOP_poster.png.
"""
from __future__ import annotations

import json
import pathlib
import shutil
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import animation  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
REV = HERE.parents[1] / "analysis/review_teammate_supercoiling_20261205"
TEAL, BERRY, GREY, ORANGE, INK, MUTED = "#0F7AA8", "#B8336A", "#A9B3B8", "#C77D14", "#1F2328", "#5B6470"
FPS, DUR, ARM, ASSUMED = 24, 20.0, 1700.0, 730.0
MINUS = "−"

C = json.loads((REV / "tm4b/results/tm4b_compare.json").read_text(encoding="utf-8"))
C4 = json.loads((REV / "tm4/results/tm4_compare.json").read_text(encoding="utf-8"))
FORKS = np.sort(np.array(json.loads((REV / "tm4b/tm4b_manifest.json").read_text())["runs"]["infS_NOMECH_30"]["fork_table"], float) * 2.5)
KS = [f"{t}|near|{a}" for t in (30, 45) for a in ("right", "left")]
S1 = float(np.mean([C4["contrasts"]["infB_single"][k] for k in KS]))
S2 = float(np.mean([C4["contrasts"]["infB_spread"][k] for k in KS]))
S3 = float(np.mean([C["contrasts"]["NOMECH"][k]["mean"] for k in KS]))
D_AHEAD = float(np.mean([C["contrasts"]["REAL"][k]["mean"] - C["contrasts"]["NOMECH"][k]["mean"] for k in KS]))
D_BEH = float(np.mean([C["contrasts"]["REAL"][k.replace("near", "behind")]["mean"] - C["contrasts"]["NOMECH"][k.replace("near", "behind")]["mean"] for k in KS]))
SHOWN = FORKS[np.linspace(0, len(FORKS) - 1, 12).round().astype(int)]
# timeline (s): hold S1, spread out, hold S2, own forks, hold S3 + real data, re-align
A, B_, C_, D_, E_ = 3.0, 6.0, 10.0, 12.5, 17.5


def ease(t, a, b):
    x = np.clip((t - a) / (b - a), 0, 1)
    return x * x * (3 - 2 * x)


def state(t):
    """spread s in [0, 1], own-fork switch g in [0, 1], bar value."""
    s = ease(t, A, B_) * (1 - ease(t, E_, DUR))
    g = ease(t, C_, D_) * (1 - ease(t, E_, E_ + 0.8))
    v = S1 + (S2 - S1) * s
    v = v + (S3 - (S1 + (S2 - S1) * s)) * g if s > 0 else v
    return s, g, v


def num(v):
    return f"{v:.0f}".replace("-", MINUS)


def frame(fig, t):
    fig.clf()
    fig.patch.set_facecolor("white")
    s, g, v = state(t)
    caps = [(0.0, "If every cell had its fork at the same place…", "…assuming one fork would change little."),
            (A, "But cells are not synchronised: the forks are spread", "Fork positions measured from the data (30 min after the start)."),
            (B_ + 0.2, "Assume one fork anyway: compaction appears ahead of it", "This is artificial data with NO mechanics. The paper reports about the same size."),
            (C_, "Give each cell its own fork: the compaction goes away", "Same data, same code, one assumption changed."),
            (D_ + 0.6, "Real data, analysed the same way: no compaction beyond this",
             f"Behind the fork about {D_BEH:.0f} % of extra extension remains, unexplained."),
            (E_, "If every cell had its fork at the same place…", "…assuming one fork would change little.")]
    c = [x for x in caps if t >= x[0]][-1]
    fig.text(0.04, 0.925, c[1], fontsize=25, color=INK, fontweight="bold", va="center")
    fig.text(0.04, 0.865, c[2], fontsize=16.5, color=MUTED, va="center")
    fig.text(0.04, 0.025, "Bars: artificial data with no mechanics, analysed with the authors' code (three measured states; the motion between them is "
             "interpolated). Paper: Harju, Messelink et al., bioRxiv 10.1101/2025.04.03.647011.", fontsize=10.5, color=MUTED)

    forks = ASSUMED + (SHOWN - ASSUMED) * s
    allf = ASSUMED + (FORKS - ASSUMED) * s
    # ---------------- cells ----------------
    ax = fig.add_axes([0.07, 0.47, 0.55, 0.33])
    ax.set_xlim(-40, ARM + 30)
    ax.set_ylim(-1.3, len(SHOWN) - 0.3)
    ax.axis("off")
    for i, xf in enumerate(forks):
        ax.plot([0, xf], [i + 0.17] * 2, color=TEAL, lw=3, solid_capstyle="round")
        ax.plot([0, xf], [i - 0.17] * 2, color=BERRY, lw=3, solid_capstyle="round")
        ax.plot([xf, ARM], [i, i], color=GREY, lw=3, solid_capstyle="round")
        ax.plot([xf], [i], "o", ms=8, color=INK, mec="white", mew=1.4, zorder=4)
        ax.plot([0], [i], "o", ms=8, color=ORANGE, zorder=4)
        if g > 0:                                   # each cell's own fork marker
            ax.plot([xf, xf], [i - 0.42, i + 0.42], color=TEAL, lw=2.2, alpha=g, zorder=5)
    ax.plot([ASSUMED, ASSUMED], [-0.9, len(SHOWN) - 0.5], color=INK, ls="--", lw=2, alpha=1 - g)
    ax.text(ASSUMED + 15, -1.15, "one fork assumed", fontsize=13.5, color=INK, alpha=1 - g, va="center")
    ax.text(ASSUMED + 15, -1.15, "each cell's own fork", fontsize=13.5, color=TEAL, alpha=g, va="center", fontweight="bold")
    ax.text(0, len(SHOWN) - 0.25, "origin", fontsize=12.5, color=ORANGE, ha="center", va="bottom")
    # ---------------- copies ----------------
    axc = fig.add_axes([0.07, 0.13, 0.55, 0.27])
    x = np.linspace(0, ARM, 600)
    pop = 1 + (allf[None, :] > x[:, None]).mean(axis=1)
    step = np.where(x < ASSUMED, 2.0, 1.0)
    axc.plot(x, step, color=INK, ls="--", lw=2, alpha=1 - g)
    axc.plot(x, pop, color=TEAL, lw=3.5)
    mis = (1 - g) * min(1.0, s * 3)
    axc.fill_between(x, pop, step, where=x > ASSUMED, color=BERRY, alpha=0.30 * mis, lw=0)
    axc.fill_between(x, pop, step, where=x < ASSUMED, color=TEAL, alpha=0.22 * mis, lw=0)
    axc.text(ASSUMED + 40, 1.62, "more DNA than assumed", color=BERRY, fontsize=13.5, fontweight="bold", alpha=mis)
    axc.text(120, 1.2, "less DNA than assumed", color=TEAL, fontsize=13.5, fontweight="bold", alpha=mis)
    axc.set_xlim(-40, ARM + 30)
    axc.set_ylim(0.86, 2.2)
    axc.set_yticks([1, 2])
    axc.set_ylabel("DNA copies", fontsize=13, color=MUTED)
    axc.set_xlabel("distance from the origin (kb)", fontsize=13, color=MUTED)
    for sp in ("top", "right"):
        axc.spines[sp].set_visible(False)
    axc.tick_params(colors=MUTED, labelsize=11)
    # ---------------- gauge ----------------
    axb = fig.add_axes([0.72, 0.13, 0.24, 0.66])
    col = [np.array(matplotlib.colors.to_rgb(BERRY)), np.array(matplotlib.colors.to_rgb(TEAL))]
    axb.bar([0], [v], 0.55, color=tuple(col[0] * (1 - g) + col[1] * g))
    axb.axhline(0, color=MUTED, lw=1)
    axb.axhline(-5.4, color=ORANGE, lw=2.2, ls="--")
    axb.text(0.93, -5.25, "paper: " + MINUS + "5.4 %", color=ORANGE, fontsize=14, fontweight="bold", va="bottom", ha="right")
    axb.text(0, v - 0.25, num(v) + " %", ha="center", va="top", fontsize=26, fontweight="bold", color=tuple(col[0] * (1 - g) + col[1] * g))
    axb.set_xlim(-0.6, 0.95)
    axb.set_ylim(-8.6, 0.8)
    axb.set_xticks([])
    axb.set_yticks([0, -2, -4, -6, -8])
    axb.set_yticklabels(["0", MINUS + "2", MINUS + "4", MINUS + "6", MINUS + "8"])
    axb.set_title("apparent compaction\nahead of the fork (%)", fontsize=14.5, color=INK, fontweight="bold", loc="center")
    for sp in ("top", "right", "bottom"):
        axb.spines[sp].set_visible(False)
    axb.spines["left"].set_color(MUTED)
    axb.tick_params(colors=MUTED, labelsize=12)


def main():
    ff = shutil.which("ffmpeg")
    assert ff, "ffmpeg not found on PATH"
    plt.rcParams["animation.ffmpeg_path"] = ff
    plt.rcParams["font.family"] = "Arial"
    fig = plt.figure(figsize=(14.4, 8.1), dpi=100)
    writer = animation.FFMpegWriter(fps=FPS, codec="libx264", bitrate=-1, extra_args=["-pix_fmt", "yuv420p", "-crf", "19", "-preset", "medium"])
    out = HERE / "LOOP_fork_spread.mp4"
    with writer.saving(fig, str(out), dpi=100):
        for k in range(int(DUR * FPS)):
            frame(fig, k / FPS)
            writer.grab_frame()
    for name, t in (("LOOP_key_01s", 1.5), ("LOOP_key_08s", 8.5), ("LOOP_poster", 15.5)):
        frame(fig, t)
        fig.savefig(HERE / f"{name}.png", dpi=100)
    gif = HERE / "LOOP_fork_spread.gif"
    subprocess.run([ff, "-y", "-loglevel", "error", "-i", str(out), "-filter_complex",
                    "fps=12,scale=960:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=64[p];[b][p]paletteuse=dither=bayer:bayer_scale=4",
                    "-loop", "0", str(gif)], check=True)
    print("wrote", out.name, out.stat().st_size, "bytes;", gif.name, gif.stat().st_size, "bytes")
    print("states: aligned %.1f, spread one-fork %.1f, own forks %.1f; real-ref ahead %.1f, behind %.1f" % (S1, S2, S3, D_AHEAD, D_BEH))


if __name__ == "__main__":
    main()
