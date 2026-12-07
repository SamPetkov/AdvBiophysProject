"""Two explanatory animations for our three slides (the third, A2, is make_a2_cells.py). Our work, 7 Dec 2026.

A1_mechanisms.mp4   "many mechanisms, one test": five mechanism cartoons go through the same inference; the outputs
                    (drawn from our runs, tm4_compare.json) fall on top of each other and away from the real data.
A3_result.mp4       what the analysis sees around the fork in three cases: the paper, maps with no mechanics analysed as
                    one fork, and the real maps with each cell's own fork.
The cartoons are schematic. The output lines and the percentages are read from tm4_compare.json / tm4b_compare.json,
except the paper's "about 5 % shorter", which is quoted from Harju, Messelink et al. (bioRxiv 10.1101/2025.04.03.647011).
Output: 1440x810, 24 fps, H.264 yuv420p, plus *_poster.png. Needs ffmpeg on PATH.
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
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
REV = HERE.parents[1] / "analysis/review_teammate_supercoiling_20261205"
C = json.loads((REV / "tm4b/results/tm4b_compare.json").read_text(encoding="utf-8"))
C4 = json.loads((REV / "tm4/results/tm4_compare.json").read_text(encoding="utf-8"))
TEAL, BERRY, GREY, ORANGE, INK, MUTED, MINT = "#0F7AA8", "#B8336A", "#A9B3B8", "#C77D14", "#1F2328", "#5B6470", "#248F7E"
BLUE, RED = "#2F6FB0", "#C0392B"
FPS = 24
MINUS = "−"
FOOT = ("Cartoons are schematic. Outputs and percentages: our runs of the authors' inference code "
        "(Harju, Messelink et al., bioRxiv 10.1101/2025.04.03.647011).")


def ease(t, a, b):
    x = np.clip((t - a) / (b - a), 0, 1)
    return x * x * (3 - 2 * x)


def mean_c(run, band):
    return float(np.mean([C4["contrasts"][run][f"{t}|{band}|{a}"] for t in (30, 45) for a in ("right", "left")]))


def canvas(fig):
    fig.clf()
    fig.patch.set_facecolor("white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 14.4)
    ax.set_ylim(0, 8.1)
    ax.axis("off")
    return ax


def caption(ax, s, sub=None):
    ax.text(0.56, 7.45, s, fontsize=25, color=INK, fontweight="bold", va="center")
    if sub:
        ax.text(0.56, 6.9, sub, fontsize=17, color=MUTED, va="center")
    ax.text(0.56, 0.25, FOOT, fontsize=10.5, color=MUTED, va="center")


# ------------------------------------------------------------------ A1
MECH = [("Supercoiling ahead of the fork", BERRY, "infM_TM4SCLN"),
        ("Protein eviction behind the fork", MINT, "infM_TM4NAP16"),
        ("Pulling on one sister copy", TEAL, "infM_TM4PULL"),
        ("Global compaction of unreplicated DNA", GREY, "infM_TM4GLOB"),
        ("Springs from the authors' own simulation", ORANGE, "infM_TM4N1")]
EXTRA = ["infM_TM4SC10", "infM_TM4SC100", "infM_TM4PLAT", "infM_TM4SCLNNAP16", "infM_TM4SCLNPLATGLOB"]
T0, DT = 1.0, 2.3
T_NO, T_REAL, A1_DUR = T0 + 5 * DT, T0 + 5 * DT + 2.6, 20.0


def dna(ax, m, u, y=4.75, x_ori=0.9, x_fork=3.5, x_end=6.0):
    """the fork cartoon for mechanism m (None = no mechanics) at progress u in [0, 1]."""
    gap, lw = 0.2, 6
    end = x_end
    ori_b = x_ori
    if m == 3:
        end = x_fork + (x_end - x_fork) * (1 - 0.12 * u)
    if m == 0:
        end = x_end - 0.35 * u
    if m == 2:
        ori_b = x_ori - 0.45 * u
    # behind the fork: two sister copies
    xs = np.linspace(x_ori, x_fork, 200)
    wob = np.zeros_like(xs)
    if m == 1:                                   # proteins bend the DNA; where they are evicted it straightens
        keep = np.clip((x_fork - xs) / 1.1 - 1.6 * u + 0.2, 0, 1)
        wob = 0.10 * np.sin((xs - x_ori) * 14) * np.where(xs > x_fork - 2.0, keep, 1.0)
    ax.plot(xs, y + gap + wob, color=TEAL, lw=lw, solid_capstyle="round")
    xb = np.linspace(ori_b, x_fork, 200)
    ax.plot(xb, np.full_like(xb, y - gap) - wob, color=BERRY, lw=lw, solid_capstyle="round")
    if m == 1:
        for xp in np.arange(x_ori + 0.25, x_fork - 0.05, 0.45):
            a = float(np.clip((x_fork - xp) / 1.1 - 1.6 * u + 0.2, 0, 1)) if xp > x_fork - 2.0 else 1.0
            ax.plot([xp], [y + gap + 0.1 * np.sin((xp - x_ori) * 14)], "o", ms=13, color=MINT, alpha=a, mec="white", mew=1)
            ax.plot([xp], [y - gap - 0.1 * np.sin((xp - x_ori) * 14)], "o", ms=13, color=MINT, alpha=a, mec="white", mew=1)
    if m == 2:
        ax.add_patch(FancyArrowPatch((ori_b - 0.05, y - gap), (ori_b - 0.75, y - gap), arrowstyle="-|>", mutation_scale=26, color=BERRY, lw=3))
    # ahead of the fork
    xa = np.linspace(x_fork, end, 300)
    ya = np.full_like(xa, y)
    if m == 0:                                   # plectoneme-like coils in the first stretch ahead of the fork
        s = (xa - x_fork) / 1.5
        ya = y + 0.33 * u * np.sin(s * 9 * np.pi) * np.clip(1 - s, 0, 1)
    if m == 4:
        s = (xa - x_fork)
        ya = y + 0.14 * u * np.sign(np.sin(s * 22)) * np.clip(1 - s / 1.2, 0, 1)
    ax.plot(xa, ya, color=GREY, lw=lw, solid_capstyle="round")
    if m == 4:
        xs2 = np.linspace(x_fork - 1.6, x_fork, 80)
        ax.plot(xs2, y + gap + 0.55 + 0.1 * u * np.sign(np.sin((xs2 - x_fork) * 10)), color=ORANGE, lw=2.5)
        ax.text(x_fork - 0.8, y + gap + 0.95, "stretched", color=ORANGE, fontsize=13, ha="center", alpha=u)
        ax.text(x_fork + 0.7, y + 0.6, "compressed", color=ORANGE, fontsize=13, ha="center", alpha=u)
    ax.plot([x_ori, ori_b], [y + gap, y - gap], "o", ms=15, color=ORANGE, zorder=5)
    ax.plot([x_fork], [y], "o", ms=14, color=INK, mec="white", mew=2, zorder=6)
    ax.text(x_ori, y + 0.75, "origin", color=ORANGE, fontsize=13, ha="center")
    ax.text(x_fork, y - 0.85, "fork", color=INK, fontsize=13, ha="center")


def a1_frame(fig, t):
    ax = canvas(fig)
    i = int(np.clip((t - T0) // DT, 0, 4))
    if t < T_NO:
        name, col, _ = MECH[i]
        u = ease(t, T0 + i * DT + 0.1, T0 + i * DT + 1.5) if t >= T0 else 0.0
        caption(ax, "We put one mechanism at a time into artificial data…", "Ten mechanisms in total; five are shown.")
        dna(ax, i if t >= T0 else None, u)
        if t >= T0:
            ax.text(3.45, 6.2, name, fontsize=19, color=col if col != GREY else MUTED, fontweight="bold", ha="center",
                    alpha=ease(t, T0 + i * DT, T0 + i * DT + 0.4))
    elif t < T_REAL:
        caption(ax, "…and also no mechanism at all.", "Same cells, same forks, nothing acting on the DNA.")
        dna(ax, None, 0)
        ax.text(3.45, 6.2, "No mechanics", fontsize=19, color=INK, fontweight="bold", ha="center")
    else:
        caption(ax, "The outputs look alike, and none looks like the real data.", "The analysis cannot tell these mechanisms apart.")
        dna(ax, None, 0)
    for k, mm in enumerate(MECH):
        a = ease(t, T0 + (k + 1) * DT - 0.5, T0 + (k + 1) * DT - 0.1)
        if a > 0:
            ax.text(0.9, 3.25 - 0.4 *k, "•" + mm[0], fontsize=14, color=mm[1] if mm[1] != GREY else MUTED, alpha=a, va="center")
    a = ease(t, T_NO - 0.2, T_NO + 0.4)
    if a > 0:
        ax.text(0.9, 3.25 - 0.4 *5, "•five more variants and combinations", fontsize=14, color="#8C96A0", alpha=a, va="center")
    a = ease(t, T_NO + 1.4, T_NO + 2.0)
    if a > 0:
        ax.text(0.9, 3.25 - 0.4 *6, "•no mechanics at all", fontsize=14, color=INK, alpha=a, va="center", fontweight="bold")
    # the inference box
    ax.add_patch(FancyBboxPatch((6.75, 4.25), 1.75, 1.0, boxstyle="round,pad=0.06,rounding_size=0.12", fc="#F1F3F5", ec=MUTED, lw=1.5))
    ax.text(7.62, 4.75, "the authors'\nanalysis", fontsize=14, color=INK, ha="center", va="center", fontweight="bold")
    ax.add_patch(FancyArrowPatch((6.15, 4.75), (6.7, 4.75), arrowstyle="-|>", mutation_scale=20, color=MUTED, lw=2))
    ax.add_patch(FancyArrowPatch((8.56, 4.75), (9.1, 4.75), arrowstyle="-|>", mutation_scale=20, color=MUTED, lw=2))
    # output panel
    axo = fig.add_axes([0.665, 0.2, 0.3, 0.56])
    x = [0, 1, 2]
    axo.axhline(0, color="#D0D4D8", lw=1)
    for k, (name, col, run) in enumerate(MECH):
        a = ease(t, T0 + (k + 1) * DT - 0.6, T0 + (k + 1) * DT - 0.1)
        if a > 0:
            axo.plot(x, [mean_c(run, "behind"), mean_c(run, "near"), 0], "-o", color=col, lw=2.6, ms=6, alpha=a)
    a = ease(t, T_NO - 0.3, T_NO + 0.3)
    for run in EXTRA:
        if a > 0:
            axo.plot(x, [mean_c(run, "behind"), mean_c(run, "near"), 0], "-", color="#8C96A0", lw=1.6, alpha=0.7 * a)
    a = ease(t, T_NO + 1.4, T_NO + 2.0)
    if a > 0:
        axo.plot(x, [mean_c("infB_spread", "behind"), mean_c("infB_spread", "near"), 0], "-o", color=INK, lw=3.6, ms=7, alpha=a)
        axo.text(1.0, mean_c("infB_spread", "near") - 1.9, "no mechanics (black)", color=INK, fontsize=13, fontweight="bold", alpha=a, ha="center")
    a = ease(t, T_REAL + 0.4, T_REAL + 1.2)
    if a > 0:
        axo.plot(x, [mean_c("inf_real", "behind"), mean_c("inf_real", "near"), 0], "--o", color=RED, lw=3.6, ms=8, alpha=a)
        axo.text(0.06, mean_c("inf_real", "behind") + 0.6, "real data", color=RED, fontsize=14, fontweight="bold", alpha=a)
    axo.set_xlim(-0.25, 2.25)
    axo.set_ylim(-9.5, 11)
    axo.set_xticks(x)
    axo.set_xticklabels(["behind\nthe fork", "just ahead\nof the fork", "far ahead"], fontsize=13, color=INK)
    axo.set_yticks([])
    axo.set_ylabel("DNA looks shorter  ←      →  looks longer", fontsize=12.5, color=MUTED)
    axo.set_title("what the analysis returns", fontsize=15, color=INK, loc="left", fontweight="bold")
    for s in ("top", "right", "left"):
        axo.spines[s].set_visible(False)
    axo.spines["bottom"].set_color(MUTED)
    axo.tick_params(axis="x", length=0)


# ------------------------------------------------------------------ A3
A3_DUR = 18.0
ONE_NEAR = [C4["contrasts"]["infB_spread"][f"{t}|near|{a}"] for t in (30, 45) for a in ("right", "left")]
ONE_BEH = [C4["contrasts"]["infB_spread"][f"{t}|behind|{a}"] for t in (30, 45) for a in ("right", "left")]
D_NEAR = [C["contrasts"]["REAL"][f"{t}|near|{a}"]["mean"] - C["contrasts"]["NOMECH"][f"{t}|near|{a}"]["mean"] for t in (30, 45) for a in ("right", "left")]
D_BEH = [C["contrasts"]["REAL"][f"{t}|behind|{a}"]["mean"] - C["contrasts"]["NOMECH"][f"{t}|behind|{a}"]["mean"] for t in (30, 45) for a in ("right", "left")]


def row(ax, y, title, sub, a, blue, red, blue_txt, red_txt, x_fork=8.2, forks=None):
    """one fork picture: blue patch ahead (looks shorter), red patch behind (looks longer); alpha a for the whole row."""
    x0, x1, gap, lw = 5.2, 13.6, 0.16, 7
    ax.text(0.56, y + 0.22, title, fontsize=18, color=INK, fontweight="bold", va="center", alpha=a)
    ax.text(0.56, y - 0.28, sub, fontsize=13.5, color=MUTED, va="center", alpha=a)
    up = 0.78 if forks is None else 1.02
    hh = 0.52 if forks is None else 0.8
    if red > 0:
        ax.add_patch(Rectangle((x_fork - 2.3, y - hh), 2.25, 2 * hh, fc=RED, alpha=0.28 * red * a, lw=0))
        ax.text(x_fork - 1.2 if forks is None else x_fork - 1.7, y + up, red_txt, color=RED, fontsize=15, fontweight="bold", ha="center", alpha=red * a)
    if blue > 0:
        ax.add_patch(Rectangle((x_fork + 0.05, y - hh), 1.7, 2 * hh, fc=BLUE, alpha=0.30 * blue * a, lw=0))
        ax.text(x_fork + 0.9, y + up, blue_txt, color=BLUE, fontsize=15, fontweight="bold", ha="center", alpha=blue * a)
    if forks is None:
        ax.plot([x0, x_fork], [y + gap] * 2, color=TEAL, lw=lw, alpha=a, solid_capstyle="round")
        ax.plot([x0, x_fork], [y - gap] * 2, color=BERRY, lw=lw, alpha=a, solid_capstyle="round")
        ax.plot([x_fork, x1], [y, y], color=GREY, lw=lw, alpha=a, solid_capstyle="round")
        ax.plot([x_fork], [y], "o", ms=14, color=INK, mec="white", mew=2, alpha=a, zorder=6)
    else:                                         # each cell's own fork: thin stacked cells
        for k, xf in enumerate(forks):
            yy = y + (k - (len(forks) - 1) / 2) * 0.2
            ax.plot([x0, xf], [yy + 0.045] * 2, color=TEAL, lw=2.4, alpha=a)
            ax.plot([x0, xf], [yy - 0.045] * 2, color=BERRY, lw=2.4, alpha=a)
            ax.plot([xf, x1], [yy, yy], color=GREY, lw=2.4, alpha=a)
            ax.plot([xf], [yy], "o", ms=6, color=INK, alpha=a, zorder=6)
    ax.plot([x0], [y], "o", ms=13, color=ORANGE, alpha=a, zorder=5)


def pct(lo, hi, plus=False):
    f = (lambda v: f"{abs(v):.0f}") if not plus else (lambda v: f"{v:+.0f}".replace("-", MINUS))
    return f"{f(lo)} to {f(hi)} %"


def a3_frame(fig, t):
    ax = canvas(fig)
    caps = [(0.0, "What the analysis sees around the fork", None),
            (5.0, "The same picture appears with no mechanics at all", "…when cells with different forks are analysed as if they had one."),
            (10.5, "Give each cell its own fork: the compaction ahead is gone", "The extension behind the fork stays.")]
    c = [x for x in caps if t >= x[0]][-1]
    caption(ax, c[1], c[2])
    ax.text(8.2, 6.5, "behind the fork   ←", fontsize=13, color=MUTED, ha="right")
    ax.text(8.35, 6.5, "→   ahead of the fork", fontsize=13, color=MUTED, ha="left")
    a1 = ease(t, 0.4, 1.2)
    row(ax, 5.45, "The paper", "real data, one fork assumed", a1, ease(t, 1.6, 2.6), ease(t, 2.8, 3.8), "about 5 % shorter", "longer")
    a2 = ease(t, 5.0, 5.8)
    lo, hi = sorted([abs(min(ONE_NEAR)), abs(max(ONE_NEAR))])
    row(ax, 3.75, "Artificial data, no mechanics", "one fork assumed", a2, ease(t, 6.4, 7.6), ease(t, 7.8, 8.8),
        f"{lo:.0f} to {hi:.0f} % shorter", f"{min(ONE_BEH):.0f} to {max(ONE_BEH):.0f} % longer")
    a3 = ease(t, 10.5, 11.3)
    fade = 1 - ease(t, 12.2, 13.6)
    forks = 8.2 + np.array([-1.5, -0.95, -0.5, -0.15, 0.15, 0.5, 0.95, 1.5]) * 0.75
    row(ax, 1.75, "Real data", "each cell's own fork", a3, fade, ease(t, 11.6, 12.4), "",
        f"about {np.mean(D_BEH):.0f} % longer than expected", forks=forks)
    if t >= 13.6:
        ax.text(8.2 + 1.9, 1.75 + 1.02, "nothing left ahead", color=MUTED, fontsize=15, fontweight="bold", ha="center", alpha=ease(t, 13.6, 14.4))


def render(name, frame, dur):
    ff = shutil.which("ffmpeg")
    assert ff, "ffmpeg not found on PATH"
    plt.rcParams["animation.ffmpeg_path"] = ff
    plt.rcParams["font.family"] = "Arial"
    fig = plt.figure(figsize=(14.4, 8.1), dpi=100)
    writer = animation.FFMpegWriter(fps=FPS, codec="libx264", bitrate=-1, extra_args=["-pix_fmt", "yuv420p", "-crf", "19", "-preset", "medium"])
    out = HERE / f"{name}.mp4"
    with writer.saving(fig, str(out), dpi=100):
        for k in range(int(dur * FPS)):
            frame(fig, k / FPS)
            writer.grab_frame()
    frame(fig, dur - 0.01)
    fig.savefig(HERE / f"{name}_poster.png", dpi=100)
    plt.close(fig)
    print("wrote", out.name, out.stat().st_size, "bytes")


def main():
    render("A1_mechanisms", a1_frame, A1_DUR)
    render("A3_result", a3_frame, A3_DUR)
    plt.rcParams["font.family"] = "Arial"
    fig = plt.figure(figsize=(14.4, 8.1), dpi=100)
    for name, fr, ts in (("A1", a1_frame, (2.6, 7.4, 13.8)), ("A3", a3_frame, (4.5, 9.5))):
        for t in ts:
            fr(fig, t)
            fig.savefig(HERE / f"{name}_key_{int(t):02d}s.png", dpi=100)
    print("ahead one-fork", np.round(ONE_NEAR, 1), "behind one-fork", np.round(ONE_BEH, 1), "real-ref behind", np.round(D_BEH, 1), "ahead", np.round(D_NEAR, 1))


if __name__ == "__main__":
    main()
