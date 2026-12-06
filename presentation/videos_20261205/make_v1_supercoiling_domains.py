"""V1: the teammates' supercoiling-compaction mechanism (Biophysics.pdf, Eqs. 1-20) with the corrected
(exponential) remaining-domain distribution, as a ~21 s slide video. Our work, 5 Dec 2026.

Model numbers come from analysis/review_teammate_supercoiling_20261205/check_model.py (their table, lp = 50 nm,
sigma* = 0.0021, which reproduces their -2.1 %); the measured 45-min profile from
analysis/review_teammate_supercoiling_20261205/results/teammate_model_audit.json (authors' deposited model means).
Barriers are a Poisson process with mean spacing 10 kb (their L0). Loops are schematic: their number per domain
is proportional to the plectoneme fraction (0.20 at rest, from alpha = 0.8; 0.46 ahead, from Eq. 11).

Output: V1_supercoiling_domains.mp4 (1440x810, 24 fps) and V1_poster.png (last frame).
"""
from __future__ import annotations

import json
import pathlib
import shutil
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import animation  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
AUD = ROOT / "analysis/review_teammate_supercoiling_20261205"
sys.path.insert(0, str(AUD))
from check_model import ALPHA, Cw, p_exp, sbar  # noqa: E402

TEAL, BERRY, ORANGE, INK, GREY, MUTED = "#0F7AA8", "#B8336A", "#C77D14", "#2B2B2B", "#A9B3B8", "#7A858B"
FPS, DUR = 24, 21.0
SIG = 0.00206
SB_AHEAD = sbar(SIG)                 # 0.463
SB_REST = 1 - ALPHA                  # 0.20, their baseline
W = 40.0                             # kb
VIEW = (-60.0, 240.0)
rng = np.random.default_rng(11)
BARRIERS = np.cumsum(rng.exponential(10.0, 400)) - 3.0
D_PROF = np.arange(20.0, 241.0, 2.0)
MEAN_MODEL = np.array([Cw((d - 20) * 1e3, SB_AHEAD, p_exp) for d in D_PROF])
AUDIT = json.loads((AUD / "results/teammate_model_audit.json").read_text())
MEAS = [AUDIT["T2_measured"]["45"][f"{arm}_profile"] for arm in ("right", "left")]


def fork_pos(t):
    """kb travelled: slow (5 kb/s) for 9 s, then fast (40 kb/s) to average over many domains."""
    return 5.0 * min(t, 9.0) + 40.0 * max(t - 9.0, 0.0)


def ease(t, a, b):
    x = np.clip((t - a) / (b - a), 0, 1)
    return x * x * (3 - 2 * x)


def inst_profile(lrem):
    x = np.maximum(D_PROF - 20.0, 0.0)
    lt = np.clip(lrem - x, 0, W)
    r = (1 - SB_AHEAD) / ALPHA
    return np.sqrt((r - 1) * lt / W + 1) - 1


def loops(ax, a, b, frac, color, y0=0.0, size=1.0, alpha=1.0):
    """schematic plectoneme loops between a and b (kb, view coordinates); count proportional to frac."""
    a, b = max(a, VIEW[0]), min(b, VIEW[1])
    if b <= a:
        return
    n = int(np.floor(frac * (b - a) / 2.2 + 0.5))
    if n <= 0:
        return
    xs = np.linspace(a, b, n + 2)[1:-1]
    s = np.linspace(0, 2 * np.pi, 40)
    for x in xs:  # teardrop: pointed base on the DNA line, loop above it
        ax.plot(x + 2.2 * size * np.sin(s) * (1 - np.cos(s)) / 2, y0 + 0.08 + size * 0.75 * (1 - np.cos(s)) / 2,
                color=color, lw=1.8, alpha=alpha, solid_capstyle="round")


class State:
    acc = np.zeros_like(D_PROF)
    n = 0


def frame(fig, t, st):
    fig.clf()
    f = fork_pos(t)
    nxt = BARRIERS[BARRIERS > f][0]
    lrem = nxt - f
    caps = [(0.0, "Ahead of the fork, positive supercoils build up until gyrase removes them as fast as they come."),
            (4.5, "Barriers confine them to the domain in front of the fork (mean 10 kb): more plectonemes there."),
            (9.0, "The fork keeps moving: the domain ahead changes. Average over positions (thick line):"),
            (15.5, "The model's dip is set by the domain size (~10 kb). The measured dip is ~100 kb wide.")]
    cap = [c for s, c in caps if t >= s][-1]
    fig.text(0.04, 0.94, cap, fontsize=19, color=INK, va="center")
    fig.text(0.04, 0.035, "Model of Biophysics.pdf (Eqs. 1–20) with the corrected (exponential) remaining-domain "
             "distribution; σ* = 0.0021, α = 0.8, L₀ = 10 kb, l_p = 50 nm. Loops are schematic.\n"
             "Measured points: the authors' deposited inferred-model means at 45 min.", fontsize=10.5, color=MUTED,
             va="center", linespacing=1.4)
    # ---------- DNA strip ----------
    ax = fig.add_axes([0.07, 0.62, 0.88, 0.27])
    ax.set_xlim(*VIEW)
    ax.set_ylim(-1.6, 2.6)
    ax.axis("off")
    ax.plot([VIEW[0], 0], [0.22, 0.22], color=TEAL, lw=4, solid_capstyle="round")
    ax.plot([VIEW[0], 0], [-0.22, -0.22], color=BERRY, lw=4, solid_capstyle="round")
    ax.plot([0, VIEW[1]], [0, 0], color=GREY, lw=4, solid_capstyle="round")
    ax.axvspan(0, min(lrem, VIEW[1]), ymin=0.12, ymax=0.95, color=BERRY, alpha=0.10, lw=0)
    loops(ax, 0, lrem, SB_AHEAD, BERRY, size=1.1)
    vis = BARRIERS[(BARRIERS - f > 0) & (BARRIERS - f < VIEW[1])] - f   # only barriers ahead matter here
    edges = np.concatenate([[0.0], vis, [VIEW[1]]])
    for a, b in zip(edges[:-1], edges[1:]):
        if a >= lrem - 1e-9:
            loops(ax, a, b, SB_REST, GREY, size=0.8, alpha=0.9)
    for x in vis:
        ax.plot([x, x], [-0.7, 0.7], color=INK, lw=2)
    ax.plot([0], [0], "o", ms=13, color=INK, mec="white", mew=2, zorder=5)
    ax.text(0, -1.35, "fork", ha="center", fontsize=14, color=INK)
    if t < 15.5:
        ax.annotate("barrier", xy=(lrem, -0.7), xytext=(lrem + 18, -1.4), fontsize=13, color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=1))
        ax.text(max(lrem / 2, 6), 2.1, f"σ* > 0 here\n{lrem:4.1f} kb left", ha="left" if lrem < 12 else "center",
                fontsize=13, color=BERRY, va="center")
    ax.text(VIEW[1], 2.1, "σ₀ = −0.025 elsewhere", ha="right", fontsize=13, color=MUTED, va="center")
    ax.text(VIEW[0] + 2, 0.75, "replicated", fontsize=12, color=MUTED)
    # ---------- compression profile ----------
    axp = fig.add_axes([0.07, 0.15, 0.88, 0.40])
    axp.axvspan(25, 105, color="#EFEFEF", lw=0, zorder=0)
    axp.text(65, 7.0, "band used in our Hi-C reruns", ha="center", fontsize=11, color=MUTED)
    axp.axhline(0, color="#AAAAAA", lw=1)
    inst = inst_profile(lrem)
    axp.plot(D_PROF, 100 * inst, color=BERRY, lw=1.5, alpha=0.6, label="this fork position")
    if t >= 9.0:
        st.acc += inst
        st.n += 1
        a = ease(t, 9.0, 9.6)
        axp.plot(D_PROF, 100 * st.acc / st.n, color=BERRY, lw=3.5, alpha=a,
                 label=f"average over {st.n} fork positions")
    if t >= 13.5:
        a = ease(t, 13.5, 14.2)
        axp.plot(D_PROF, 100 * MEAN_MODEL, color=INK, lw=1.5, ls="--", alpha=a, label="exact average (analytic)")
    if t >= 15.5:
        a = ease(t, 15.5, 16.3)
        for m, mk, lab in zip(MEAS, ("o", "s"), ("measured 45 min, right arm", "measured 45 min, left arm")):
            d = np.array(m["d_kb"])
            y = np.array(m["rel_ext"])
            k = (d >= 20) & (d <= 240)
            axp.plot(d[k], 100 * y[k], mk, ms=5, color=TEAL, alpha=0.85 * a, label=lab)
    axp.set_xlim(*VIEW)
    axp.set_ylim(-20, 9)
    axp.set_xlabel("distance ahead of the fork (kb, centre of the 40-kb pair)", fontsize=13)
    axp.set_ylabel("40-kb distance vs t = 0 (%)", fontsize=13)
    axp.tick_params(labelsize=11)
    for s in ("top", "right"):
        axp.spines[s].set_visible(False)
    axp.legend(fontsize=11, frameon=False, loc="lower right", ncol=2)


def main():
    ff = shutil.which("ffmpeg")
    assert ff, "ffmpeg not found on PATH"
    plt.rcParams["animation.ffmpeg_path"] = ff
    plt.rcParams["font.family"] = "DejaVu Sans"
    fig = plt.figure(figsize=(14.4, 8.1), dpi=100)
    n = int(DUR * FPS)
    st = State()
    writer = animation.FFMpegWriter(fps=FPS, codec="libx264", bitrate=-1,
                                    extra_args=["-pix_fmt", "yuv420p", "-crf", "20", "-preset", "medium"])
    out = HERE / "V1_supercoiling_domains.mp4"
    with writer.saving(fig, str(out), dpi=100):
        for k in range(n):
            frame(fig, k / FPS, st)
            writer.grab_frame()
    fig.savefig(HERE / "V1_poster.png", dpi=100)
    final = st.acc / st.n
    print("wrote", out, out.stat().st_size, "bytes,", n, "frames; averaged positions:", st.n,
          "; max |running mean - analytic| (pp):", float(np.max(np.abs(final - MEAN_MODEL)) * 100),
          "; running mean at 20 kb:", float(final[0] * 100), "analytic:", float(MEAN_MODEL[0] * 100))


if __name__ == "__main__":
    main()
