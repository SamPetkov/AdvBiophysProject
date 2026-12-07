"""A2: "cells are not synchronised", a 21 s video in three steps. Our work, 7 Dec 2026.
  1  one model cell in 3D;  2  six model cells with forks at different positions;
  3  the six cells in a row above the DNA copy number along the chromosome: measured population (a ramp built from
     the 30 fork positions of the run) against the single step the standard analysis assumes.
All polymers are real configurations of run infS_REAL_30__s1 (see make_v6_cells_3d.py, whose helpers are reused).
Output: A2_cells.mp4 (1440x810, 24 fps, H.264) and A2_cells_poster.png. Needs pyvista, Pillow, matplotlib, ffmpeg.
"""
from __future__ import annotations

import io
import shutil
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pyvista as pv  # noqa: E402
from PIL import Image  # noqa: E402

import make_v6_cells_3d as V  # noqa: E402

HERE, W, H, BAND, FPS = V.HERE, V.W, V.H, V.BAND, V.FPS
T1, T2, T3 = 5.0, 12.0, 21.0
STRIP = 250
FORKS_KB = np.sort(np.array(V.FORK, float) * 2.5)
ASSUMED = 730.0
ARM = 1700.0


def ease(t, a, b):
    x = np.clip((t - a) / (b - a), 0, 1)
    return x * x * (3 - 2 * x)


def chart(t):
    fig = plt.figure(figsize=(W / 100, (H - BAND - STRIP) / 100), dpi=100)
    ax = fig.add_axes([0.07, 0.24, 0.88, 0.66])
    x = np.linspace(0, ARM, 600)
    pop = 1 + (FORKS_KB[None, :] > x[:, None]).mean(axis=1)
    step = np.where(x < ASSUMED, 2.0, 1.0)
    g = ease(t, T2 + 0.6, T2 + 2.6)
    n = max(int(g * len(x)), 2)
    ax.plot(x[:n], pop[:n], color=V.TEAL, lw=4)
    a = ease(t, T2 + 2.8, T2 + 3.6)
    ax.plot(x, step, color=V.INK, lw=2.5, ls="--", alpha=a)
    b = ease(t, T2 + 4.0, T2 + 5.0)
    ax.fill_between(x, pop, step, where=x > ASSUMED, color=V.BERRY, alpha=0.30 * b, lw=0)
    ax.fill_between(x, pop, step, where=x < ASSUMED, color=V.TEAL, alpha=0.22 * b, lw=0)
    ax.text(ASSUMED + 45, 1.62, "more DNA here than\nthe analysis expects", color=V.BERRY, fontsize=15, fontweight="bold", alpha=b)
    ax.text(250, 1.2, "less DNA here than\nthe analysis expects", color=V.TEAL, fontsize=15, fontweight="bold", alpha=b)
    ax.text(ARM, 1.13, "all cells together", color=V.TEAL, fontsize=14, ha="right", alpha=min(1.0, g * 2))
    ax.text(ARM, 2.07, "assumed: one fork", color=V.INK, fontsize=14, ha="right", alpha=a)
    ax.set_xlim(-40, ARM + 30)
    ax.set_ylim(0.86, 2.22)
    ax.set_yticks([1, 2])
    ax.set_ylabel("DNA copies", fontsize=14, color=V.MUTED)
    ax.set_xlabel("distance from the origin (kb)", fontsize=14, color=V.MUTED)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=V.MUTED, labelsize=12)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=100)
    plt.close(fig)
    buf.seek(0)
    return np.array(Image.open(buf).convert("RGB"))


def main():
    ff = shutil.which("ffmpeg")
    assert ff, "ffmpeg not found on PATH"
    plt.rcParams["font.family"] = "Arial"
    order = np.argsort(V.FORK)
    six = [int(order[i]) for i in np.linspace(1, len(order) - 2, 6).round().astype(int)]
    mid = int(order[len(order) // 2])
    cells = {t: V.load(t) for t in set(six) | {mid}}
    frames = HERE / "_a2_frames"
    frames.mkdir(exist_ok=True)

    p1 = pv.Plotter(off_screen=True, window_size=(W, H - BAND))
    p1.set_background("white")
    V.add_cell(p1, cells[mid])
    p1.enable_anti_aliasing("ssaa")
    p6 = pv.Plotter(off_screen=True, window_size=(W, H - BAND), shape=(2, 3), border=False)
    p6.set_background("white")
    pr = pv.Plotter(off_screen=True, window_size=(W, STRIP), shape=(1, 6), border=False)
    pr.set_background("white")
    for k, t in enumerate(six):
        p6.subplot(k // 3, k % 3)
        V.add_cell(p6, cells[t], radius=0.2)
        pr.subplot(0, k)
        V.add_cell(pr, cells[t], radius=0.24)
    p6.enable_anti_aliasing("ssaa")
    pr.enable_anti_aliasing("ssaa")

    lab6 = [(40 + (k % 3) * (W // 3), BAND + 8 + (k // 3) * ((H - BAND) // 2), f"fork {cells[t]['kb']:.0f} kb from the origin", V.INK)
            for k, t in enumerate(six)]
    labr = [(18 + k * (W // 6), BAND + 4, f"fork at {cells[t]['kb']:.0f} kb", V.INK) for k, t in enumerate(six)]
    legend = [(980, 122, "■ copy 1 (replicated)", V.TEAL), (980, 148, "■ copy 2 (replicated)", V.BERRY), (980, 174, "■ not yet replicated", V.GREY),
              (1230, 122, "● origin", V.ORANGE), (1230, 148, "● fork", V.INK)]
    n = int(T3 * FPS)
    for k in range(n):
        t = k / FPS
        ang = 20 + 9.0 * t
        if t < T1:
            V.camera(p1, ang, 36.0)
            im = V.compose(p1.screenshot(return_img=True), "One model cell: a chromosome inferred from the real Hi-C data",
                           "Blue and pink: the two copies of the DNA already replicated. Grey: not yet replicated.", legend)
        elif t < T2:
            for j in range(6):
                p6.subplot(j // 3, j % 3)
                V.camera(p6, ang + 25 * j, 58.0)
            im = V.compose(p6.screenshot(return_img=True), "Cells are not synchronised: the fork is somewhere else in each",
                           "The standard analysis assumes one fork position for all of them.", lab6)
        else:
            for j in range(6):
                pr.subplot(0, j)
                V.camera(pr, ang + 25 * j, 64.0)
            top = pr.screenshot(return_img=True)
            both = np.vstack([top[:, :, :3], chart(t)])
            im = V.compose(both, "Averaged over cells, the fork is a ramp, not a step",
                           "Analysed as one step, DNA near the fork is miscounted, and that shows up as compaction.", labr)
        im.save(frames / f"f{k:04d}.png")
        if k in (int(8.0 * FPS), int(19.5 * FPS)):
            im.save(HERE / f"A2_key_{int(t):02d}s.png")
    im.save(HERE / "A2_cells_poster.png")
    out = HERE / "A2_cells.mp4"
    subprocess.run([ff, "-y", "-loglevel", "error", "-framerate", str(FPS), "-i", str(frames / "f%04d.png"), "-c:v", "libx264",
                    "-pix_fmt", "yuv420p", "-crf", "19", "-preset", "medium", str(out)], check=True)
    shutil.rmtree(frames)
    print("wrote", out.name, out.stat().st_size, "bytes;", n, "frames")


if __name__ == "__main__":
    main()
