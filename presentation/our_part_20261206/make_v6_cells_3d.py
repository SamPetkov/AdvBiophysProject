"""V6: the real 3D chromosome configurations behind our result, as a 22 s video. Our work, 6 Dec 2026.

Every polymer shown is an actual configuration from our run infS_REAL_30__s1: the authors' inference code on the real
30-min Hi-C map, with one fork per thread (30 threads, measured fork spread). Files: configs_REAL_30_s1/
configuration_ring_119_<thread>.txt (whole chromosome, 1620 monomers of 2.5 kb on a lattice) and
configuration_strand_119_<thread>.txt (the second copy of the replicated part). The replicated arc of each thread
is ori +/- its fork-table entry (tm4b_manifest.json). For display only, the lattice paths are smoothed with a
5-monomer moving average. Numbers in the last caption are read from tm4_compare.json and tm4b_compare.json.

Output: V6_cells_3d.mp4 (1440x810, 24 fps, H.264) and V6_poster.png. Needs pyvista, Pillow, ffmpeg on PATH.
"""
from __future__ import annotations

import json
import pathlib
import shutil
import subprocess

import numpy as np
import pyvista as pv
from PIL import Image, ImageDraw, ImageFont

HERE = pathlib.Path(__file__).resolve().parent
REV = HERE.parents[1] / "analysis/review_teammate_supercoiling_20261205"
CFG = HERE / "configs_REAL_30_s1"
TEAL, BERRY, GREY, ORANGE, INK, MUTED = "#0F7AA8", "#B8336A", "#A9B3B8", "#C77D14", "#1F2328", "#5B6470"
N, ORI, STEP = 1620, 1220, 119
W, H, BAND = 1440, 810, 110
FPS, T1, T2, T3 = 24, 7.0, 16.0, 22.0
MINUS = "−"

FORK = json.loads((REV / "tm4b/tm4b_manifest.json").read_text())["runs"]["infS_REAL_30"]["fork_table"]
C = json.loads((REV / "tm4b/results/tm4b_compare.json").read_text(encoding="utf-8"))
C4 = json.loads((REV / "tm4/results/tm4_compare.json").read_text(encoding="utf-8"))
KS = [f"{t}|near|{a}" for t in (30, 45) for a in ("right", "left")]
ONE = [C4["contrasts"]["infB_spread"][k] for k in KS]
DA = [C["contrasts"]["REAL"][k]["mean"] - C["contrasts"]["NOMECH"][k]["mean"] for k in KS]
DB = [C["contrasts"]["REAL"][k.replace("near", "behind")]["mean"] - C["contrasts"]["NOMECH"][k.replace("near", "behind")]["mean"] for k in KS]


def smooth(p, k=5):
    if len(p) < k + 2:
        return p
    q = np.vstack([np.repeat(p[:1], k // 2, 0), p, np.repeat(p[-1:], k // 2, 0)])
    ker = np.ones(k) / k
    return np.column_stack([np.convolve(q[:, i], ker, mode="valid") for i in range(3)])


def tube(points, radius):
    return pv.Spline(points, max(len(points) * 3, 8)).tube(radius=radius, n_sides=12)


def load(thread):
    r = np.loadtxt(CFG / f"configuration_ring_{STEP}_{thread}.txt")
    s = np.loadtxt(CFG / f"configuration_strand_{STEP}_{thread}.txt")
    L = int(FORK[thread])
    rep = (ORI + np.arange(-L, L + 1)) % N                      # replicated arc, through ori
    unrep = (ORI + np.arange(L, N - L + 1)) % N                 # the rest, fork to fork
    strand = s[rep].copy()
    bad = np.flatnonzero(np.abs(strand).sum(1) == 0)            # a (0,0,0) entry cannot be told from "unset"
    for b in bad:
        if 0 < b < len(strand) - 1:
            strand[b] = 0.5 * (strand[b - 1] + strand[b + 1])
    strand[0], strand[-1] = r[rep[0]], r[rep[-1]]               # the copies meet at the forks
    c = r.mean(0)
    return dict(L=L, kb=L * 2.5, grey=smooth(r[unrep] - c), teal=smooth(r[rep] - c), berry=smooth(strand - c),
                forks=(r[rep[[0, -1]]] - c), oris=np.array([r[ORI] - c, s[ORI] - c]))


def add_cell(pl, cell, radius=0.16):
    pl.add_mesh(tube(cell["grey"], radius), color=GREY, smooth_shading=True, specular=0.3)
    pl.add_mesh(tube(cell["teal"], radius * 1.15), color=TEAL, smooth_shading=True, specular=0.4)
    pl.add_mesh(tube(cell["berry"], radius * 1.15), color=BERRY, smooth_shading=True, specular=0.4)
    pl.add_mesh(pv.PolyData(cell["forks"]).glyph(geom=pv.Sphere(radius=0.42), scale=False, orient=False), color=INK, smooth_shading=True)
    pl.add_mesh(pv.PolyData(cell["oris"]).glyph(geom=pv.Sphere(radius=0.5), scale=False, orient=False), color=ORANGE, smooth_shading=True)


def camera(pl, angle, dist=46.0):
    a = np.deg2rad(angle)
    pl.camera.position = (dist * np.cos(a), dist * np.sin(a), 0.0)
    pl.camera.focal_point = (0.0, 0.0, 0.0)
    pl.camera.up = (-np.sin(a), np.cos(a), 0.0)                # long axis (z) horizontal on screen
    pl.camera.view_angle = 30.0


def font(size, bold=False):
    for name in (("arialbd.ttf" if bold else "arial.ttf"), "DejaVuSans.ttf"):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default()


def compose(img3d, caption, sub, labels=None, extra=None):
    canvas = Image.new("RGB", (W, H), "white")
    canvas.paste(Image.fromarray(img3d), (0, BAND))
    d = ImageDraw.Draw(canvas)
    d.text((56, 26), caption, fill=INK, font=font(32, True))
    d.text((56, 72), sub, fill=MUTED, font=font(19))
    for (x, y, s, col) in labels or []:
        d.text((x, y), s, fill=col, font=font(19, True))
    for (x, y, s, col, size) in extra or []:
        d.text((x, y), s, fill=col, font=font(size, True))
    d.text((56, H - 30), "Real configurations from our run of the authors' inference code on the 30-min Hi-C map (Harju, Messelink et al., bioRxiv "
           "10.1101/2025.04.03.647011); lattice paths smoothed for display.", fill=MUTED, font=font(13))
    return canvas


def n1(v, plus=False):
    return (f"{v:+.1f}" if plus else f"{v:.1f}").replace("-", MINUS)


def main():
    ff = shutil.which("ffmpeg")
    assert ff, "ffmpeg not found on PATH"
    order = np.argsort(FORK)
    six = [int(order[i]) for i in np.linspace(1, len(order) - 2, 6).round().astype(int)]
    cells = {t: load(t) for t in set(six) | {int(order[len(order) // 2])}}
    mid = int(order[len(order) // 2])
    frames = HERE / "_v6_frames"
    frames.mkdir(exist_ok=True)

    p1 = pv.Plotter(off_screen=True, window_size=(W, H - BAND))
    p1.set_background("white")
    add_cell(p1, cells[mid])
    p1.enable_anti_aliasing("ssaa")
    p6 = pv.Plotter(off_screen=True, window_size=(W, H - BAND), shape=(2, 3), border=False)
    p6.set_background("white")
    for k, t in enumerate(six):
        p6.subplot(k // 3, k % 3)
        add_cell(p6, cells[t], radius=0.2)
    p6.enable_anti_aliasing("ssaa")

    lab6 = []
    for k, t in enumerate(six):
        x = 40 + (k % 3) * (W // 3)
        y = BAND + 8 + (k // 3) * ((H - BAND) // 2)
        lab6.append((x, y, f"fork at {cells[t]['kb']:.0f} kb from ori", INK))
    legend = [(980, 122, "■ copy 1 (replicated)", TEAL), (980, 148, "■ copy 2 (replicated)", BERRY), (980, 174, "■ not yet replicated", GREY),
              (1230, 122, "● ori", ORANGE), (1230, 148, "● fork", INK)]
    one_txt = f"{n1(max(ONE))} to {n1(min(ONE))} pp"
    n = int(T3 * FPS)
    for k in range(n):
        t = k / FPS
        ang = 20 + 9.0 * t
        if t < T1:
            camera(p1, ang, 36.0)
            img = p1.screenshot(return_img=True)
            im = compose(img, "One model cell: a 3D chromosome inferred from the real Hi-C map",
                         f"30 min after the start of replication. In this cell the forks are {cells[mid]['kb']:.0f} kb from the origin.", legend)
        else:
            for j in range(6):
                p6.subplot(j // 3, j % 3)
                camera(p6, ang + 25 * j, 58.0)
            img = p6.screenshot(return_img=True)
            if t < T2:
                im = compose(img, "Six model cells of the same sample: the fork is somewhere else in each",
                             "The standard analysis assumes ONE fork position for all of them (730 kb).", lab6)
            else:
                im = compose(img, "Modelling each cell's own fork changes the result",
                             f"One fork assumed: {one_txt} of apparent compaction ahead of the fork, from maps with no mechanics.", lab6,
                             [(56, H - 96, f"Each cell's own fork, real maps:   ahead of the fork {n1(min(DA), True)} to {n1(max(DA), True)} pp   |   "
                               f"behind the fork {n1(min(DB), True)} to {n1(max(DB), True)} pp  (vs no-mechanics reference)", TEAL, 22)])
        im.save(frames / f"f{k:04d}.png")
        if k in (int(3.0 * FPS), int(11.0 * FPS)):
            im.save(HERE / f"V6_key_{int(t):02d}s.png")
    im.save(HERE / "V6_poster.png")
    out = HERE / "V6_cells_3d.mp4"
    subprocess.run([ff, "-y", "-loglevel", "error", "-framerate", str(FPS), "-i", str(frames / "f%04d.png"), "-c:v", "libx264",
                    "-pix_fmt", "yuv420p", "-crf", "19", "-preset", "medium", str(out)], check=True)
    shutil.rmtree(frames)
    print("wrote", out.name, out.stat().st_size, "bytes;", n, "frames; cells (thread: fork kb):", {t: cells[t]["kb"] for t in six}, "single:", mid)


if __name__ == "__main__":
    main()
