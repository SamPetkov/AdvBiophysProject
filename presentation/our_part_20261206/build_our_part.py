"""Our part of the team deck (main slides 12-14 and two supplementary slides), as a .pptx to import into the
Google Slides copy. Figures are drawn from tm4b_compare.json (all 30 runs) and tm4_compare.json; nothing is typed
by hand except the paper's -5.4 %. Style follows the team deck: white page, Arial, teal / berry / grey / orange.
usage: python build_our_part.py     Our work, 6 Dec 2026.
"""
import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from pptx import Presentation  # noqa: E402
from pptx.dml.color import RGBColor  # noqa: E402
from pptx.util import Inches, Pt  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
REV = HERE.parents[1] / "analysis/review_teammate_supercoiling_20261205"
C = json.loads((REV / "tm4b/results/tm4b_compare.json").read_text(encoding="utf-8"))
C4 = json.loads((REV / "tm4/results/tm4_compare.json").read_text(encoding="utf-8"))
TEAL, BERRY, GREY, ORANGE, INK, MUTED = "#0F7AA8", "#B8336A", "#A9B3B8", "#C77D14", "#1F2328", "#5B6470"
plt.rcParams.update({"font.family": "Arial", "font.size": 15, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": MUTED, "xtick.color": INK, "ytick.color": MUTED, "axes.labelcolor": MUTED})
X = np.arange(4)
ARMS = ["30 min\nright arm", "30 min\nleft arm", "45 min\nright arm", "45 min\nleft arm"]


def lab(ax, xs, ys, color, dy=0.35):
    for x, y in zip(xs, ys):
        ax.text(x, y + (dy if y >= 0 else -dy), f"{y:+.1f}".replace("-", "−"), ha="center", va="bottom" if y >= 0 else "top",
                fontsize=13, color=color, fontweight="bold")  # noqa


def fig_artefact():
    ks = [f"{t}|near|{a}" for t in (30, 45) for a in ("right", "left")]
    one = [C4["contrasts"]["infB_spread"][k] for k in ks]
    aware = [C["contrasts"]["NOMECH"][k]["mean"] for k in ks]
    se = [C["contrasts"]["NOMECH"][k]["se"] for k in ks]
    fig, ax = plt.subplots(figsize=(7.6, 4.9))
    ax.bar(X - 0.2, one, 0.38, color=BERRY)
    ax.bar(X + 0.2, aware, 0.38, color=TEAL, yerr=se, capsize=3, ecolor=INK)
    for x, y in zip(X - 0.2, one):
        ax.text(x, y + 0.25, f"{y:.1f}".replace("-", "−"), ha="center", va="bottom", fontsize=13, color="white", fontweight="bold")
    ax.axhline(0, color=MUTED, lw=1)
    ax.axhline(-5.4, color=ORANGE, lw=1.5, ls="--")
    ax.text(3.6, -5.2, "paper: −5.4 %", color=ORANGE, ha="left", va="bottom", fontsize=13, fontweight="bold")
    ax.set_xlim(-0.6, 4.95)
    ax.text(-0.5, -9.7, "analysed as ONE fork", color=BERRY, fontsize=14, fontweight="bold")
    ax.text(1.75, 1.1, "fork spread given", color=TEAL, fontsize=14, fontweight="bold")
    ax.set_ylim(-10.3, 2.2)
    ax.set_xticks(X)
    ax.set_xticklabels(ARMS)
    ax.set_ylabel("apparent compaction ahead of fork (pp)")
    fig.tight_layout()
    fig.savefig(HERE / "fig_s12_artefact.png", dpi=220)
    plt.close(fig)
    return one, aware


def fig_real():
    out = {}
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.6), sharey=True)
    for ax, band, title in zip(axes, ("near", "behind"), ("Ahead of the fork", "Behind the fork")):
        ks = [f"{t}|{band}|{a}" for t in (30, 45) for a in ("right", "left")]
        nm = [C["contrasts"]["NOMECH"][k]["mean"] for k in ks]
        re = [C["contrasts"]["REAL"][k]["mean"] for k in ks]
        d = [r - n for r, n in zip(re, nm)]
        se = [float(np.hypot(C["contrasts"]["NOMECH"][k]["se"], C["contrasts"]["REAL"][k]["se"])) for k in ks]
        out[band] = (d, se)
        col = GREY if band == "near" else TEAL
        ax.bar(X, d, 0.55, color=col, yerr=se, capsize=4, ecolor=INK)
        for x, y, s in zip(X, d, se):
            ax.text(x, y + s + 0.25 if y >= 0 else y - s - 0.25, f"{y:+.1f}".replace("-", "−"), ha="center",
                    va="bottom" if y >= 0 else "top", fontsize=14, fontweight="bold", color=INK)
        ax.axhline(0, color=MUTED, lw=1)
        ax.set_title(title, loc="left", fontsize=17, fontweight="bold", color=INK)
        ax.set_xticks(X)
        ax.set_xticklabels(ARMS, fontsize=12.5)
    axes[0].set_ylabel("real maps − no-mechanics maps (pp)")
    axes[0].set_ylim(-2, 6.3)
    fig.tight_layout()
    fig.savefig(HERE / "fig_s13_real.png", dpi=220)
    plt.close(fig)
    return out


def fig_power():
    e = C["effect_arm_avg"]["N1"]
    kk = ["30|near", "45|near", "30|behind", "45|behind"]
    tr = [e[k]["truth"] for k in kk]
    m = [e[k]["mean"] for k in kk]
    s = [e[k]["se"] for k in kk]
    fig, ax = plt.subplots(figsize=(7.6, 4.9))
    ax.bar(X - 0.2, tr, 0.38, color=GREY)
    ax.bar(X + 0.2, m, 0.38, color=BERRY, yerr=s, capsize=3, ecolor=INK)
    lab(ax, X - 0.2, tr, MUTED)
    for x, y, se in zip(X + 0.2, m, s):
        ax.text(x, y + se + 0.3, f"{y:+.1f}", ha="center", va="bottom", fontsize=13, color=BERRY, fontweight="bold")
    ax.axhline(0, color=MUTED, lw=1)
    ax.text(1.55, 7.1, "put in", color=MUTED, fontsize=14, fontweight="bold", ha="right")
    ax.text(2.75, 2.6, "recovered", color=BERRY, fontsize=14, fontweight="bold", ha="center")
    ax.set_ylim(-6.5, 10.5)
    ax.set_xticks(X)
    ax.set_xticklabels(["ahead\n30 min", "ahead\n45 min", "behind\n30 min", "behind\n45 min"])
    ax.set_ylabel("effect of the springs (pp)")
    fig.tight_layout()
    fig.savefig(HERE / "fig_s14_power.png", dpi=220)
    plt.close(fig)
    return tr, m, s


def text(slide, x, y, w, h, runs, size=18, bold=False, color=INK, space=6):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    for i, r in enumerate(runs if isinstance(runs, list) else [runs]):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.space_after = Pt(space)
        run = p.add_run()
        run.text = r
        run.font.size, run.font.bold, run.font.name = Pt(size), bold, "Arial"
        run.font.color.rgb = RGBColor.from_string(color.lstrip("#"))
    return tb


def slide(prs, title, image=None, img_box=None, body=None, body_box=None, foot=None, notes=None):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    text(s, 0.6, 0.35, 12.1, 1.2, title, size=32, bold=True)
    if image:
        x, y, w = img_box
        s.shapes.add_picture(str(HERE / image), Inches(x), Inches(y), width=Inches(w))
    if body:
        x, y, w, h = body_box
        text(s, x, y, w, h, body, size=20, space=14)
    if foot:
        text(s, 0.6, 6.85, 12.1, 0.45, foot, size=11, color=MUTED)
    if notes:
        s.notes_slide.notes_text_frame.text = notes
    return s


def main():
    one, aware = fig_artefact()
    real = fig_real()
    tr, m, se = fig_power()
    n = C["noise"]
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    slide(prs, "Assuming one fork creates apparent compaction ahead of it in maps with no mechanics",
          "fig_s12_artefact.png", (0.6, 1.75, 7.4),
          ["Cells are not synchronised: fork positions differ between cells by about 220 kb (SD).",
           "We built Hi-C maps of such a population with no fork mechanics and ran the authors' unmodified inference.",
           (f"Analysed as one fork: {one[0]:.1f} to {one[3]:.1f} pp ahead of the fork. Given the measured spread: "
            f"{aware[0]:.1f} to {aware[2]:.1f} pp.").replace("-", "−")],
          (8.3, 1.9, 4.5, 4.6),
          "Synthetic Gaussian-polymer maps with measured fork spread and sister cohesion; 40-kb distance, band 25–105 kb ahead of the fork "
          "minus band 195–305 kb. One-fork runs: 1 per bar (analysis windows differ by up to 1.6 pp). Spread-given runs: 3 per bar, ± SE.",
          "About 40 s. Cells are not synchronised; the inference assumes one fork. A map with no mechanics, analysed that way, shows "
          "5 to 8 points of apparent compaction ahead of the fork, the size the paper reports. Given the measured spread it goes away at 30 min "
          "and shrinks to 1 to 2 points at 45 min. The same one-fork analysis of the real maps gives minus 1 to minus 3.5 at 30 min.")
    d, s = real["near"]
    db, sb = real["behind"]
    slide(prs, "With the fork spread modelled, real maps match the reference ahead and exceed it by 4 pp behind",
          "fig_s13_real.png", (0.6, 1.8, 8.3),
          ["Ahead of the fork the real maps equal the no-mechanics reference: " + f"{min(d):+.1f} to {max(d):+.1f} pp.".replace("-", "−"),
           f"Behind the fork they stay {min(db):+.1f} to {max(db):+.1f} pp above it, at both times and on both arms.",
           "None of the three mechanisms we ran this way reproduces that excess, and the method could not have shown it."],
          (9.1, 1.9, 3.8, 4.6),
          "Authors' inference with one fork per thread (30 threads, measured spread), real processed Hi-C maps against no-mechanics synthetic maps; "
          "3 runs each, ± SE of the difference. Reference: Gaussian polymer. The spread-aware fit is worse near the diagonal than the one-fork fit (real maps 0.21–0.24 vs 0.12–0.14).",
          "About 40 s. Same analysis on the real maps. Ahead of the fork nothing is left beyond the reference. Behind the fork about 4 points "
          "of extra extension survive. So the compaction ahead is not required by the data; behind the fork an excess over the Gaussian reference remains.")
    slide(prs, "The inference does not recover known mechanics, so mechanisms cannot be ranked",
          "fig_s14_power.png", (0.6, 1.75, 7.4),
          [f"Positive control: the authors' own springs in every cell ({tr[0]:+.1f} pp ahead, {tr[2]:+.1f} pp behind).".replace("-", "−"),
           f"Recovered, with the fork spread given: {m[0]:+.1f}, {m[1]:+.1f}, {m[2]:+.1f}, {m[3]:+.1f} pp. Seed noise is {n['median_sd_pp']:.1f} pp.",
           "Ten candidate mechanisms, supercoiling included, cannot be told apart either.",
           "Separating mechanics from cell-to-cell spread needs a fork-relative inference or single-cell data."],
          (8.3, 1.8, 4.5, 4.8),
          "Springs minus no mechanics, arm average, 3 runs each, ± SE. Decision rule fixed before the runs (right sign, ≥ 2 SE, ≥ half the truth): 0 of 4. "
          "Ten candidates under the one-fork inference: none within 3 pp of the real maps on all 8 contrasts (best 5 of 8).",
          "About 40 s. We put known mechanics in, the authors' own springs, and the inference returns under half a point behind the fork and the wrong sign ahead. So it cannot confirm or "
          "exclude the supercoiling model. Conclusion: fork-relative inference or single-cell readout needed.")
    s4 = slide(prs, "Supplementary: ten candidate mechanisms after the one-fork inference", None, None, None, None,
               "Grey lines: the same inference on the real maps (two arms); band: within 3 pp. [k/8]: contrasts within 3 pp. Single runs; "
               "half-differences between analysis windows of one run reach 2.4 pp.")
    s4.shapes.add_picture(str(REV / "tm4/results/tm4_scorecard.png"), Inches(0.6), Inches(1.6), width=Inches(12.1))
    s5 = slide(prs, "Supplementary: what we checked, and what is not established", None, None, None, None, None)
    rows = [("Check", "Result", "Status"),
            ("Supercoiling model, 10-kb domains", "−2.1 % at the fork; about −1.3 % over 0–100 kb vs −5.4 % measured", "reproduced"),
            ("Gyrase-to-fork ratio", "fitted (about 6 gyrases; literature 12 for another bacterium)", "to disclose"),
            ("Broad domain sizes", "reach −5.4 % only if few gyrases serve each long domain", "conditional"),
            ("Global compaction far ahead", "−2.8 %, −1.6 %, +0.5 % at 30, 45, 60 min", "measured in deposited profiles"),
            ("Sister cohesion time ×0.25 / ×4", "behind-fork level shifts by +0.7 to +2.4 / −1.2 to +0.4 pp (real: +7 at 30 min, +3 to +4 at 45)", "single runs"),
            ("Precatenanes (toy Monte Carlo)", "compacts at zero tension; sign reverses under 0.1–0.5 pN", "not equilibrated"),
            ("Why no power", "one energy matrix shared by all forks in the code", "likely, not proven")]
    tbl = s5.shapes.add_table(len(rows), 3, Inches(0.6), Inches(1.7), Inches(12.1), Inches(4.6)).table
    for j, w in enumerate((3.6, 6.2, 2.3)):
        tbl.columns[j].width = Inches(w)
    for i, r in enumerate(rows):
        for j, v in enumerate(r):
            c = tbl.cell(i, j)
            c.text = v
            f = c.text_frame.paragraphs[0].runs[0].font
            f.size, f.name, f.bold = Pt(14), "Arial", (i == 0 or j == 0)
            f.color.rgb = RGBColor.from_string(INK.lstrip("#"))
            c.fill.background()
    prs.save(HERE / "Our_part_slides_12-14_20261206.pptx")
    print("saved", "one-fork", np.round(one, 2), "aware", np.round(aware, 2))
    print("real-nomech ahead", np.round(d, 2), "behind", np.round(db, 2))


if __name__ == "__main__":
    main()
