"""Our part of the team deck, version 2 (order asked for on 6 Dec evening): first the mechanisms we tested, then the
best result. Main slides 12-14, then supplementary slides (positive control, full scorecard, status table, sources).
Reuses the figure and slide helpers of build_our_part.py; all numbers come from tm4_compare.json and tm4b_compare.json.
usage: python build_our_part_v2.py     Our work, 6 Dec 2026.
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from pptx import Presentation  # noqa: E402
from pptx.dml.color import RGBColor  # noqa: E402
from pptx.util import Inches, Pt  # noqa: E402

import build_our_part as B  # noqa: E402

HERE, REV, C, C4 = B.HERE, B.REV, B.C, B.C4
MINUS = "−"
CITE = "Paper: Harju, Messelink et al., bioRxiv 10.1101/2025.04.03.647011 (ref. [3]). "
ROWS = [("infM_TM4PLAT", "+5 % on all replicated DNA", B.TEAL),
        ("infM_TM4NAP16", "NAP eviction behind, 16-min reload", B.TEAL),
        ("infM_TM4SCLNPLATGLOB", "broad supercoiling + plateau + global", B.BERRY),
        ("infM_TM4SC10", "supercoiling ahead, 10-kb domains (teammates)", B.BERRY),
        ("infM_TM4SCLN", "supercoiling ahead, broad domain sizes", B.BERRY),
        ("infM_TM4SCLNNAP16", "broad supercoiling + NAP eviction", B.BERRY),
        ("infM_TM4N1", "authors' own springs (control)", B.ORANGE),
        ("infM_TM4SC100", "supercoiling ahead, 100-kb domains", B.BERRY),
        ("infM_TM4PULL", "+10 % on one sister (ori pulling)", B.TEAL),
        ("infM_TM4GLOB", "global compaction only", B.GREY),
        ("infB_spread", "NO mechanics at all", B.INK)]


def fig_mechanisms():
    v = [C4["verdict"][r]["n_within"] for r, _, _ in ROWS]
    fig, ax = plt.subplots(figsize=(8.6, 5.0))
    y = np.arange(len(ROWS))[::-1]
    ax.barh(y, v, 0.62, color=[c for _, _, c in ROWS])
    for yy, n, (_, name, c) in zip(y, v, ROWS):
        ax.text(n + 0.12, yy, f"{n} of 8", va="center", fontsize=13, fontweight="bold", color=B.INK)
    ax.axvline(8, color=B.ORANGE, lw=1.5, ls="--")
    ax.text(7.9, y[0] + 0.75, "needed: 8 of 8", color=B.ORANGE, ha="right", va="bottom", fontsize=13, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels([n for _, n, _ in ROWS], fontsize=13)
    for lab, (_, _, c) in zip(ax.get_yticklabels(), ROWS):
        lab.set_color(B.INK)
    ax.get_yticklabels()[-1].set_fontweight("bold")
    ax.set_xlim(0, 8.6)
    ax.set_ylim(-0.6, len(ROWS) + 0.1)
    ax.set_xlabel("contrasts within 3 pp of the real maps")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.tight_layout()
    fig.savefig(HERE / "fig_s12_mechanisms.png", dpi=220)
    plt.close(fig)
    return dict(zip([r for r, _, _ in ROWS], v))


def fmt(x):
    return f"{x:+.1f}".replace("-", MINUS)


def main():
    score = fig_mechanisms()
    one, aware = B.fig_artefact()
    real = B.fig_real()
    tr, m, se = B.fig_power()
    n = C["noise"]
    d, _ = real["near"]
    db, _ = real["behind"]
    best = max(score[r] for r in score if r != "infB_spread")
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    B.slide(prs, "We tested ten candidate mechanisms through the authors' inference; none reproduces the real maps",
            "fig_s12_mechanisms.png", (0.5, 1.7, 8.3),
            ["Each mechanism was put into synthetic Hi-C maps and analysed with the authors' unmodified code.",
             f"Best: +5 % on replicated DNA, {best} of 8. No mechanics at all: {score['infB_spread']} of 8.",
             "The authors' own springs come back as 0 to 2 pp. The method cannot rank mechanisms."],
            (9.0, 1.9, 3.9, 4.6),
            CITE + "Contrasts: 40-kb distance near the fork minus far ahead, ahead and behind, two arms, 30 and 45 min. "
            "Single runs; candidates differ from each other by 1.4 to 4.1 pp.",
            "About 35 s. We took supercoiling, NAP eviction, pulling on one sister, global compaction and the authors' own springs, put each one "
            "into synthetic maps and ran the authors' code. None matches the real maps on all eight contrasts; the best gets five, and a map "
            "with no mechanics gets two. So the method cannot tell them apart. Why?")
    B.slide(prs, "Assuming one fork creates apparent compaction ahead of it in maps with no mechanics",
            "fig_s12_artefact.png", (0.6, 1.75, 7.4),
            ["Cells are not synchronised: fork positions differ between cells by about 220 kb (SD).",
             "The authors' inference assumes one fork per time point.",
             ("With no mechanics in the maps it returns " + f"{one[0]:.1f} to {one[3]:.1f}".replace("-", MINUS) + " pp ahead of the fork. "
              "Given the measured spread: " + f"{aware[0]:.1f} to {aware[2]:.1f}".replace("-", MINUS) + " pp.")],
            (8.3, 1.9, 4.5, 4.6),
            CITE + "Synthetic Gaussian-polymer maps with measured fork spread; band 25–105 kb ahead of the fork minus band 195–305 kb. "
            "One-fork runs: 1 per bar (analysis windows differ by up to 1.6 pp). Spread-given runs: 3 per bar, ± SE.",
            "About 40 s. Cells are not synchronised; the inference assumes one fork. A map with no mechanics, analysed that way, shows "
            "5 to 8 points of apparent compaction ahead of the fork, the size the paper reports. Given the measured spread it goes away at "
            "30 min and shrinks to 1 to 2 points at 45 min.")
    B.slide(prs, "With the fork spread modelled, real maps match the reference ahead and exceed it by 4 pp behind",
            "fig_s13_real.png", (0.6, 1.8, 8.3),
            ["Ahead of the fork the real maps equal the no-mechanics reference: " + fmt(min(d)) + " to " + fmt(max(d)) + " pp.",
             "Behind the fork they stay " + fmt(min(db)) + " to " + fmt(max(db)) + " pp above it, at both times and on both arms.",
             "Open: what the behind-fork excess is. Next step: a fork-relative inference or single-cell data."],
            (9.1, 1.9, 3.8, 4.6),
            "Authors' inference with one fork per thread (30 threads, measured spread), real processed Hi-C maps against no-mechanics "
            "synthetic maps; 3 runs each, ± SE of the difference. Reference: Gaussian polymer. The spread-aware fit is worse near the "
            "diagonal than the one-fork fit (real maps 0.21–0.24 vs 0.12–0.14).",
            "About 40 s. Same analysis on the real maps. Ahead of the fork nothing is left beyond the reference; behind the fork about 4 "
            "points more extension than the reference remain, unexplained. The compaction ahead is not required by the data once "
            "cell-to-cell spread is modelled. Separating mechanics from spread needs a fork-relative inference or single-cell data.")

    B.slide(prs, "Supplementary: the inference does not recover the authors' own springs",
            "fig_s14_power.png", (0.6, 1.75, 7.4),
            ["Positive control: springs in every cell (" + fmt(tr[0]) + " pp ahead, " + fmt(tr[2]) + " pp behind).",
             "Recovered, with the fork spread given: " + ", ".join(fmt(x) for x in m) + f" pp. Seed noise is {n['median_sd_pp']:.1f} pp.",
             "Likely reason, read in the code: one energy matrix in genomic coordinates is shared by all forks."],
            (8.3, 1.8, 4.5, 4.8),
            "Springs minus no mechanics, arm average, 3 runs each, ± SE. Decision rule fixed before the runs (right sign, ≥ 2 SE, "
            "≥ half the truth): 0 of 4.", None)
    s = B.slide(prs, "Supplementary: ten candidate mechanisms after the one-fork inference", None, None, None, None,
                "Grey lines: the same inference on the real maps (two arms); band: within 3 pp. [k/8]: contrasts within 3 pp. Single runs; "
                "half-differences between analysis windows of one run reach 2.4 pp.")
    s.shapes.add_picture(str(REV / "tm4/results/tm4_scorecard.png"), Inches(0.6), Inches(1.6), width=Inches(12.1))
    s = B.slide(prs, "Supplementary: what we checked, and what is not established", None, None, None, None, None)
    rows = [("Check", "Result", "Status"),
            ("Supercoiling model, 10-kb domains", "reproduced; about −1.3 % over 0–100 kb vs −5.4 % measured (40-kb distance)", "our audit"),
            ("Gyrase-to-fork ratio", "fitted (about 6 gyrases; literature 12 for another bacterium)", "to disclose"),
            ("Domain sampling p(L)", "a moving fork samples domains by length: remaining length is exponential, not E1", "analytic"),
            ("Broad domain sizes", "reach −5.4 % only if few gyrases serve each long domain", "conditional"),
            ("Global compaction far ahead", "−2.8 %, −1.6 %, +0.5 % at 30, 45, 60 min", "deposited profiles"),
            ("Sister cohesion time ×0.25 / ×4", "behind-fork level shifts by +0.7 to +2.4 / −1.2 to +0.4 pp (real: +7 at 30 min, +3 to +4 at 45)", "single runs"),
            ("Precatenanes (toy Monte Carlo)", "compacts at zero tension; sign reverses under 0.1–0.5 pN", "not equilibrated"),
            ("Why the inference has no power", "one energy matrix shared by all forks in the code", "likely, not proven")]
    tbl = s.shapes.add_table(len(rows), 3, Inches(0.6), Inches(1.7), Inches(12.1), Inches(4.9)).table
    for j, w in enumerate((3.6, 6.4, 2.1)):
        tbl.columns[j].width = Inches(w)
    for i, r in enumerate(rows):
        for j, v in enumerate(r):
            c = tbl.cell(i, j)
            c.text = v
            f = c.text_frame.paragraphs[0].runs[0].font
            f.size, f.name, f.bold = Pt(14), "Arial", (i == 0 or j == 0)
            f.color.rgb = RGBColor.from_string(B.INK.lstrip("#"))
            c.fill.background()
    s = B.slide(prs, "Supplementary: sources and methods for our three slides", None, None, None, None, None)
    B.text(s, 0.6, 1.8, 12.1, 4.8,
           ["Data and code analysed: the processed Hi-C maps, deposited MaxEnt profiles and inference code released with ref. [3] "
            "(Harju, Messelink et al., bioRxiv 10.1101/2025.04.03.647011). The inference code was run unmodified.",
            "Synthetic maps: Gaussian polymer network, cell population with the fork spread measured from the copy-number profile "
            "(SD about 220 kb), sister cohesion; one mechanism added per map.",
            "One-fork analysis: the authors' default (20 runs). Spread-aware analysis: their per-thread fork table, 30 threads "
            "(30 runs: 5 inputs, 30 and 45 min, 3 seeds). Decision rules were written down before the runs.",
            "Readout: 40-kb distance relative to t = 0; band 25–105 kb ahead of the fork and band 40–300 kb behind it, each minus the "
            "band 195–305 kb ahead.",
            "All scripts, run outputs and the decision rules: github.com/SamPetkov/AdvBiophysProject, folder "
            "analysis/review_teammate_supercoiling_20261205."],
           size=16, space=12)
    prs.save(HERE / "Our_part_slides_12-14_v2_20261206.pptx")
    print("saved v2; scores", score)


if __name__ == "__main__":
    main()
