"""One slide: questions and answers on the fork-spread hypothesis, with the evidence for each answer.
Numbers are read from tm4_compare.json and tm4b_compare.json; the references were checked online on 7 Dec 2026
(existence and abstract only). usage: python build_qa_slide.py     Our work.
"""
import numpy as np
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.util import Inches, Pt

import build_our_part as B

C, C4, HERE = B.C, B.C4, B.HERE
M = "−"
KS = [f"{t}|near|{a}" for t in (30, 45) for a in ("right", "left")]
ONE = [C4["contrasts"]["infB_spread"][k] for k in KS]
DA = [C["contrasts"]["REAL"][k]["mean"] - C["contrasts"]["NOMECH"][k]["mean"] for k in KS]
DB = [C["contrasts"]["REAL"][k.replace("near", "behind")]["mean"] - C["contrasts"]["NOMECH"][k.replace("near", "behind")]["mean"] for k in KS]


def f(v, plus=False):
    return (f"{v:+.1f}" if plus else f"{v:.1f}").replace("-", M)


ROWS = [
    ("Question", "Answer", "Evidence"),
    ("Are the cells not synchronised?",
     "Synchrony selects cells at the same stage, not the same minute. A fork spread of 220 kb is about 8 min of scatter in start time "
     "at 27.5 kb/min.",
     "Copy-number profile of the data; Schrader & Shapiro 2015; Lin et al. 2010"),
    ("Why would spread look like compaction?",
     "A population shows a copy-number ramp, not a step. Read as one step, the extra copies ahead of the fork give extra contacts "
     "(looks shorter); the missing copies behind give fewer (looks longer).",
     "Sueoka & Yoshikawa 1965; Nagano et al. 2013"),
    ("Is the effect large enough?",
     f"Maps with no mechanics, the authors' code, one fork assumed: {f(max(ONE))} to {f(min(ONE))} pp ahead of the fork. The paper reports {M}5.4 %.",
     "Our runs of the code of ref. [3] (20 runs)"),
    ("What happens when it is corrected?",
     f"Each model cell given its own fork, real maps: {f(min(DA), True)} to {f(max(DA), True)} pp ahead beyond the no-mechanics reference; "
     f"{f(min(DB), True)} to {f(max(DB), True)} pp behind remain.",
     "Our runs (30 runs, 3 seeds each)"),
    ("What does it not show?",
     "That the compaction is absent: it is not required by the data. The corrected fit is worse near the diagonal, and known springs "
     "are not recovered, so mechanisms cannot be ranked.",
     "Positive control, supplementary"),
]
REFS = ("Sueoka & Yoshikawa, Genetics 52, 747 (1965) · Schrader & Shapiro, J. Vis. Exp. 98, e52633 (2015) · Lin, Crosson & Scherer, Mol. Syst. Biol. 6, 445 (2010) · "
        "Nagano et al., Nature 502, 59 (2013) · [3] Harju, Messelink et al., bioRxiv 10.1101/2025.04.03.647011. The 220 kb spread is our fit, not a literature value.")


def main():
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    s = prs.slides.add_slide(prs.slide_layouts[6])
    B.text(s, 0.58, 0.4, 12.2, 0.8, "The fork-spread hypothesis: questions and answers", size=32, bold=True)
    tbl = s.shapes.add_table(len(ROWS), 3, Inches(0.58), Inches(1.35), Inches(12.2), Inches(5.2)).table
    for j, w in enumerate((3.0, 6.5, 2.7)):
        tbl.columns[j].width = Inches(w)
    for i, r in enumerate(ROWS):
        for j, v in enumerate(r):
            c = tbl.cell(i, j)
            c.text = v
            ft = c.text_frame.paragraphs[0].runs[0].font
            ft.size, ft.name, ft.bold = Pt(14), "Arial", (i == 0 or j == 0)
            ft.color.rgb = RGBColor.from_string((B.MUTED if (j == 2 and i > 0) else B.INK).lstrip("#"))
            c.fill.background()
    B.text(s, 0.58, 6.75, 12.2, 0.6, REFS, size=11, color=B.MUTED)
    s.notes_slide.notes_text_frame.text = ("Backup for questions. Each answer is one sentence; the evidence column says where it comes from. "
                                           "References were checked for existence and abstract, not read in full.")
    prs.save(HERE / "Our_QA_slide_20261207.pptx")
    print("saved; one-fork", np.round(ONE, 1), "ahead", np.round(DA, 1), "behind", np.round(DB, 1))


if __name__ == "__main__":
    main()
