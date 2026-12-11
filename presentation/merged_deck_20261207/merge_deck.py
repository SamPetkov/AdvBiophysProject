"""Merge the team's live deck with our slides from the working copy, fix small mistakes. 7 Dec 2026.
Inputs (PowerPoint exports of the two Google decks): live.pptx (Slides_Harju) and copy.pptx (working copy).
Output: Slides_Harju_merged_20261207.pptx in this folder. Local file only: it contains the teammates' slides.

Order: live 1-7 | our 8-10 (copy 15 rebuilt, copy 16, copy 17) | live 11 References | Q&A (copy 18) |
       live 12-19 | live 20-22 filled with copy 20, 29, 30 | live 23-28 | copy 31, 32, 33, 34.
"""
from __future__ import annotations

import copy as cp
import io
import pathlib
import sys

from lxml import etree
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.util import Emu, Inches, Pt

HERE = pathlib.Path(__file__).resolve().parent
LIVE, COPY = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
NS = {"a": "http://schemas.openxmlformats.org/drawingml/2006/main",
      "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
      "p": "http://schemas.openxmlformats.org/presentationml/2006/main"}
INK, MUTED, BERRY, TEAL, GREY, ORANGE, CARD = "1F2328", "5B6470", "B8336A", "0F7AA8", "A9B3B8", "C77D14", "F4F6F8"

live, src = Presentation(LIVE), Presentation(COPY)
BLANK = live.slide_layouts.get_by_name("BLANK")


# ------------------------------------------------------------------ helpers
def clear(slide):
    for sh in list(slide.shapes):
        sh._element.getparent().remove(sh._element)


def copy_shapes(s_from, s_to):
    tree = s_to.shapes._spTree
    for sh in s_from.shapes:
        if sh.shape_type is not None and "PICTURE" in str(sh.shape_type):
            pic = s_to.shapes.add_picture(io.BytesIO(sh.image.blob), sh.left, sh.top, sh.width, sh.height)
            for side in ("left", "right", "top", "bottom"):
                setattr(pic, f"crop_{side}", getattr(sh, f"crop_{side}"))
        else:
            el = cp.deepcopy(sh._element)
            for h in el.findall(".//a:hlinkClick", NS):
                h.getparent().remove(h)
            if el.findall(".//*[@r:embed]", NS) or el.findall(".//*[@r:id]", NS):
                raise SystemExit(f"shape {sh.shape_id} references a relationship; not copied")
            tree.append(el)
    if s_from.has_notes_slide and s_from.notes_slide.notes_text_frame.text.strip():
        s_to.notes_slide.notes_text_frame.text = s_from.notes_slide.notes_text_frame.text


def new_slide():
    return live.slides.add_slide(BLANK)


def move(slide, index):
    lst = live.slides._sldIdLst
    el = next(e for e in lst if live.slides.get(int(e.get("id"))) is slide)
    lst.remove(el)
    lst.insert(index, el)


def replace_text(slide, pairs):
    """paragraph-level replace; keeps the first run's formatting. Returns the number of replacements."""
    n = 0
    frames = []
    for sh in slide.shapes:
        if sh.has_text_frame:
            frames.append(sh.text_frame)
        if sh.has_table:
            frames += [c.text_frame for r in sh.table.rows for c in r.cells]
    for tf in frames:
        for p in tf.paragraphs:
            t = "".join(r.text for r in p.runs)
            new = t
            for a, b in pairs:
                new = new.replace(a, b)
            if new != t and p.runs:
                p.runs[0].text = new
                for r in p.runs[1:]:
                    r._r.getparent().remove(r._r)
                n += 1
    return n


def text(slide, x, y, w, h, s, size, bold=False, color=INK):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(0.05)
    tf.margin_top = tf.margin_bottom = Inches(0.02)
    r = tf.paragraphs[0].add_run()
    r.text = s
    r.font.size, r.font.bold, r.font.name = Pt(size), bold, "Arial"
    r.font.color.rgb = RGBColor.from_string(color)
    return tb


LOG = []


def fix(slide, label, pairs, expect):
    n = replace_text(slide, pairs)
    LOG.append(f"{label}: {n} paragraph(s) changed")
    if n < expect:
        raise SystemExit(f"{label}: expected {expect} change(s), made {n}")


# ------------------------------------------------------------------ slide 8: rebuilt mechanisms slide
S = {i + 1: s for i, s in enumerate(src.slides)}
L = {i + 1: s for i, s in enumerate(live.slides)}


def slide8(dst):
    s15 = S[15]
    title = next(sh for sh in s15.shapes if sh.has_text_frame and "hypothesis tests" in sh.text_frame.text)
    pic = next(sh for sh in s15.shapes if "PICTURE" in str(sh.shape_type))
    dst.shapes._spTree.append(cp.deepcopy(title._element))
    replace_text(dst, [("Broad hypothesis tests fail to reproduce the real maps", "Ten mechanisms tested: none reproduces the real maps")])
    # right half of the original figure (the bar chart), cropped from the same image
    crop = 0.495
    w = pic.width * (1 - crop)
    p = dst.shapes.add_picture(io.BytesIO(pic.image.blob), Inches(13.333) - w - Inches(0.25), pic.top, w, pic.height)
    p.crop_left = crop
    # left half rebuilt as editable cards with corrected wording and a review status per row
    text(dst, 0.45, 1.22, 6.4, 0.4, "Each mechanism also checked on its own", 17, True)
    text(dst, 0.45, 1.6, 6.4, 0.32, "Analytical models, ODE/PDE, toy Monte Carlo. Status at right of each row.", 12.5, False, MUTED)
    rows = [("Supercoiling ahead", "10-kb domains: about −1.3 % over 100 kb, not −5.4 %", "reviewed", BERRY),
            ("Braided precatenanes (toy)", "Compact at zero tension; sign reverses under 0.1–0.5 pN", "reviewed, not equilibrated", TEAL),
            ("Bending-NAP eviction", "Result fixed by the model's own assumptions: not a test", "reviewed", TEAL),
            ("SMC loop extrusion", "Compaction is global, not near the fork (authors' MD)", "not reviewed", GREY),
            ("Crowding, sister cohesion", "Density scaling no better than none; cohesion moves about 2 pp", "single runs", GREY),
            ("Origin pulling", "Copy 2 more extended than copy 1; which is pulled is unknown", "reviewed", ORANGE)]
    y0, hh, gap = 2.02, 0.7, 0.07
    for k, (head, line, status, col) in enumerate(rows):
        y = y0 + k * (hh + gap)
        card = dst.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.45), Inches(y), Inches(6.35), Inches(hh))
        card.adjustments[0] = 0.12
        card.fill.solid()
        card.fill.fore_color.rgb = RGBColor.from_string(CARD)
        card.line.fill.background()
        card.shadow.inherit = False
        dot = dst.shapes.add_shape(MSO_SHAPE.OVAL, Inches(0.6), Inches(y + 0.12), Inches(0.17), Inches(0.17))
        dot.fill.solid()
        dot.fill.fore_color.rgb = RGBColor.from_string(col)
        dot.line.fill.background()
        text(dst, 0.85, y + 0.04, 3.6, 0.3, head, 14, True)
        text(dst, 4.45, y + 0.06, 2.3, 0.3, status, 11.5, False, MUTED).text_frame.paragraphs[0].alignment = 3
        text(dst, 0.85, y + 0.33, 5.9, 0.36, line, 12, False, INK)
    text(dst, 0.58, 6.75, 12.17, 0.55,
         "Right: ten mechanisms put into synthetic Hi-C and analysed with the unmodified code of ref. [3] (Harju et al., bioRxiv "
         "10.1101/2025.04.03.647011); 40-kb contrasts ahead and behind, two arms, 30 and 45 min; single runs. The authors' own springs "
         "come back as 0–2 pp. Left: separate checks; \"reviewed\": code and numbers independently re-checked.", 11, False, MUTED)
    dst.notes_slide.notes_text_frame.text = (
        "About 30 s. Right: every mechanism put into artificial Hi-C data and run through the authors' own analysis. None matches the real "
        "maps on all eight measurements; a map with no mechanism at all scores 2 of 8, the best 5 of 8. Left: we also checked each mechanism on "
        "its own; none explains the signal. So the analysis cannot rank mechanisms. Why? Next slide.")


slide8(L[8])
copy_shapes(S[16], L[9])
copy_shapes(S[17], L[10])
LOG.append("slides 8-10 filled from the working copy (8 rebuilt, 9-10 animated GIFs)")

# ------------------------------------------------------------------ supplementary slots 20-22 and appended slides
for live_i, copy_i in ((20, 20), (21, 29), (22, 30)):
    clear(L[live_i])
    copy_shapes(S[copy_i], L[live_i])
qa = new_slide()
copy_shapes(S[18], qa)
tail = []
for copy_i in (31, 32, 33, 34):
    s = new_slide()
    copy_shapes(S[copy_i], s)
    tail.append(s)
move(qa, 11)                      # right after References (index 10 -> slide 11)

# ------------------------------------------------------------------ fixes
fix(L[4], "live 4 title typo", [("Topoimerases", "Topoisomerases")], 1)
fix(L[20], "spread-aware slide title", [("Spread-aware real maps match ahead and keep +4 pp behind",
                                          "Supplementary: real maps against the no-mechanics reference, each cell's own fork")], 1)
fix(L[22], "scorecard footer", [("analysis-window half-differences reach 2.4 pp", "half-differences between analysis windows reach 2.4 pp")], 0)
fix(tail[0], "audit table", [("Slide 11 uses a 10-kb window", "Slide 7 uses a 10-kb window"),
                             ("6/6 free eq; conf 5.8 pp", "Toy model; not fully equilibrated"),
                             ("flips to S1 +13%, S2 +24% at F = 0.5 pN", "sign reverses under 0.1–0.5 pN (single runs)"),
                             ("Stracy et al. (2019, NAR) measured 12 ± 1 per replisome focus in E. coli",
                              "Stracy et al. (2019, NAR): about 12 gyrases near each fork in E. coli")], 4)
fix(tail[1], "precatenane slide", [
    ("(6/6 free eq ≤ 2.4 pp)", "(tight and loose starts differ by up to 12 pp when confined; not fully equilibrated)"),
    ("• Pulling Sister 2 at 0.50 pN + Ca = 20 transfers 80% axial drag, extending BOTH sisters (S1 +12.8%, S2 +24.2%).",
     "• Under 0.1–0.5 pN of pulling both sisters extend (single runs; the threshold is not resolved)."),
    ("Timescale Separation (v_fork = 27.5–43.0 kb/min)", "Timescale estimates (v_fork = 27.5–43.0 kb/min; order of magnitude, not reviewed)")], 3)
fix(tail[2], "sources slide", [("Supplementary: Sources, Verified Citations, and Methods (Slides 12–14)", "Supplementary: sources and methods for slides 8–10"),
                               ("Verified Literature Citations (Added & Audited)", "Literature cited"),
                               ("(12 ± 1 gyrases/focus in E. coli)", "(about 12 gyrases near each fork in E. coli)")], 3)

out = HERE / "Slides_Harju_merged_20261207.pptx"
live.save(out)
print("\n".join(LOG))
print("saved", out.name, len(live.slides), "slides")
for i, s in enumerate(live.slides, 1):
    t = next((sh.text_frame.text.strip().split("\n")[0] for sh in s.shapes if sh.has_text_frame and sh.text_frame.text.strip()), "(picture only)")
    print(f"{i:2d} {t[:80]}")
