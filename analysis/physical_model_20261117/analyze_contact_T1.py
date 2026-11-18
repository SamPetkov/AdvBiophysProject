"""Summarise option A (contact space) and convert to extension units by the authors' own response.

A = L - L_sharp (anomaly vs a no-mechanics one-fork model). Fraction of the real anomaly produced by
fork spread alone: F = A_syn / A_real, per band and contrast.
Local-response conversion (check, then use): E_equiv = -A / g_s, with g_s the contact-distance response
of the authors' model for the window's pair separation (2d bins; calib_kernel.py, 30/60-min
calibration). Check: does -A_real / g_s reproduce the authors' deposited E bands? If it does, T1 in
extension units is -A_syn / g_s.
Output: results/contact_T1_summary.json
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hic  # noqa: E402

OUT = HERE / "results"
SEP = {20: 2, 40: 4, 80: 8}


def main():
    d = json.loads((OUT / "contact_T1.json").read_text())
    kc = json.loads((OUT / "kernel_calibration.json").read_text())
    g = {s: kc["per_s"][str(SEP[s])]["cal"]["g"] for s in SEP}
    val = json.loads((OUT / "validation.json").read_text())
    har = {f"{r['t']}|{r['scale']}|{r['band']}|{r['arm']}": r["E"] for r in val["harju_bands"]}
    for k in list(har):
        t, s, b, a = k.split("|")
        if b != "far":
            har[f"{t}|{s}|{b}-far|{a}"] = har[k] - har[f"{t}|{s}|far|{a}"]
    real, sharp = d["real_L"], d["sharp_L"]
    A_real = {k: real[k] - sharp[k] for k in real}
    out = dict(g=g, check={}, variants={})
    # check: -A_real / g vs the authors' E
    diffs = {"absolute": [], "contrast": []}
    rows = []
    for k, a in A_real.items():
        t, s, b, arm = k.split("|")
        if not (np.isfinite(a) and np.isfinite(har.get(k, np.nan))):
            continue
        e = -a / g[int(s)]
        typ = "contrast" if "-far" in b else "absolute"
        diffs[typ].append(100 * (e - har[k]))
        rows.append(dict(key=k, E_equiv_pp=100 * e, harju_pp=100 * har[k]))
    for typ, v in diffs.items():
        v = np.array(v)
        out["check"][typ] = dict(n=len(v), rms_pp=float(np.sqrt(np.mean(v ** 2))), max_abs_pp=float(np.max(np.abs(v))),
                                 frac_within_2pp=float(np.mean(np.abs(v) <= 2)))
    out["check_rows"] = rows
    sg = [np.sign(r["E_equiv_pp"]) == np.sign(r["harju_pp"]) or abs(r["harju_pp"]) < 0.5 for r in rows]
    out["check"]["frac_sign_agree"] = float(np.mean(sg))
    print("check -A_real/g vs authors' E:", out["check"])
    for name, v in d["variants"].items():
        A_syn = {k: v["L"][k] - sharp[k] for k in v["L"]}
        res = {}
        for k in A_real:
            t, s, b, arm = k.split("|")
            a_r, a_s = A_real[k], A_syn[k]
            res[k] = dict(A_real=a_r, A_syn=a_s, frac=(a_s / a_r) if (np.isfinite(a_r) and abs(a_r) > 0.01) else None,
                          E_equiv_real_pp=-100 * a_r / g[int(s)], E_equiv_syn_pp=-100 * a_s / g[int(s)],
                          diff_real_minus_syn=a_r - a_s)
        out["variants"][name] = res
    (OUT / "contact_T1_summary.json").write_text(json.dumps(out, indent=1, default=float))
    base = out["variants"]["baseline"]
    print("\nbaseline, 40 kb: band  t  arm   A_real  A_syn  frac   E_equiv real/syn (pp)   authors' E (pp)")
    for t in (10, 30, 45, 60, 75):
        for b in ("near", "far", "behind_near", "near-far", "behind-far", "behind_near-far"):
            for arm in ("right", "left"):
                k = f"{t}|40|{b}|{arm}"
                if k not in base or not np.isfinite(base[k]["A_real"]):
                    continue
                r = base[k]
                fr = "  n/a" if r["frac"] is None else f"{r['frac']:5.2f}"
                print(f"{b:16s}{t:3d} {arm:5s} {r['A_real']:7.3f} {r['A_syn']:7.3f} {fr}   "
                      f"{r['E_equiv_real_pp']:6.2f} / {r['E_equiv_syn_pp']:6.2f}      {100 * har.get(k, np.nan):6.2f}")


if __name__ == "__main__":
    main()
