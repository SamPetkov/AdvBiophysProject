"""Apply the pre-declared reference-seed rule (docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md,
"Seed replicates of the full-separation references").

Seeds 1-3 of: gdna_30__sep (160 rounds), gdna_30__sepcont (its 80-round continuation), theirs_30 (C1 round 1), and of
the zero-separation tests gdna_30__sep0 and theirs_30__sep0.
P1': mean gdna_30__sep0 short-arm (fork < 600 kb, last window) <= 0.4 x mean gdna_30__sepcont short-arm.
P2': mean theirs_30__sep0 behind-far (both windows) >= 0.7 x mean theirs_30 behind-far.
Verdict: supported (P1' and P2'), effect not established (P1' fails), non-specific (P2' fails, P1' holds).
Also: each new continuation seed's short-arm >= +10 pp; per-seed values, mean and SD.
Output: results/septest_refs.json
"""
from __future__ import annotations

import json
import pathlib

import numpy as np

import compare as C
from septest import thread_groups

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def row(r):
    s = C.summarise(r)
    tg = thread_groups(r)
    return dict(rounds=r["rounds"], ori_sep=s["ori_sep_last40"], fit_near=s["fit_last40_mean"],
                fit_slope=s["fit_slope_per_round"], max_window_diff_pp=s["max_window_diff_pp"], settled=s["settled"],
                behind_far_mean=s["behind_far_mean"], short=tg["short"][0], short_n=tg["short"][1], long=tg["long"][0],
                fit_all_last40=float(np.mean([x["fit_all"] for x in r["convergence"][-40:]])))


def main():
    test = json.loads((HERE / "results/c1s_readout.json").read_text())
    ref = json.loads((HERE / "results/c1s_ref_readout.json").read_text())
    c1 = json.loads((ROOT / "analysis/harju_code_c1_20261118/results/c1_readout.json").read_text())
    src = {
        "gdna_30__sep": [test.get("gdna_30__sep"), ref.get("gdna_30__sep_s2"), ref.get("gdna_30__sep_s3")],
        "gdna_30__sepcont": [test.get("gdna_30__sepcont"), ref.get("gdna_30__sepcont_s2"), ref.get("gdna_30__sepcont_s3")],
        "theirs_30": [c1.get("theirs_30"), ref.get("theirs_30__ref_s2"), ref.get("theirs_30__ref_s3")],
        "gdna_30__sep0": [test.get(f"gdna_30__sep0{s}") for s in ("", "_s2", "_s3")],
        "theirs_30__sep0": [test.get(f"theirs_30__sep0{s}") for s in ("", "_s2", "_s3")],
    }
    per = {k: [row(r) if r is not None else None for r in v] for k, v in src.items()}

    def stat(k, q):
        v = [x[q] for x in per[k] if x is not None and x[q] is not None]
        return (float(np.mean(v)), float(np.std(v, ddof=1)) if len(v) > 1 else None, len(v))

    summary = {k: {q: stat(k, q) for q in ("short", "long", "behind_far_mean", "ori_sep", "fit_near", "fit_all_last40")}
               for k in per}
    a, ra = summary["gdna_30__sep0"]["short"][0], summary["gdna_30__sepcont"]["short"][0]
    t, rt = summary["theirs_30__sep0"]["behind_far_mean"][0], summary["theirs_30"]["behind_far_mean"][0]
    complete = all(x is not None for k in ("gdna_30__sepcont", "theirs_30") for x in per[k])
    p1 = bool(a <= 0.4 * ra)
    p2 = bool(t >= 0.7 * rt)
    verdict = ("incomplete (reference seeds missing)" if not complete else
               "H supported with three-seed references" if p1 and p2 else
               "effect not established" if not p1 else "non-specific")
    each10 = [None if x is None else bool(x["short"] >= 10.0) for x in per["gdna_30__sepcont"][1:]]
    res = dict(design=__doc__, per_seed=per, summary=summary, P1prime=dict(holds=p1, sep0_short=a, ref_short=ra, threshold=0.4 * ra),
               P2prime=dict(holds=p2, sep0=t, ref=rt, threshold=0.7 * rt), new_cont_seeds_short_ge_10=each10, verdict=verdict)
    (HERE / "results/septest_refs.json").write_text(json.dumps(res, indent=1))
    f = lambda x: "  n/a" if x is None else f"{x:+5.1f}"
    print(f"{'run':18s} seed rounds   ori  fit40 fitall    slope  win set | b-f both | <600 (n) | >=600")
    for k, v in per.items():
        for i, x in enumerate(v, 1):
            if x is None:
                print(f"{k:18s}  s{i}  missing")
                continue
            print(f"{k:18s}  s{i} {x['rounds']:6d} {x['ori_sep']:5.3f} {x['fit_near']:6.3f} {x['fit_all_last40']:6.3f} {x['fit_slope']:+8.5f} "
                  f"{x['max_window_diff_pp']:4.1f} {'y' if x['settled'] else 'n':>3s} | {x['behind_far_mean']:+5.1f} | {f(x['short'])} ({x['short_n']}) | {f(x['long'])}")
    for k, d in summary.items():
        print(k, {q: (f"{m:+.2f} ± {sd:.2f} (n={n})" if sd is not None else f"{m:+.2f} (n={n})") for q, (m, sd, n) in d.items() if m == m})
    print(f"P1': {a:+.2f} <= 0.4 x {ra:+.2f} = {0.4 * ra:+.2f}: {p1} | P2': {t:+.2f} >= 0.7 x {rt:+.2f} = {0.7 * rt:+.2f}: {p2}")
    print("new continuation seeds short-arm >= +10:", each10, "| verdict:", verdict)


if __name__ == "__main__":
    main()
