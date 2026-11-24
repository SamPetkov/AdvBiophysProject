"""Apply the pre-declared seed-replicate rule (docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md, "Seed replicates").

Seeds: first seed (no suffix) plus _s2 and _s3 of gdna_30__sep0, gdna_30__seph and theirs_30__sep0.
Per seed: P1 (gdna_30__sep0 threads with fork < 600 kb, last window, <= +6.3 pp), P2 (theirs_30__sep0 behind-far, both
windows, >= +8.0 pp), P3 (gdna_30__seph short-arm between gdna_30__sep0 and the +15.8 reference, and its ori separation
between the two). Verdict over the new seeds: reproduced (P1 and P2 in both), not reproduced (any new sep0 short-arm
>= +10, or any new theirs_30__sep0 < +8.0), else mixed. Mean and SD over the three seeds are reported per run.
Output: results/septest_seeds.json
"""
from __future__ import annotations

import json
import pathlib

import numpy as np

import compare as C
from septest import thread_groups

HERE = pathlib.Path(__file__).resolve().parent
RUNS = ("gdna_30__sep0", "gdna_30__seph", "theirs_30__sep0")
SEEDS = ("", "_s2", "_s3")
REF_SHORT = 15.8   # gdna_30__sepcont, threads with fork < 600 kb, last window (septest.json)


def main():
    new = json.loads((HERE / "results/c1s_readout.json").read_text())
    per = {}
    for run in RUNS:
        for s in SEEDS:
            k = run + s
            if k not in new:
                continue
            r = C.summarise(new[k])
            tg = thread_groups(new[k])
            per[k] = dict(run=run, seed=s.lstrip("_") or "s1", ori_sep=r["ori_sep_last40"], fit_near=r["fit_last40_mean"],
                          fit_slope=r["fit_slope_per_round"], max_window_diff_pp=r["max_window_diff_pp"],
                          settled=r["settled"], behind_far_mean=r["behind_far_mean"], near_far_mean=r["near_far_mean"],
                          short=tg["short"][0], short_n=tg["short"][1], long=tg["long"][0], all_last=tg["all"][0],
                          fit_all_last40=float(np.mean([x["fit_all"] for x in new[k]["convergence"][-40:]])))
    checks = {}
    for s in SEEDS:
        a, h, t = (per.get(r + s) for r in RUNS)
        checks[s.lstrip("_") or "s1"] = dict(
            P1=None if a is None else bool(a["short"] <= 6.3),
            P2=None if t is None else bool(t["behind_far_mean"] >= 8.0),
            P3=None if (a is None or h is None) else bool(a["short"] <= h["short"] <= REF_SHORT and a["ori_sep"] <= h["ori_sep"] <= 0.792),
            reject=None if a is None else bool(a["short"] >= 10.0))
    newc = [checks[s] for s in ("s2", "s3")]
    if any(c["P1"] is None or c["P2"] is None for c in newc):
        verdict = "incomplete (new seeds missing)"
    elif any(c["reject"] for c in newc) or not all(c["P2"] for c in newc):
        verdict = "not reproduced"
    elif all(c["P1"] and c["P2"] for c in newc):
        verdict = "reproduced"
    else:
        verdict = "mixed"
    summary = {}
    for run in RUNS:
        rows = [per[run + s] for s in SEEDS if run + s in per]
        summary[run] = {q: (float(np.mean([x[q] for x in rows])), float(np.std([x[q] for x in rows], ddof=1)) if len(rows) > 1 else None, len(rows))
                        for q in ("short", "long", "all_last", "behind_far_mean", "ori_sep", "fit_near", "fit_all_last40")
                        if all(x[q] is not None for x in rows)}
    res = dict(design=__doc__, per_seed=per, checks=checks, summary=summary, verdict=verdict)
    (HERE / "results/septest_seeds.json").write_text(json.dumps(res, indent=1))
    print(f"{'run':22s} {'ori':>5s} {'fit40':>6s} {'fitall':>6s} {'slope':>8s} {'win':>4s} set | b-f both win | last: all / <600 / >=600")
    f = lambda x: "  n/a" if x is None else f"{x:+5.1f}"
    for k, p in per.items():
        print(f"{k:22s} {p['ori_sep']:5.3f} {p['fit_near']:6.3f} {p['fit_all_last40']:6.3f} {p['fit_slope']:+8.5f} {p['max_window_diff_pp']:4.1f} "
              f"{'y' if p['settled'] else 'n':>3s} | {p['behind_far_mean']:+5.1f} | {f(p['all_last'])} / {f(p['short'])} (n={p['short_n']}) / {f(p['long'])}")
    for s, c in checks.items():
        print(s, c)
    for run, d in summary.items():
        print(run, {q: f"{m:+.2f} ± {sd:.2f} (n={n})" if sd is not None else f"{m:+.2f} (n={n})" for q, (m, sd, n) in d.items()})
    print("verdict:", verdict)


if __name__ == "__main__":
    main()
