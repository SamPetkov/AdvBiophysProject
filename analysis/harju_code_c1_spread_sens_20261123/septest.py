"""Apply the pre-declared ori-separation test (docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md, follow-up section).

Per run: 40-kb behind-far averaged over arms and the two windows (all threads; threads with fork < 600 kb; >= 600 kb),
ori separation (last 40 rounds), fit and window agreement (as compare.py).
P1: gdna_30__sep0 short-arm threads <= +6.3 pp (>= 60 % below the +15.8 of gdna_30__sepcont).
P2: theirs_30__sep0 >= +8.0 pp (>= 70 % of the +11.5 of C1 theirs_30).
Verdict: supported (P1 and P2), rejected (gdna_30__sep0 short-arm >= +10), non-specific (P1 and not P2), else partial.
Output: results/septest.json
"""
from __future__ import annotations

import json
import pathlib

import numpy as np

import compare as C

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
W = C.W


def thread_groups(r):
    """Thread-level behind-far (pp), averaged over arms and windows; per-thread data exist for the last window only,
    so the previous window enters through the run-level means (reported separately)."""
    rows = []
    for p in r["per_thread"]:
        if p.get("fork_kb", 0) <= 0 or p.get("40|behind|right") is None:
            continue
        v = [p[f"40|behind|{a}"] - p[f"40|far|{a}"] for a in ("right", "left")]
        if not np.all(np.isfinite(v)):
            continue
        rows.append((p["fork_kb"], 100 * float(np.mean(v))))
    f = np.array([x[0] for x in rows])
    b = np.array([x[1] for x in rows])
    g = lambda m: (float(b[m].mean()) if m.any() else None, int(m.sum()))
    return dict(short=g(f < 600), long=g(f >= 600), all=g(np.ones(f.size, bool)), threads=rows)


def main():
    new = json.loads((HERE / "results/c1s_readout.json").read_text())
    old = json.loads((ROOT / "analysis/harju_code_c1_20261118/results/c1_readout.json").read_text())
    runs = {k: new[k] for k in ("gdna_30__sepcont", "gdna_30__seph", "gdna_30__sep0", "theirs_30__sep0") if k in new}
    runs["theirs_30"] = old["theirs_30"]
    out = {}
    for k, r in runs.items():
        s = C.summarise(r)
        s["thread_groups_last_window"] = thread_groups(r)
        out[k] = s
    short0 = out["gdna_30__sep0"]["thread_groups_last_window"]["short"][0]
    ref_short = out["gdna_30__sepcont"]["thread_groups_last_window"]["short"][0]
    p1 = short0 is not None and short0 <= 6.3
    p2 = out["theirs_30__sep0"]["behind_far_mean"] >= 8.0
    if short0 is not None and short0 >= 10.0:
        verdict = "H rejected"
    elif p1 and p2:
        verdict = "H supported"
    elif p1 and not p2:
        verdict = "non-specific"
    else:
        verdict = "partial"
    res = dict(design=__doc__, runs=out, P1=p1, P2=p2, verdict=verdict, ref_short_full_separation=ref_short)
    (HERE / "results/septest.json").write_text(json.dumps(res, indent=1))
    print(f"{'run':18s} {'ori':>5s} {'fit40':>6s} {'slope':>8s} {'win':>4s} | behind-far mean (both windows) | last window: all / fork<600 / fork>=600")
    for k, s in out.items():
        tg = s["thread_groups_last_window"]
        fmt = lambda x: "  n/a" if x[0] is None else f"{x[0]:+5.1f} (n={x[1]})"
        print(f"{k:18s} {s['ori_sep_last40']:5.3f} {s['fit_last40_mean']:6.3f} {s['fit_slope_per_round']:+8.5f} {s['max_window_diff_pp']:4.1f} | "
              f"{s['behind_far_mean']:+5.1f} | {fmt(tg['all'])} / {fmt(tg['short'])} / {fmt(tg['long'])}")
    print(f"P1 (gdna sep0 short-arm <= +6.3): {p1} [{short0}] | P2 (theirs sep0 >= +8.0): {p2} | verdict: {verdict}")


if __name__ == "__main__":
    main()
