"""Apply the pre-declared decision rules of docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md.

Inputs: results/c1s_readout.json (new gDNA-spread runs) and analysis/harju_code_c1_20261118/results/c1_readout.json
(C1 round-3 controls). For each run: 40-kb contrasts near-far and behind-far per arm and window (last 20 rounds and
the 20 before), fit (near-diagonal RMS log error) mean and slope over the last 40 rounds, ori separation, and the
round-3 settled criterion (slope < 0.001 / round and windows agree within 2 pp on all 40-kb contrasts).
Decision at 30 min: behind-far averaged over arms and windows; robust if every settled gDNA run <= +5 pp,
spread-dependent if any settled gDNA run >= +8 pp, else partial; unsettled runs are inconclusive.
Output: results/compare.json
"""
from __future__ import annotations

import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
W = ("bands_fork_registered", "bands_fork_registered_previous_window")
NEW = ["gdna_30__sep", "gdna_30__sepcont", "gdnac_30__sep", "gdnaw_30__sep", "gdna_45__sep"]
# gdna_30__sepcont: 80-round continuation of the unsettled gdna_30__sep (declared after the first readout); when
# present it replaces gdna_30__sep in the decision, as C1 round 3 judged its continued runs.
CTRL = ["theirs_30__sep", "spreadc_30__sep", "mixc_30__sep", "theirs_45__sep", "spread_45__sep"]


def summarise(r):
    out = {}
    for c in ("near", "behind"):
        for arm in ("right", "left"):
            out[f"{c}-far|{arm}"] = [r[w][f"40|{c}|{arm}"]["mean_pp"] - r[w][f"40|far|{arm}"]["mean_pp"] for w in W]
    conv = r["convergence"][-40:]
    fit = np.array([x["fit_near"] for x in conv])
    slope = float(np.polyfit(np.arange(fit.size), fit, 1)[0])
    wdiff = max(abs(v[0] - v[1]) for v in out.values())
    seps = [x.get("ori_sep") for x in conv if x.get("ori_sep") is not None]
    return dict(contrasts_40kb=out, fit_last40_mean=float(fit.mean()), fit_last40_sd=float(fit.std()),
                fit_slope_per_round=slope, max_window_diff_pp=float(wdiff),
                settled=bool(abs(slope) < 0.001 and wdiff <= 2.0),
                ori_sep_last40=float(np.mean(seps)) if seps else None,
                behind_far_mean=float(np.mean(out["behind-far|right"] + out["behind-far|left"])),
                near_far_mean=float(np.mean(out["near-far|right"] + out["near-far|left"])), stage=r["stage"],
                rounds=r["rounds"])


def main():
    new = json.loads((HERE / "results/c1s_readout.json").read_text())
    old = json.loads((ROOT / "analysis/harju_code_c1_20261118/results/c1_readout.json").read_text())
    res = {k: summarise(new[k]) for k in NEW if k in new}
    res.update({k: summarise(old[k]) for k in CTRL})
    gd30 = [k for k in ("gdnac_30__sep", "gdnaw_30__sep") if k in res]
    gd30.append("gdna_30__sepcont" if "gdna_30__sepcont" in res else "gdna_30__sep")
    settled = [k for k in gd30 if res[k]["settled"]]
    vals = [res[k]["behind_far_mean"] for k in settled]
    if not settled:
        decision = "inconclusive (no settled gDNA run at 30 min)"
    elif any(v >= 8.0 for v in vals):
        decision = "spread-dependent"
    elif all(v <= 5.0 for v in vals):
        decision = "robust"
    else:
        decision = "partial"
    out = dict(design=__doc__, runs=res, settled_gdna_30=settled, decision=decision)
    (HERE / "results/compare.json").write_text(json.dumps(out, indent=1))
    print(f"{'run':16s} {'rounds':>6s} {'fit40':>6s} {'slope':>8s} {'win':>5s} settled {'ori':>5s} | near-far R/L last(prev) | behind-far R/L last(prev) | behind-far mean")
    for k, r in res.items():
        c = r["contrasts_40kb"]
        nf = " / ".join(f"{c[f'near-far|{a}'][0]:+5.1f} ({c[f'near-far|{a}'][1]:+5.1f})" for a in ("right", "left"))
        bf = " / ".join(f"{c[f'behind-far|{a}'][0]:+5.1f} ({c[f'behind-far|{a}'][1]:+5.1f})" for a in ("right", "left"))
        print(f"{k:16s} {r['rounds']:6d} {r['fit_last40_mean']:6.3f} {r['fit_slope_per_round']:+8.5f} {r['max_window_diff_pp']:5.1f} "
              f"{str(r['settled']):7s} {r['ori_sep_last40'] if r['ori_sep_last40'] is None else round(r['ori_sep_last40'], 3)!s:>5s} | {nf} | {bf} | {r['behind_far_mean']:+5.1f}")
    print("decision:", decision, "| settled gDNA 30-min runs:", settled)


if __name__ == "__main__":
    main()
