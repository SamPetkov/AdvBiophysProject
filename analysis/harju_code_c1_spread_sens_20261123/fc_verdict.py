"""Apply the pre-declared fork-coupled separation rule (docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md,
"Fork-coupled ori separation", declared 25 Nov).

Per variant (V1 gate, V2 grad), stage 2 (<v>cont), three seeds:
  target met : code-reported ori separation (mean over its target threads), last 40 rounds, 3-seed mean within 0.05 of 0.791
  fit        : full-map fit (RMS log error), last 40 rounds, 3-seed mean <= 0.25
  short-arm  : 40-kb behind - far, threads with fork < 600 kb, last window, 3-seed mean
  verdict    : artefact (<= +6), Hi-C component remains (>= +10), intermediate, or inconclusive (target or fit fails)
Overall: both artefact -> artefact of the uniform separation; any 'remains' -> that variant leaves an unexplained
extension; else mixed. Per-seed values are reported alongside the 3-seed means.
Descriptive: stage 1; per-thread extension and arm span vs sep0 / sepcont; long-arm threads; run-level contrasts;
population mean separation over all replicated threads (code value x all-thread / target-thread mean |dz| of the
oris, from configurations); learned separation energy (fc_done.txt).
Inputs: results/c1s_fc_readout.json, results/arm_span_fc.json, results/fc_done.txt, plus the reference readouts.
Output: results/fc_verdict.json
"""
from __future__ import annotations

import json
import pathlib
import re

import numpy as np

import compare as C
from septest import thread_groups

HERE = pathlib.Path(__file__).resolve().parent
TARGET = 0.791
SEEDS = ("s1", "s2", "s3")


def per_seed(r):
    s = C.summarise(r)
    tg = thread_groups(r)
    conv = r["convergence"][-40:]
    return dict(rounds=r["rounds"], ori_sep=s["ori_sep_last40"], fit_all=float(np.mean([x["fit_all"] for x in conv])),
                fit_near=s["fit_last40_mean"], slope=s["fit_slope_per_round"], win=s["max_window_diff_pp"], settled=s["settled"],
                behind_far=s["behind_far_mean"], near_far=s.get("near_far_mean"), short=tg["short"][0], long=tg["long"][0])


def threads(r):
    out = {}
    for p in r["per_thread"]:
        if p.get("fork_kb", 0) <= 0 or p.get("40|behind|right") is None:
            continue
        v = [p[f"40|behind|{a}"] - p[f"40|far|{a}"] for a in ("right", "left")]
        if np.all(np.isfinite(v)):
            out[p["thread"]] = (p["fork_kb"], 100 * float(np.mean(v)))
    return out


def main():
    fc = json.loads((HERE / "results/c1s_fc_readout.json").read_text())
    ref = json.loads((HERE / "results/c1s_readout.json").read_text())
    ref.update(json.loads((HERE / "results/c1s_ref_readout.json").read_text()))
    span_fc = json.loads((HERE / "results/arm_span_fc.json").read_text())
    span_ref = json.loads((HERE / "results/arm_span.json").read_text())
    done = (HERE / "results/fc_done.txt").read_text() if (HERE / "results/fc_done.txt").exists() else ""
    sep_E = {m.group(1): float(m.group(2)) for m in re.finditer(r"^(\S+) sep (-?[\d.e+-]+)", done, re.M)}

    runs = {f"{v}{st}": [fc.get(f"gdna_30__{v}{st}_{s}") for s in SEEDS] for v in ("gate", "grad") for st in ("", "cont")}
    runs["sepcont"] = [ref.get(n) for n in ("gdna_30__sepcont", "gdna_30__sepcont_s2", "gdna_30__sepcont_s3")]
    runs["sep"] = [ref.get(n) for n in ("gdna_30__sep", "gdna_30__sep_s2", "gdna_30__sep_s3")]
    runs["sep0"] = [ref.get(n) for n in ("gdna_30__sep0", "gdna_30__sep0_s2", "gdna_30__sep0_s3")]
    per = {k: [None if r is None else per_seed(r) for r in v] for k, v in runs.items()}
    for k in per:
        if k.startswith(("gate", "grad")):
            for s, x in zip(SEEDS, per[k]):
                if x is not None:
                    x["sep_energy_last"] = sep_E.get(f"gdna_30__{k}_{s}")

    def mean(k, q):
        v = [x[q] for x in per[k] if x is not None and x[q] is not None]
        return (float(np.mean(v)), float(np.std(v, ddof=1)) if len(v) > 1 else None, len(v))

    # population mean separation over all replicated threads, from configurations (descriptive)
    def pop_sep(k):
        out = []
        for i, x in enumerate(per[k]):
            if x is None:
                continue
            sp = span_fc[f"gdna_30__{k}"][i]
            fac = factors(k[:4])
            dz = {int(t): v["ori_dz"] for t, v in sp.items()}
            tgt = [dz[t] for t in dz if fac[t] > 0]
            out.append(x["ori_sep"] * float(np.mean(list(dz.values()))) / float(np.mean(tgt)))
        return float(np.mean(out)) if out else None

    verdicts = {}
    for v in ("gate", "grad"):
        k = v + "cont"
        complete = all(x is not None for x in per[k])
        sep_m, fit_m, short_m = mean(k, "ori_sep")[0], mean(k, "fit_all")[0], mean(k, "short")[0]
        tmet = bool(abs(sep_m - TARGET) <= 0.05)
        fok = bool(fit_m <= 0.25)
        if not complete:
            vd = "incomplete"
        elif not (tmet and fok):
            vd = "inconclusive"
        elif short_m <= 6.0:
            vd = "artefact"
        elif short_m >= 10.0:
            vd = "Hi-C component remains"
        else:
            vd = "intermediate"
        verdicts[v] = dict(verdict=vd, target_met=tmet, ori_sep_mean=sep_m, fit_ok=fok, fit_all_mean=fit_m, short_mean=short_m,
                           short_sd=mean(k, "short")[1], population_sep_mean=pop_sep(k))
    vs = [verdicts[v]["verdict"] for v in ("gate", "grad")]
    overall = ("artefact of the uniform separation" if all(x == "artefact" for x in vs) else
               "unexplained extension remains in " + ", ".join(v for v in ("gate", "grad") if verdicts[v]["verdict"] == "Hi-C component remains")
               if "Hi-C component remains" in vs else "mixed")

    # per-thread extension and arm span (descriptive)
    pt = {}
    for k in ("gatecont", "gradcont", "sepcont", "sep0"):
        ths = [threads(r) for r in runs[k] if r is not None]
        common = sorted(set.intersection(*(set(t) for t in ths)))
        pt[k] = {t: dict(fork_kb=ths[0][t][0], ext=float(np.mean([x[t][1] for x in ths]))) for t in common}
        sp = span_fc.get(f"gdna_30__{k}") or span_ref.get(f"gdna_30__{k}")
        for t in common:
            pt[k][t]["span"] = float(np.mean([s[str(t)]["span3d"] for s in sp]))
    summary = {k: {q: mean(k, q) for q in ("short", "long", "behind_far", "ori_sep", "fit_all", "fit_near")} for k in per}
    res = dict(design=__doc__, per_seed=per, summary=summary, verdicts=verdicts, overall=overall,
               per_thread={k: {str(t): v for t, v in d.items()} for k, d in pt.items()})
    (HERE / "results/fc_verdict.json").write_text(json.dumps(res, indent=1))

    f = lambda x: "  n/a" if x is None else f"{x:+5.1f}"
    print(f"{'run':10s} seed rounds   ori  fitall  fit8    slope  win set | b-f both | <600  | >=600 | sepE")
    for k, v in per.items():
        for s, x in zip(SEEDS, v):
            if x is None:
                print(f"{k:10s} {s} missing"); continue
            print(f"{k:10s} {s} {x['rounds']:6d} {x['ori_sep']:5.3f} {x['fit_all']:6.3f} {x['fit_near']:5.3f} {x['slope']:+8.5f} {x['win']:4.1f} "
                  f"{'y' if x['settled'] else 'n':>3s} | {x['behind_far']:+5.1f}    | {f(x['short'])} | {f(x['long'])} | {x.get('sep_energy_last')}")
    print("thread fork | ext: gatecont gradcont sepcont sep0 | span: gatecont gradcont sepcont sep0")
    for t in pt["sepcont"]:
        if all(t in pt[k] for k in pt):
            print(f"{t:3d} {pt['sepcont'][t]['fork_kb']:6.0f} | " + " ".join(f"{pt[k][t]['ext']:+6.1f}" for k in pt) + " | "
                  + " ".join(f"{pt[k][t]['span']:5.1f}" for k in pt))
    for v, d in verdicts.items():
        print(v, json.dumps(d))
    print("overall:", overall)


def factors(v):
    lin = json.loads((HERE / "manifest.json").read_text())["runs"]["gdna_30"]["fork_table"]
    kb = [2.5 * x for x in lin]
    return [1.0 if k >= 600 else 0.0 for k in kb] if v == "gate" else [min(1.0, k / 600.0) for k in kb]


if __name__ == "__main__":
    main()
