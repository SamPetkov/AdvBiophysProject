"""Mechanism check A (docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md, "Mechanism check", declared 25 Nov).

Per thread: 40-kb behind - far (pp, mean of both arms, last window), averaged over the three seeds of each run.
A1: Spearman rho(fork_kb, behind - far) over the 13 short-arm threads of gdna_30__sepcont <= -0.5.
A2: Spearman rho(fork_kb, sepcont - sep0) over the same threads <= -0.5.
Descriptive: gdna_30__sep, gdna_30__seph, gdna_30__sep0 and all forked threads.
If results/arm_span.json exists (check B), B1-B3 and the verdict are added.
Output: results/mech_check.json
"""
from __future__ import annotations

import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
SEEDS = {"gdna_30__sepcont": ("gdna_30__sepcont", "gdna_30__sepcont_s2", "gdna_30__sepcont_s3"),
         "gdna_30__sep": ("gdna_30__sep", "gdna_30__sep_s2", "gdna_30__sep_s3"),
         "gdna_30__seph": ("gdna_30__seph", "gdna_30__seph_s2", "gdna_30__seph_s3"),
         "gdna_30__sep0": ("gdna_30__sep0", "gdna_30__sep0_s2", "gdna_30__sep0_s3")}


def spearman(x, y):
    rx = np.argsort(np.argsort(x)).astype(float)
    ry = np.argsort(np.argsort(y)).astype(float)
    return float(np.corrcoef(rx, ry)[0, 1])


def per_thread(r):
    out = {}
    for p in r["per_thread"]:
        if p.get("fork_kb", 0) <= 0 or p.get("40|behind|right") is None:
            continue
        v = [p[f"40|behind|{a}"] - p[f"40|far|{a}"] for a in ("right", "left")]
        if np.all(np.isfinite(v)):
            out[p["thread"]] = (p["fork_kb"], 100 * float(np.mean(v)))
    return out


def main():
    data = {}
    for f in ("results/c1s_readout.json", "results/c1s_ref_readout.json"):
        data.update(json.loads((HERE / f).read_text()))
    tab = {}
    for run, names in SEEDS.items():
        per = [per_thread(data[n]) for n in names]
        threads = sorted(set.intersection(*(set(p) for p in per)))
        tab[run] = {k: dict(fork_kb=per[0][k][0], seeds=[p[k][1] for p in per], mean=float(np.mean([p[k][1] for p in per])))
                    for k in threads}
    short = [k for k, v in tab["gdna_30__sepcont"].items() if v["fork_kb"] < 600 and k in tab["gdna_30__sep0"]]
    allf = [k for k in tab["gdna_30__sepcont"] if k in tab["gdna_30__sep0"]]
    fk = lambda ks: np.array([tab["gdna_30__sepcont"][k]["fork_kb"] for k in ks])
    val = lambda run, ks: np.array([tab[run][k]["mean"] for k in ks])
    drop = lambda ks: val("gdna_30__sepcont", ks) - val("gdna_30__sep0", ks)
    a1 = spearman(fk(short), val("gdna_30__sepcont", short))
    a2 = spearman(fk(short), drop(short))
    desc = {run: dict(rho_short=spearman(fk(short), val(run, short)), rho_all=spearman(fk(allf), val(run, allf))) for run in tab}
    desc["drop_all_threads_rho"] = spearman(fk(allf), drop(allf))
    res = dict(design=__doc__, short_threads=short, A1=dict(rho=a1, holds=bool(a1 <= -0.5)), A2=dict(rho=a2, holds=bool(a2 <= -0.5)),
               descriptive=desc, per_thread={run: {str(k): v for k, v in d.items()} for run, d in tab.items()})
    span_f = HERE / "results/arm_span.json"
    if span_f.exists():
        sp = json.loads(span_f.read_text())
        def ratio(a, b, ks, q="span3d"):
            return np.array([np.mean([x[str(k)][q] for x in sp[a]]) / np.mean([x[str(k)][q] for x in sp[b]]) for k in ks])
        long_ = [k for k in allf if k not in short]
        rs, rl = ratio("gdna_30__sepcont", "gdna_30__sep0", short), ratio("gdna_30__sepcont", "gdna_30__sep0", long_)
        rt = float(ratio("theirs_30", "theirs_30__sep0", [0])[0]) if "theirs_30" in sp else None
        rt_all = (float(np.mean(ratio("theirs_30", "theirs_30__sep0", list(range(30))))) if "theirs_30" in sp else None)
        b1 = bool(rs.mean() >= 1.2 and rs.mean() > rl.mean())
        b2r = spearman(rs, drop(short))
        b3 = None if rt_all is None else bool(rt_all < rs.mean())
        res["B"] = dict(short_ratio_mean=float(rs.mean()), long_ratio_mean=float(rl.mean()), B1=b1, B2=dict(rho=b2r, holds=bool(b2r >= 0.5)),
                        theirs_ratio_thread0=rt, theirs_ratio_mean=rt_all, B3=b3,
                        short_ratio_per_thread={str(k): float(x) for k, x in zip(short, rs)},
                        long_ratio_per_thread={str(k): float(x) for k, x in zip(long_, rl)},
                        z_short_ratio_mean=float(ratio("gdna_30__sepcont", "gdna_30__sep0", short, "spanz").mean()))
        a_ok = res["A1"]["holds"] and res["A2"]["holds"]
        res["verdict"] = ("M supported" if a_ok and b1 and b2r >= 0.5 else "M not supported" if not b1 else "partial")
    (HERE / "results/mech_check.json").write_text(json.dumps(res, indent=1))
    print("short threads (fork kb):", [int(tab["gdna_30__sepcont"][k]["fork_kb"]) for k in short])
    for k in allf:
        print(f"thread {k:2d} fork {tab['gdna_30__sepcont'][k]['fork_kb']:6.0f} | " +
              " | ".join(f"{run.split('__')[1]:7s} {tab[run][k]['mean']:+6.1f}" for run in tab if k in tab[run]))
    print(f"A1 rho = {a1:+.2f} (<= -0.5: {a1 <= -0.5}) | A2 rho = {a2:+.2f} (<= -0.5: {a2 <= -0.5})")
    print("descriptive:", json.dumps(desc))
    if "B" in res:
        b = res["B"]
        print(f"B1 short ratio {b['short_ratio_mean']:.3f} vs long {b['long_ratio_mean']:.3f}: {b['B1']} | B2 rho {b['B2']['rho']:+.2f}: {b['B2']['holds']} "
              f"| B3 theirs ratio {b['theirs_ratio_mean']}: {b['B3']} | z short ratio {b['z_short_ratio_mean']:.3f} | verdict: {res['verdict']}")


if __name__ == "__main__":
    main()
