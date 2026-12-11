"""POST HOC (not pre-declared): why the graded variant (V2) left +9 pp. Descriptive only.

Effective separation energy per thread = learned separation energy (last value, stage 2, 3-seed mean) x f_l.
  fork-coupled runs: results/fc_done.txt; full separation: results/sep_energy_refs.txt (last value of
  Energies/sep_energ_*_site1220.txt in each reference run, read on Procida 25 Nov with the same `ls -v | tail -n 1`).
Per short-arm thread (fork < 600 kb): span ratio (run / sep0) and extension (run - sep0), from results/fc_verdict.json.
Pooled Spearman over gatecont, gradcont, sepcont (13 threads x 3 runs; points are not independent).
Output: results/fc_posthoc.json
"""
from __future__ import annotations

import json
import pathlib
import re

import numpy as np
from scipy.stats import spearmanr

from fc_verdict import factors

HERE = pathlib.Path(__file__).resolve().parent


def energies(path):
    return {m.group(1): float(m.group(2)) for m in re.finditer(r"^(\S+) sep (-?[\d.e+-]+)", path.read_text(), re.M)}


def main():
    v = json.loads((HERE / "results/fc_verdict.json").read_text())
    pt = v["per_thread"]
    e_fc = energies(HERE / "results/fc_done.txt")
    e_ref = energies(HERE / "results/sep_energy_refs.txt")
    E = {"gatecont": float(np.mean([e_fc[f"gdna_30__gatecont_s{i}"] for i in (1, 2, 3)])),
         "gradcont": float(np.mean([e_fc[f"gdna_30__gradcont_s{i}"] for i in (1, 2, 3)])),
         "sepcont": float(np.mean([e_ref[n] for n in ("gdna_30__sepcont", "gdna_30__sepcont_s2", "gdna_30__sepcont_s3")]))}
    F = {"gatecont": factors("gate"), "gradcont": factors("grad"), "sepcont": None}
    rows, table = [], {}
    for t, ref in pt["sepcont"].items():
        T = int(t)
        d = dict(fork_kb=ref["fork_kb"])
        for k in ("gatecont", "gradcont", "sepcont"):
            f = 1.0 if F[k] is None else F[k][T]
            d[k] = dict(E_eff=E[k] * f, span_ratio=pt[k][t]["span"] / pt["sep0"][t]["span"],
                        ext=pt[k][t]["ext"], ext_minus_sep0=pt[k][t]["ext"] - pt["sep0"][t]["ext"])
            if ref["fork_kb"] < 600:
                rows.append((k, d[k]["span_ratio"], d[k]["ext_minus_sep0"], d[k]["ext"]))
        table[t] = d
    rho = spearmanr([r[1] for r in rows], [r[2] for r in rows])
    split = {}
    for k in ("gatecont", "gradcont", "sepcont"):
        un = [r[3] for r in rows if r[0] == k and r[1] < 1.2]
        st = [r[3] for r in rows if r[0] == k and r[1] >= 1.2]
        split[k] = dict(unstretched_n=len(un), unstretched_ext=float(np.mean(un)) if un else None,
                        stretched_n=len(st), stretched_ext=float(np.mean(st)) if st else None)
    out = dict(design=__doc__, learned_energy_mean=E, per_thread=table,
               pooled_spearman=dict(rho=float(rho.statistic), p=float(rho.pvalue), n=len(rows)), split_at_ratio_1p2=split)
    (HERE / "results/fc_posthoc.json").write_text(json.dumps(out, indent=1))
    print("learned energy (3-seed mean):", {k: round(x, 3) for k, x in E.items()})
    print("thread fork | E_eff gate grad sep | span ratio gate grad sep | ext gate grad sep")
    for t, d in table.items():
        print(f"{int(t):3d} {d['fork_kb']:6.0f} | " + " ".join(f"{d[k]['E_eff']:+.2f}" for k in ("gatecont", "gradcont", "sepcont"))
              + " | " + " ".join(f"{d[k]['span_ratio']:.2f}" for k in ("gatecont", "gradcont", "sepcont"))
              + " | " + " ".join(f"{d[k]['ext']:+6.1f}" for k in ("gatecont", "gradcont", "sepcont")))
    print("pooled spearman", out["pooled_spearman"])
    print("split", json.dumps(split))


if __name__ == "__main__":
    main()
