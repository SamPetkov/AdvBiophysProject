"""C1 spread sensitivity (docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md): fork tables for alternative
fork-spread models, built with exactly the C1 conventions (analysis/harju_code_c1_20261118/c1_prepare.py):
30 threads; thread k carries the mid-quantile initiation time t_k = m + sd * Phi^-1((k + 0.5) / 30); fork
X_k = v (t - t_k)+ on both arms; rounded to 10-kb bins (lattice monomers = 2.5 kb, multiples of 4); forks under
two bins -> 0 (unreplicated thread); cap 800 monomers. Threads with a fork are listed first (the code's
separation update checks thread 0).

Spread models (parameters from the round-4 review, analysis/carbon_review4_20261123/gdna_check/e_extra.out):
  gdna   gDNA direct fit, 30/45/60 min (Gemini's fit, reproduced): m 20.75, sd 11.04, v 43.1 (mean of 43.9 / 42.3)
  gdnaw  gDNA direct fit, 10-75 min window:                          m 8.36,  sd 10.53, v 31.0 (mean of 31.5 / 30.5)
  gdnac  'gdna' at 30 min with the replicating threads shifted so that their mean fork equals the authors' fork
         (730 kb), as C1's 'spreadc' was centred on it; unreplicated threads kept.
Reference (C1): Hi-C async fit m 12.22, sd 6.44, v 35.2 ('spread', 'spreadc' centred on 730 kb).

Also writes a copy-number consistency check: the copy-number profile implied by each table (mean over threads of
1 + [d < X_k], normalised) against the 30/45-min Hi-C column-sum ratio h_t/h_0 (the target maps' marginal) and
the gDNA g_t (direct, normalised).
Outputs: tables/<run>.txt (fork_distributions format), manifest.json (C1 readout format), results/prepare.json
"""
from __future__ import annotations

import gzip
import json
import pathlib
import sys

import numpy as np
from scipy.special import ndtri

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "analysis/fork_dispersion_20261117"))
import fork_dispersion as FD  # noqa: E402

THREADS = 30
THEIRS = {30: 292, 45: 456}
GC = ROOT / "analysis/external_validation_20261121/geo_cache"   # GSE45966 gDNA RPKPM (cached by Gemini; SHA-256 checked in round 4)
MODELS = {"gdna": (20.75, 11.04, 43.1), "gdnaw": (8.36, 10.53, 31.0), "hic": (12.22, 6.44, 35.2)}


def lin_from_kb(x):
    lin = 4 * int(round(max(x, 0.0) / 10.0))
    return 0 if lin < 8 else min(lin, 800)


def table(model, t):
    m, sd, v = MODELS[model]
    q = ndtri((np.arange(THREADS) + 0.5) / THREADS)
    return sorted((lin_from_kb(v * (t - (m + sd * qk))) for qk in q), reverse=True)


def centred(tab, x0_kb):
    act = [x for x in tab if x > 0]
    shift = x0_kb - np.mean(act) * 2.5
    return sorted((lin_from_kb(x * 2.5 + shift) if x > 0 else 0 for x in tab), reverse=True)


def copy_profile(tab, d):
    X = np.array(tab) * 2.5
    y = 1.0 + (d[:, None] < X[None, :]).mean(axis=1)
    return y / y.mean()


def gdna(t):
    f = next(GC.glob(f"GSM11204*_gDNA_sequencing_NA1000_cellcycle_{t}min.RPKPM.txt.gz"))
    with gzip.open(f, "rt", encoding="utf-8") as fh:
        v = np.array([float(x) for x in fh.read().split()])
    b = np.array([v[10 * i:min(10 * (i + 1), v.size)].mean() for i in range(FD.N)])
    return b / b.mean()


def main():
    runs = {
        "gdna_30": (30, table("gdna", 30)),
        "gdnac_30": (30, centred(table("gdna", 30), THEIRS[30] * 2.5)),
        "gdnaw_30": (30, table("gdnaw", 30)),
        "gdna_45": (45, table("gdna", 45)),
    }
    c1 = json.loads((ROOT / "analysis/harju_code_c1_20261118/c1_inputs/manifest.json").read_text())["runs"]
    refs = {"C1 spreadc_30": (30, c1["spreadc_30"]["fork_table"]), "C1 spread_30": (30, c1["spread_30"]["fork_table"]),
            "C1 spread_45": (45, c1["spread_45"]["fork_table"]), "theirs_30": (30, [THEIRS[30]] * THREADS),
            "theirs_45": (45, [THEIRS[45]] * THREADS)}
    rel, good = FD.rel_colsums()
    d, _ = FD.arm_distance()
    g = {t: gdna(t) for t in (30, 45)}
    (HERE / "tables").mkdir(exist_ok=True)
    man = dict(source="analysis/harju_code_c1_spread_sens_20261123/prepare.py", threads=THREADS, models=MODELS, runs={})
    diag = {}
    for name, (t, tab) in list(runs.items()) + list(refs.items()):
        y = copy_profile(tab, d)
        ok = good & np.isfinite(rel[t])
        hr = rel[t][ok] / rel[t][ok].mean()
        yr = y[ok] / y[ok].mean()
        act = [x * 2.5 for x in tab if x > 0]
        diag[name] = dict(t=t, n_replicating=len(act), mean_fork_kb=float(np.mean(act)), sd_fork_kb=float(np.std(act)),
                          rms_vs_hic_colsum_ratio=float(np.sqrt(np.mean((hr - yr) ** 2))),
                          rms_vs_gdna=float(np.sqrt(np.mean((g[t] - y) ** 2))))
        if name in runs:
            (HERE / "tables" / f"{name}.txt").write_text("".join(f"1 {x}\n" for x in tab) + "-1 0\n")
            man["runs"][name] = dict(stage=t, stage_lin_length=THEIRS[t], fork_table=tab,
                                     warm_start=f"as C1 warm{t} (authors' energies)", fork_kb=[x * 2.5 for x in tab])
        r = diag[name]
        print(f"{name:14s} t={t}: replicating {r['n_replicating']:2d}/30, mean fork {r['mean_fork_kb']:6.0f} kb, "
              f"SD {r['sd_fork_kb']:4.0f} kb | copy-number rms vs Hi-C h_t/h_0 {r['rms_vs_hic_colsum_ratio']:.4f}, "
              f"vs gDNA {r['rms_vs_gdna']:.4f}")
    (HERE / "manifest.json").write_text(json.dumps(man, indent=1))
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results/prepare.json").write_text(json.dumps(dict(design=__doc__, diagnostics=diag), indent=1))


if __name__ == "__main__":
    main()
