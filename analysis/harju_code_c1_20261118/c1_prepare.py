"""Prepare C1 inputs: warm-start energies, stage files, processed Hi-C targets and per-thread fork tables.

Fork spread (primary): the measured initiation-time distribution t_i ~ N(m, sd^2) and fork speed v from
analysis/fork_dispersion_20261117 (m = 12.22 min, sd = 6.44 min, v = mean of the two arms = 35.2 kb/min).
Thread k (of 30) carries the mid-quantile t_k = m + sd * Phi^-1((k + 0.5) / 30); its fork is at
X_k = v (t - t_k)+ on both arms. All cells replicate (the read-count gain a < 1 is left to a variant).
lin_length is in lattice monomers (2.5 kb), rounded to whole 10-kb bins (multiples of 4); forks under
two bins are set to 0 (the code's junction moves are untested for tiny replicated regions); capped at 800
(below pol_length / 2 = 810, to avoid the fully-replicated branch).
Controls: 'theirs' = the authors' single fork; 'median' = single fork at v (t - m).
Warm start: the energies that generated the published ensembles (10 min: deposited run input,
iteration 49; 30 min: iteration 100; 45 min: iteration 47), ori-separation energy kept fixed.
Output: c1_inputs/ (to copy to Procida) and c1_inputs/manifest.json
"""
from __future__ import annotations

import json
import pathlib
import shutil

import numpy as np
from scipy.special import ndtri

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "c1_inputs"
THREADS = 30
THEIRS = {10: 72, 30: 292, 45: 456}
CELL_LEN = {10: 19, 30: 22, 45: 24}
SEP_TARGET = {10: 0.732, 30: 0.791, 45: 0.852}   # Experimental_validation_data/12oclock_mean_distances.txt (fraction of cell length)
A_GAIN = 0.438                                   # fitted read-count gain = replicating fraction in the mixture variant
DEP = ROOT / ".cache/harju_c0/deposited/Raw_ME_configs/Full_MaxEnt_correct_oridist"
CONV = ROOT / ".cache/4D_MaxEnt_analysis/Converged_energies/Full MaxEnt model"
WARM_SRC = {10: ("dep", DEP / "2021-11-26_182016_10/Energies", "0"),
            30: ("conv", CONV / "30", "100"),
            45: ("conv", CONV / "45", "47")}


def lin_from_kb(x):
    lin = 4 * int(round(max(x, 0.0) / 10.0))
    return 0 if lin < 8 else min(lin, 800)


def main():
    p = json.loads((ROOT / "analysis/fork_dispersion_20261117/results/fork_dispersion.json").read_text())["async_fit_30_45_60"]["params"]
    m, sd = p["m_init_min"], p["sd_init_min"]
    v = 0.5 * (p["vR_kb_per_min"] + p["vL_kb_per_min"])
    if OUT.exists():
        shutil.rmtree(OUT)
    manifest = dict(m=m, sd=sd, v=v, threads=THREADS, runs={})
    q = ndtri((np.arange(THREADS) + 0.5) / THREADS)
    for t in (10, 30, 45):
        w = OUT / f"warm{t}"
        (w / "Energies").mkdir(parents=True)
        kind, src, it = WARM_SRC[t]
        for name in ("energies", "alpha", "beta", "alpha2", "beta2"):
            shutil.copy(src / f"{name}_{it}.txt", w / "Energies" / f"{name}_0.txt")
        shutil.copy(src / f"sep_energ_{it}_site1220.txt", w / "Energies" / "sep_energ_0_site1220.txt")
        (w / "Energies" / "pos_energ_0_site1220.txt").write_text("0 \n")
        (w / "sim_params.txt").write_text(f"Stages: {t} \nThread number: 300\n")
        spread = [lin_from_kb(v * (t - (m + sd * qk))) for qk in q]
        med = lin_from_kb(v * (t - m))
        variants = {"spread": (THEIRS[t], spread), "theirs": (THEIRS[t], None)}
        if t == 30:   # same spread, centred on the authors' fork (data's copy-number step) instead of the fit median
            x0 = THEIRS[t] * 2.5
            variants["spreadc"] = (THEIRS[t], [lin_from_kb(x0 - v * sd * qk) for qk in q])
        # mixture (read-gain bracket): round(a * 30) replicating threads carrying quantiles of the same spread, listed
        # first so that thread 0 has a fork (the code's separation update checks thread 0), plus non-replicating threads
        nr = int(round(A_GAIN * THREADS))
        qm = ndtri((np.arange(nr) + 0.5) / nr)
        if t == 30:
            mix = [lin_from_kb(THEIRS[t] * 2.5 - v * sd * qk) for qk in qm]
            variants["mixc"] = (THEIRS[t], sorted(mix, reverse=True) + [0] * (THREADS - nr))
        if t == 45:
            mix = [lin_from_kb(v * (t - (m + sd * qk))) for qk in qm]
            variants["mix"] = (THEIRS[t], sorted(mix, reverse=True) + [0] * (THREADS - nr))
        if med > 0:
            variants["median"] = (med, None)
        for var, (stage_lin, table) in variants.items():
            d = OUT / f"input_{var}_{t}"
            (d / "crescentus_separations_3").mkdir(parents=True)
            shutil.copy(ROOT / f".cache/harju_processed_inputs/processed_{t}min.txt", d / f"processed_{t}min.txt")
            (d / "crescentus_separations_3" / f"crescentus_separations_3_stage_{t}.txt").write_text(
                f"lin_length {stage_lin}\nlength {CELL_LEN[t]}\nmean_separations begin 1220 0.0 end\n")
            if table is not None:
                (d / "fork_distributions").mkdir()
                (d / "fork_distributions" / f"c1_stage_{t}.txt").write_text(
                    "".join(f"1 {x}\n" for x in table) + "-1 0\n")
            # copy with the microscopy ori-separation target (only used when separation learning is on)
            ds = OUT / f"input_{var}_{t}_sep"
            shutil.copytree(d, ds)
            (ds / "crescentus_separations_3" / f"crescentus_separations_3_stage_{t}.txt").write_text(
                f"lin_length {stage_lin}\nlength {CELL_LEN[t]}\nmean_separations begin 1220 {SEP_TARGET[t]} end\n")
            manifest["runs"][f"{var}_{t}"] = dict(stage=t, stage_lin_length=stage_lin, fork_table=table,
                                                  warm_start=f"{kind}:{src.name}:iteration {it}",
                                                  fork_kb=[x * 2.5 for x in table] if table else stage_lin * 2.5)
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=1))
    for k, r in manifest["runs"].items():
        ft = r["fork_table"]
        print(k, "forks (kb):", (sorted(set(x * 2.5 for x in ft)) if ft else r["fork_kb"]),
              "| unreplicated threads:", (sum(1 for x in ft if x == 0) if ft else 0))


if __name__ == "__main__":
    main()
