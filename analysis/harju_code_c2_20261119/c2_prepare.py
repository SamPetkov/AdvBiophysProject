"""C2 (proper): the authors' own inference applied to Hi-C simulated by their own model with NO mechanics.

Design (declared before running):
  Forward ("truth") runs, ChromMaxEnt4D with Hi-C learning OFF:
    - Hi-C energies = the authors' t = 0 converged energies (deposited 0-min run input): the chromosome's
      t = 0 organisation, no fork-local mechanics;
    - forks: the measured spread (30 threads, quantiles of the fitted initiation distribution; 30 min centred
      on the authors' fork = data's copy-number step, 45 min fit median = their fork), or a single sharp fork
      (null control);
    - sister-ori separation energy learned to the microscopy target (0.791 / 0.852 of cell length), started
      from the published separation energy; averaged over replicated threads (c1_make, C1_SEP_LR).
    The averaged contacts of the second half of the rounds are the synthetic Hi-C target.
  Inference runs (the authors' procedure, single sharp fork at their published position):
    - cold start from the same t = 0 energies (no knowledge of the real 30/45-min pattern), Hi-C learning
      rate 0.05 with their update cap, 120 rounds of 2e7 moves after a 1e9-move burn-in, ori separation
      learned to the same microscopy target;
    - targets: synthetic dispersed (C2 test), synthetic single-fork (null), and the REAL processed map
      (protocol validation: must reproduce the published bands before the synthetic results are used).
Output: c2_inputs/ (copy to Procida ~/harju_c2/) and c2_inputs/manifest.json (for the readout).
"""
from __future__ import annotations

import json
import pathlib
import shutil

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "c2_inputs"
C1M = json.loads((ROOT / "analysis/harju_code_c1_20261118/c1_inputs/manifest.json").read_text())
THREADS = 30
THEIRS = {30: 292, 45: 456}
CELL_LEN = {30: 22, 45: 24}
SEP_TARGET = {30: 0.791, 45: 0.852}
SEP_START = {30: "-1.042", 45: "-1.187"}            # published separation energies (converged 30 / 45 min)
T0E = ROOT / ".cache/harju_c0/deposited/Raw_ME_configs/Full_MaxEnt_correct_oridist/2021-11-28_124310_00/Energies"


def stage_dir(name, t, table, target_src):
    d = OUT / name
    (d / "crescentus_separations_3").mkdir(parents=True)
    if target_src is not None:
        shutil.copy(target_src, d / f"processed_{t}min.txt")
    (d / "crescentus_separations_3" / f"crescentus_separations_3_stage_{t}.txt").write_text(
        f"lin_length {THEIRS[t]}\nlength {CELL_LEN[t]}\nmean_separations begin 1220 {SEP_TARGET[t]} end\n")
    if table is not None:
        (d / "fork_distributions").mkdir()
        (d / "fork_distributions" / f"c1_stage_{t}.txt").write_text("".join(f"1 {x}\n" for x in table) + "-1 0\n")


def main():
    if OUT.exists():
        shutil.rmtree(OUT)
    man = dict(threads=THREADS, design=__doc__, runs={})
    for t in (30, 45):
        w = OUT / f"warm{t}"           # t = 0 Hi-C energies, published separation energy as the start value
        (w / "Energies").mkdir(parents=True)
        shutil.copy(T0E / "energies_0.txt", w / "Energies" / "energies_0.txt")
        for name in ("alpha", "beta", "alpha2", "beta2"):
            (w / "Energies" / f"{name}_0.txt").write_text("0 \n")
        (w / "Energies" / "sep_energ_0_site1220.txt").write_text(f"{SEP_START[t]} \n")
        (w / "Energies" / "pos_energ_0_site1220.txt").write_text("0 \n")
        (w / "sim_params.txt").write_text(f"Stages: {t} \nThread number: 300\n")
        real = ROOT / f".cache/harju_processed_inputs/processed_{t}min.txt"
        spread = C1M["runs"]["spreadc_30" if t == 30 else "spread_45"]["fork_table"]
        # forward runs (Hi-C learning off; the real map is only read, never fitted)
        stage_dir(f"fwd_spread_{t}", t, spread, real)
        man["runs"][f"fwd_spread_{t}"] = dict(stage=t, stage_lin_length=THEIRS[t], fork_table=spread, role="truth: dispersed, no mechanics")
        if t == 30:
            stage_dir(f"fwd_single_{t}", t, None, real)
            man["runs"][f"fwd_single_{t}"] = dict(stage=t, stage_lin_length=THEIRS[t], fork_table=None, role="truth: single fork, no mechanics (null)")
        # inference runs (single fork at the authors' position); synthetic targets are filled on Procida
        for src, role in (("spread", "C2 test"), ("single", "null control"), ("real", "protocol validation")):
            if src == "single" and t != 30:
                continue
            name = f"inf_{src}_{t}"
            stage_dir(name, t, None, real if src == "real" else None)
            man["runs"][name] = dict(stage=t, stage_lin_length=THEIRS[t], fork_table=None, role=role,
                                     target=("real processed map" if src == "real" else f"fwd_{src}_{t} contacts, rounds 30-59"))
        # ---- C2-A (19 Nov): truth = the authors' model WITHOUT sister-sister interaction energies (c1_make
        # C1_NO_TRANS=1), each copy keeping the t = 0 organisation; inference = their unmodified model.
        for src in ("spread", "single"):
            table = spread if src == "spread" else None
            stage_dir(f"fwdA_{src}_{t}", t, table, real)
            man["runs"][f"fwdA_{src}_{t}"] = dict(stage=t, stage_lin_length=THEIRS[t], fork_table=table,
                                                 role=f"truth A ({src}): t=0 energies, no sister-sister energy")
            stage_dir(f"infA_{src}_{t}", t, None, None)
            man["runs"][f"infA_{src}_{t}"] = dict(stage=t, stage_lin_length=THEIRS[t], fork_table=None,
                                                 role=f"C2-A inference on truth A ({src})", target=f"fwdA_{src}_{t} contacts, rounds 30-59")
        # ---- C2-B (19 Nov): truth = our Gaussian population layer (no mechanics), analysed by their inference
        for src in ("spread", "single"):
            d = OUT / f"infB_{src}_{t}"
            stage_dir(f"infB_{src}_{t}", t, None, None)
            gaussian_target(t, src, d / f"processed_{t}min.txt")
            man["runs"][f"infB_{src}_{t}"] = dict(stage=t, stage_lin_length=THEIRS[t], fork_table=None,
                                                 role=f"C2-B inference on Gaussian truth ({src})",
                                                 target="analysis/physical_model_20261117 population layer, all cells replicate")
    (OUT / "manifest.json").write_text(json.dumps(man, indent=1))
    print("prepared", sorted(man["runs"]))


_POOL = None


def gaussian_target(t, src, out_file):
    """Gaussian population Hi-C (no mechanics) in the authors' input format.

    spread: the measured initiation spread (sd 6.44 min, fitted fork speeds), all cells replicating, median fork on
    the authors' fork at 30 min (as in C1 `spreadc`) and the fit median at 45 min (equal to theirs); single: one sharp
    fork at the authors' position (n = 73 / 114 bins). Sister cohesion tau = (2, 25) min in both. Then: rotate to the
    model's coordinates (ori at bin 305), zero |i-j| <= 1 and the corner pairs, symmetrise, rescale to a total of N.
    """
    global _POOL
    import os
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    import sys
    import numpy as np
    sys.path.insert(0, str(ROOT / "analysis/physical_model_20261117"))
    import gnet as G
    import population as POP
    rc = json.loads((ROOT / "analysis/physical_model_20261117/results/validation.json").read_text())["rc"]
    pop = POP.dispersion_params()
    pop["a"] = 1.0
    v = 0.5 * (pop["vR"] + pop["vL"])
    n_fork = {30: 73, 45: 114}[t]
    if src == "spread":
        if t == 30:
            pop["m"] = t - THEIRS[t] * 2.5 / v          # centre the spread on the authors' fork (730 kb)
        if _POOL is None:
            _POOL = POP.make_pool(6)
        C, _ = POP.population_map(t, pop, rc, tau=(2.0, 25.0), pool=_POOL)
    else:
        rep = G.harju_rep(n_fork)
        T = G.Topo(rep)
        x = G.x_harju(G.IDX)
        ages = np.where(rep, (G.BIN * (n_fork + 0.5) - x) / v, np.nan)
        C = G.cell_map(T, np.ones(T.n), rc, G.cohesion_weight(ages, x, 2.0, 25.0))
    M = np.roll(np.roll(C, 305, axis=0), 305, axis=1)
    i, j = np.meshgrid(np.arange(G.N), np.arange(G.N), indexing="ij")
    mask = np.abs(i - j) > 1
    mask[0, G.N - 1] = mask[G.N - 1, 0] = False
    M = np.where(mask, 0.5 * (M + M.T), 0.0)
    M *= G.N / M.sum()
    np.savetxt(out_file, M, fmt="%.8g")


if __name__ == "__main__":
    main()
