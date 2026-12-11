"""C0: does the authors' released inference code (ChromMaxEnt4D HEAD 13183a8, two minimal build fixes)
reproduce their deposited 30-min Full 4D-MaxEnt model when sampled with their converged energies?

Inputs (copied back from Procida runs ~/harju_c0/run30_{sep,nosep}):
  runs/<variant>/Contacts/contacts_<step>.txt   bin-level contact map per round, normalised by the code
                                                (sum over |i-j|>1, corners excluded, = 405; |i-j|<=1 zeroed)
  runs/<variant>/Configurations/configuration_{ring,strand}_<step>_<thread>.txt  (1620 monomers x xyz)
Deposited references:
  Raw_ME_configs/Full_MaxEnt_correct_oridist/2022-02-10_140214_30/Contacts/{contacts_0,contacts_lin_0,contacts_inter0}.txt
  (raw duration-weighted counts; combined as ring + lin + inter + inter^T, same normalisation)
  Reproduction/results/20261109/raw_ensembles/Full_MaxEnt_correct_oridist_{0,30}.npz (local extensions)
  The authors' processed 30-min input (fit target).
Local extensions use the project's verified translation of the authors' statistics code
(Reproduction/recompute_ensembles.py: reorient, calculate).
Output: results/c0_compare.json
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "Reproduction"))
sys.path.insert(0, str(ROOT / "analysis/physical_model_20261117"))
import types  # noqa: E402
sys.modules.setdefault("h5py", types.ModuleType("h5py"))  # only reorient/calculate are used; they do not touch h5py
from recompute_ensembles import calculate, reorient  # noqa: E402
import hic  # noqa: E402

N, RED, ORI_BIN, N_FORK = 405, 4, 305, 73
DEP = ROOT / ".cache/harju_c0/deposited"
RUNS = ROOT / ".cache/harju_c0/runs"


def fitmask():
    i, j = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    m = np.abs(i - j) > 1
    m[0, N - 1] = m[N - 1, 0] = False
    return m


MASK = fitmask()


def norm(m):
    m = np.where(MASK, m, 0.0)
    return m * N / m.sum()


def compare(a, b, smax=None):
    i, j = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    d = np.minimum(np.abs(i - j), N - np.abs(i - j))
    sel = MASK & (a > 0) & (b > 0) & (i < j)
    if smax is not None:
        sel &= d <= smax
    r = np.log(a[sel] / b[sel])
    return dict(n=int(sel.sum()), median_log_ratio=float(np.median(r)), rms_log_ratio=float(np.sqrt(np.mean(r ** 2))),
                corr_log=float(np.corrcoef(np.log(a[sel]), np.log(b[sel]))[0, 1]))


def load_run(v):
    d = RUNS / v
    steps = sorted(int(p.stem.split("_")[1]) for p in (d / "Contacts").glob("contacts_*.txt"))
    C = {s: np.loadtxt(d / "Contacts" / f"contacts_{s}.txt") for s in steps}
    return d, steps, C


def configs(d, steps, threads):
    rs, ls = [], []
    for s in steps:
        for t in range(threads):
            fr = d / "Configurations" / f"configuration_ring_{s}_{t}.txt"
            fl = d / "Configurations" / f"configuration_strand_{s}_{t}.txt"
            if fr.exists() and fl.exists():
                rs.append(np.loadtxt(fr, dtype=int)[::RED])
                ls.append(np.loadtxt(fl, dtype=int)[::RED])
    return np.array(rs), np.array(ls)


def main():
    out = {}
    dep = DEP / "Raw_ME_configs/Full_MaxEnt_correct_oridist/2022-02-10_140214_30/Contacts"
    ring, lin, inter = (np.loadtxt(dep / f) for f in ("contacts_0.txt", "contacts_lin_0.txt", "contacts_inter0.txt"))
    D = norm(ring + lin + inter + inter.T)
    T = norm(np.loadtxt(ROOT / ".cache/harju_processed_inputs/processed_30min.txt"))
    out["deposited_vs_target"] = dict(near=compare(D, T, 8), all=compare(D, T))
    ens = {t: np.load(ROOT / f"Reproduction/results/20261109/raw_ensembles/Full_MaxEnt_correct_oridist_{t}.npz")
           for t in (0, 30)}
    ext0 = ens[0]["mean_local_extensions_different_n"]
    Edep = ens[30]["mean_local_extensions_different_n"] / ext0 - 1.0
    for v in ("sep", "nosep", "sep_long"):
        if not (RUNS / v).exists():
            continue
        d, steps, C = load_run(v)
        half = len(steps) // 2
        A1 = norm(sum(C[s] for s in steps[1:half]))
        A2 = norm(sum(C[s] for s in steps[half:]))
        # drift inside the second half (third vs fourth quarter): equilibration check for the part used
        q3 = steps[half:half + (len(steps) - half) // 2]
        q4 = steps[half + (len(steps) - half) // 2:]
        Q3, Q4 = norm(sum(C[s] for s in q3)), norm(sum(C[s] for s in q4))
        use = steps[half:] if v == "sep_long" else steps[1:]
        A = norm(sum(C[s] for s in use))
        res = dict(rounds=len(steps), rounds_used=[use[0], use[-1]],
                   drift_first_vs_second_half=dict(near=compare(A1, A2, 8), all=compare(A1, A2)),
                   drift_q3_vs_q4=dict(near=compare(Q3, Q4, 8), all=compare(Q3, Q4)),
                   vs_deposited=dict(near=compare(A, D, 8), all=compare(A, D)),
                   vs_target=dict(near=compare(A, T, 8), all=compare(A, T)))
        threads = len(list((d / "Configurations").glob(f"configuration_ring_{steps[0]}_*.txt")))
        r, l = configs(d, use, threads)
        r, l = reorient(r.astype(float), l.astype(float), ORI_BIN, N_FORK)
        st = calculate(r, l, N_FORK)
        E = st["mean_local_extensions_different_n"] / ext0 - 1.0
        rows = {}
        for s_kb, dd in hic.SCALES.items():
            e_new = 0.5 * (E[dd - 1, :N] + E[dd - 1, N:])
            e_dep = 0.5 * (Edep[dd - 1, :N] + Edep[dd - 1, N:])
            bn, bd = hic.band_means(e_new, N_FORK, dd), hic.band_means(e_dep, N_FORK, dd)
            rows[s_kb] = dict(profile_rms_diff_pp=float(100 * np.sqrt(np.mean((e_new - e_dep) ** 2))),
                              profile_corr=float(np.corrcoef(e_new, e_dep)[0, 1]),
                              bands={f"{b}|{a}": dict(c0_pp=100 * bn[(b, a)], deposited_pp=100 * bd[(b, a)])
                                     for (b, a) in bn})
        res["n_configurations"] = int(len(r))
        res["sister_distance_ori_c0"] = float(np.nanmean(st["mean_sister_distances"][:5]))
        res["sister_distance_ori_deposited"] = float(np.nanmean(ens[30]["mean_sister_distances"][:5]))
        res["local_extension_vs_deposited"] = rows
        out[v] = res
        print(v, json.dumps({k: res[k] for k in ("rounds", "n_configurations")}),
              "| contacts vs deposited near RMS log", round(res["vs_deposited"]["near"]["rms_log_ratio"], 4),
              "| vs target near", round(res["vs_target"]["near"]["rms_log_ratio"], 4),
              "| E40 profile RMS diff pp", round(rows[40]["profile_rms_diff_pp"], 2),
              "| ori sister dist", round(res["sister_distance_ori_c0"], 2), "vs", round(res["sister_distance_ori_deposited"], 2))
    print("deposited vs target near RMS log", round(out["deposited_vs_target"]["near"]["rms_log_ratio"], 4))
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results/c0_compare.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
