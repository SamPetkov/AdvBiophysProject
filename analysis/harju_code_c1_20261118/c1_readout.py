"""C1 readout: does the fork-local extension pattern survive when the authors' own inference is re-run
with the measured fork spread?

For each run (copied from Procida to .cache/harju_c1/runs/<run>/):
  * convergence: contact fit to the Hi-C target per round (|i-j| = 2..8 and all) and the energy change
    between consecutive rounds;
  * fork-registered local extensions, per cell (thread) relative to its own fork: configurations of the
    last USE rounds of each thread, reoriented and analysed with the project's verified translation of
    the authors' statistics code (reorient, calculate) using that thread's fork n_k = lin_length_k / 4,
    relative to the deposited t = 0 ensemble; band means (near/far/behind, both arms) per thread, then
    averaged over threads that have a fork (equal weights; threads are equal-probability quantiles).
Compared with the published bands (deposited Full 4D-MaxEnt) and with the 'theirs' learning control.
Output: results/c1_readout.json
"""
from __future__ import annotations

import json
import os
import pathlib
import sys
import types

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "Reproduction"))
sys.path.insert(0, str(ROOT / "analysis/physical_model_20261117"))
sys.modules.setdefault("h5py", types.ModuleType("h5py"))   # reorient/calculate do not use h5py
try:  # Procida's Python may lack scipy; gnet only needs it for functions the readout does not call
    import scipy.sparse  # noqa: F401
    import scipy.special  # noqa: F401
except ImportError:
    _sp = types.ModuleType("scipy"); _sp.sparse = types.ModuleType("scipy.sparse"); _sp.special = types.ModuleType("scipy.special")
    _sp.special.erf = None
    sys.modules.update({"scipy": _sp, "scipy.sparse": _sp.sparse, "scipy.special": _sp.special})
try:
    from recompute_ensembles import calculate, reorient  # noqa: E402
except SyntaxError:  # Python < 3.8 (Procida): the same two functions, extracted verbatim into harju_stats.py
    from harju_stats import calculate, reorient  # noqa: E402
import hic  # noqa: E402

N, RED, ORI_BIN = 405, 4, 305
RUNS = pathlib.Path(os.environ.get("C1_RUNS", str(ROOT / ".cache/harju_c1/runs")))   # C2 reuses this readout
USE = 20          # last rounds used for the ensemble
MANIFEST = json.loads(pathlib.Path(os.environ.get("C1_MANIFEST", str(HERE / "c1_inputs/manifest.json"))).read_text())
WARM_FMT = os.environ.get("C1_WARM_FMT", str(HERE / "c1_inputs/warm{t}/Energies/energies_0.txt"))


def fitmask():
    i, j = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    m = np.abs(i - j) > 1
    m[0, N - 1] = m[N - 1, 0] = False
    return m, np.minimum(np.abs(i - j), N - np.abs(i - j)), i < j


MASK, SEP, UPPER = fitmask()


def norm(m):
    m = np.where(MASK, m, 0.0)
    return m * N / m.sum()


def rms_log(a, b, smax=None):
    sel = MASK & UPPER & (a > 0) & (b > 0)
    if smax:
        sel &= SEP <= smax
    r = np.log(a[sel] / b[sel])
    return float(np.sqrt(np.mean(r ** 2)))


def main():
    ext0 = np.load(ROOT / "Reproduction/results/20261109/raw_ensembles/Full_MaxEnt_correct_oridist_0.npz")["mean_local_extensions_different_n"]
    out = {}
    for run_dir in sorted(p for p in RUNS.iterdir() if p.is_dir()):
        name = run_dir.name
        base = name[:-5] if name.endswith("_cont") else name.split("__")[0]   # continuations / variants share inputs
        info = MANIFEST["runs"][base]
        t = info["stage"]
        res_dir = next(run_dir.glob("2026-*"), None)
        if res_dir is None:
            continue
        steps = sorted(int(p.stem.split("_")[1]) for p in (res_dir / "Contacts").glob("contacts_*.txt"))
        own = run_dir / "Input" / f"processed_{t}min.txt"     # the run's own target (synthetic for C2)
        T = norm(np.loadtxt(own if own.exists() else ROOT / f".cache/harju_processed_inputs/processed_{t}min.txt"))
        conv = []
        prevE = None
        for s in steps:
            C = norm(np.loadtxt(res_dir / "Contacts" / f"contacts_{s}.txt"))
            Ef = res_dir / "Energies" / f"energies_{s}.txt"
            E = np.loadtxt(Ef) if Ef.exists() else None
            dE = float(np.mean(np.abs(E - prevE)[MASK])) if (E is not None and prevE is not None) else None
            sf = res_dir / "Positions" / f"separations_{s}_site1220.txt"
            sep = float(np.loadtxt(sf).ravel()[0]) if sf.exists() else None   # ori separation / cell length
            conv.append(dict(step=s, fit_near=rms_log(C, T, 8), fit_all=rms_log(C, T), mean_abs_dE=dE, ori_sep=sep))
            prevE = E
        warm = np.loadtxt(WARM_FMT.format(t=t))
        Elast = np.loadtxt(res_dir / "Energies" / f"energies_{steps[-1]}.txt")
        forks = info["fork_table"] or [info["stage_lin_length"]] * MANIFEST["threads"]
        def bands_for(use):
            per_thread, bands_acc = [], {}
            for k, lin in enumerate(forks):
                n = lin // RED
                rs, ls = [], []
                for s in use:
                    fr = res_dir / "Configurations" / f"configuration_ring_{s}_{k}.txt"
                    fl = res_dir / "Configurations" / f"configuration_strand_{s}_{k}.txt"
                    if fr.exists() and fl.exists():
                        rs.append(np.loadtxt(fr, dtype=int)[::RED])
                        ls.append(np.loadtxt(fl, dtype=int)[::RED])
                if not rs or n == 0:
                    per_thread.append(dict(thread=k, n=n, used=len(rs)))
                    continue
                r, l = reorient(np.array(rs, float), np.array(ls, float), ORI_BIN, n)
                st = calculate(r, l, n)
                Erel = st["mean_local_extensions_different_n"] / ext0 - 1.0
                row = dict(thread=k, n=n, fork_kb=10.0 * (n + 0.5), used=len(rs))
                for s_kb, d in hic.SCALES.items():
                    e = 0.5 * (Erel[d - 1, :N] + Erel[d - 1, N:])
                    for (b, arm), val in hic.band_means(e, n, d).items():
                        row[f"{s_kb}|{b}|{arm}"] = val
                        if np.isfinite(val):
                            bands_acc.setdefault(f"{s_kb}|{b}|{arm}", []).append(val)
                per_thread.append(row)
            bands = {k: dict(mean_pp=100 * float(np.mean(v)), sem_pp=100 * float(np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1 else None,
                             n_threads=len(v)) for k, v in bands_acc.items()}
            return bands, per_thread

        use = steps[-USE:]
        bands, per_thread = bands_for(use)
        prev_use = steps[-2 * USE:-USE]
        bands_prev, _ = bands_for(prev_use) if len(prev_use) == USE else ({}, None)
        out[name] = dict(stage=t, rounds=len(steps), rounds_used=[use[0], use[-1]], convergence=conv,
                         energy_change_vs_warm_mean_abs=float(np.mean(np.abs(Elast - warm)[MASK])),
                         bands_fork_registered=bands, per_thread=per_thread,
                         bands_fork_registered_previous_window=bands_prev,
                         previous_window=[prev_use[0], prev_use[-1]] if prev_use else None)
        last = conv[-1]
        print(f"{name}: rounds {len(steps)} | fit near {last['fit_near']:.3f} all {last['fit_all']:.3f} | "
              f"|dE| last {last['mean_abs_dE']} | |E-E_warm| {out[name]['energy_change_vs_warm_mean_abs']:.3f}")
    # published bands for reference
    pub = hic.harju_E()
    out["published"] = {t: {f"{s}|{b}|{a}": 100 * v for s, d in hic.SCALES.items()
                            for (b, a), v in hic.band_means(pub[t][s], hic.HARJU_N[t], d).items()} for t in (10, 30, 45)}
    outf = pathlib.Path(os.environ.get("C1_OUT", str(HERE / "results/c1_readout.json")))
    outf.parent.mkdir(parents=True, exist_ok=True)
    outf.write_text(json.dumps(out, indent=1, default=float))
    for name, r in out.items():
        if name == "published":
            continue
        t = r["stage"]
        print(f"\n{name} (40 kb, fork-registered, mean ± sem over threads) vs published:")
        for b in ("near", "far", "behind", "behind_near"):
            for a in ("right", "left"):
                k = f"40|{b}|{a}"
                x = r["bands_fork_registered"].get(k)
                p = out["published"][t].get(k)
                if x:
                    sem = f"{x['sem_pp']:.2f}" if x["sem_pp"] is not None else "-"
                    print(f"   {b:12s}{a:6s} C1 {x['mean_pp']:6.2f} ± {sem} (n={x['n_threads']})   published {p:6.2f}")


if __name__ == "__main__":
    main()
