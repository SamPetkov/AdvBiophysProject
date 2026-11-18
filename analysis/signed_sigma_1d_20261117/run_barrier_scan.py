"""Focused scan with topological barriers (lattice, leaky), averaged over 4 lattice phases.

Motivation (from the homogeneous-transport result): with torque-capped sigma at the fork and
exponential decay, the near band (25-105 kb) cannot exceed |sigma0| while the far band
(195-305 kb) stays at sigma0. Barriers allow a step-like profile. Declared before running:
grid below; observation m=1 with c0 in {0.08, 0.10} (local-daughter behind calibration range);
criteria identical to diagnose_raw.py / diagnose_c0.py. Outputs: results/barrier_scan/.
"""
from __future__ import annotations

import itertools
import json
import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import data as DATA  # noqa: E402
import model as M  # noqa: E402
import run_scan as S  # noqa: E402

GRID = dict(sigma0=[-0.03, -0.04, -0.05], D_kb2_per_s=[30.0, 90.0], k_per_min=[0.0, 0.01, 0.03, 0.1],
            phi=[0.0, 0.5, 0.8, 0.9], sigma_cap=[0.06, 0.12], barrier_spacing=[50.0, 100.0, 150.0, 200.0],
            barrier_perm=[0.003, 0.03, 0.3])
PHASES = [0.0, 0.25, 0.5, 0.75]
C0S = [0.08, 0.10]
M_SHAPE = 1
DATA_NEAR_R = {10: 3.24, 30: -2.00, 45: -5.41, 60: -4.79}


def params(cfg, phase, **over):
    kw = dict(S.FIXED)
    kw.update(sigma0=cfg["sigma0"], D=cfg["D_kb2_per_s"] * 60.0, k=cfg["k_per_min"], phi=cfg["phi"],
              sigma_cap=cfg["sigma_cap"], barrier_spacing=cfg["barrier_spacing"],
              barrier_perm=cfg["barrier_perm"], barrier_offset=phase * cfg["barrier_spacing"],
              k_d=0.02, D_d=0.0)
    kw.update(over)
    return M.Params(**kw)


def tables(cfg, c0s, **over):
    """Phase-averaged model E and R at every record, for each c0."""
    T = S._T
    acc = {c0: [0.0, 0.0] for c0 in c0s}
    smax = -np.inf
    for ph in PHASES:
        p = params(cfg, ph, **over)
        out = M.run(p, T.fork_t, T.fork_x, [0.0] + S.OBS)
        smax = max(smax, float(out["sigma_front"][:, 1].max()))
        snaps = {t: out["snaps"][min(out["snaps"], key=lambda k: abs(k - t))] for t in S.OBS}
        for c0 in c0s:
            gref = M.g_of_sigma(np.array([p.sigma0]), p, c0, M_SHAPE, abs(p.sigma0))[0]
            g = {t: M.g_of_sigma(snaps[t]["sigma"], p, c0, M_SHAPE, abs(p.sigma0)) for t in S.OBS}
            Em, Rm = S.model_E_table(g, T, p.dx, gref)
            acc[c0][0] = acc[c0][0] + Em / len(PHASES)
            acc[c0][1] = acc[c0][1] + Rm / len(PHASES)
    return acc, smax


def metrics(Em, Rm, T):
    near = {t: T.mask("ahead", (t,), 40, DATA.NEAR) for t in (10, 30, 45, 60)}
    far = {t: T.mask("ahead", (t,), 40, DATA.FAR) for t in (10, 30, 45, 60)}
    cal = T.mask("ahead", (30, 45), 40, S.CAL_AHEAD["xi"])
    r = dict(cal_R_rms_pp=S.rms(Rm[cal], T.R[cal]), cal_raw_rms_pp=S.rms(Em[cal], T.E[cal]),
             h10_R_rms_pp=S.rms(Rm[T.mask("ahead", (10,), 40, S.CAL_AHEAD["xi"])],
                                T.R[T.mask("ahead", (10,), 40, S.CAL_AHEAD["xi"])]),
             h60_R_rms_pp=S.rms(Rm[T.mask("ahead", (60,), 40, S.CAL_AHEAD["xi"])],
                                T.R[T.mask("ahead", (60,), 40, S.CAL_AHEAD["xi"])]))
    for t in near:
        r[f"near_R_t{t}"] = float(np.nanmean(Rm[near[t]]) * 100)
        r[f"near_raw_t{t}"] = float(np.nanmean(Em[near[t]]) * 100)
        r[f"far_raw_t{t}"] = float(np.nanmean(Em[far[t]]) * 100)
    r["raw_joint"] = bool(r["near_raw_t10"] >= -1 and all(r[f"near_raw_t{t}"] <= -3 for t in (30, 45, 60))
                          and all(-5 <= r[f"far_raw_t{t}"] <= 2 for t in (10, 30, 45, 60)))
    r["raw_late_only"] = bool(all(r[f"near_raw_t{t}"] <= -3 for t in (30, 45, 60))
                              and all(-5 <= r[f"far_raw_t{t}"] <= 2 for t in (30, 45, 60)))
    r["contrast_pattern"] = bool(r["near_R_t10"] > 0 and all(r[f"near_R_t{t}"] < 0 for t in (30, 45, 60)))
    r["contrast_close"] = bool(r["contrast_pattern"] and all(abs(r[f"near_R_t{t}"] - DATA_NEAR_R[t]) < 2.5
                                                             for t in DATA_NEAR_R))
    return r


def worker(cfg):
    T = S._T
    acc, smax = tables(cfg, C0S)
    return [dict(cfg, m=M_SHAPE, c0=c0, sigma_front_max=smax,
                 admissible=bool(smax <= 22.0 / M.torque_pN_nm(1.0)), **metrics(acc[c0][0], acc[c0][1], T))
            for c0 in C0S]


def main():
    out = HERE / "results" / "barrier_scan"
    out.mkdir(parents=True, exist_ok=True)
    (out / "declared.json").write_text(json.dumps(dict(GRID=GRID, PHASES=PHASES, C0S=C0S, M=M_SHAPE,
                                                       daughters=dict(k_d=0.02, D_d=0.0), FIXED=S.FIXED), default=str))
    t0 = time.perf_counter()
    S._init()
    T = S._T
    cfgs = [dict(zip(GRID, v)) for v in itertools.product(*GRID.values())]
    with ProcessPoolExecutor(max_workers=4, initializer=S._init) as ex:
        rows = [r for rs in ex.map(worker, cfgs, chunksize=4) for r in rs]
    adm = [r for r in rows if r["admissible"]]
    pick = lambda key, rs: sorted(rs, key=lambda r: r[key])[:10]
    summ = dict(
        wall_s=time.perf_counter() - t0, n_configs=len(cfgs), n_rows=len(rows), n_admissible=len(adm),
        n_raw_joint=sum(r["raw_joint"] for r in adm), n_raw_late_only=sum(r["raw_late_only"] for r in adm),
        n_contrast_pattern=sum(r["contrast_pattern"] for r in adm),
        n_contrast_close=sum(r["contrast_close"] for r in adm),
        best_contrast=pick("cal_R_rms_pp", adm)[:3], best_raw=pick("cal_raw_rms_pp", adm)[:3],
        raw_joint_rows=pick("cal_raw_rms_pp", [r for r in adm if r["raw_joint"]]),
        raw_late_only_rows=pick("cal_raw_rms_pp", [r for r in adm if r["raw_late_only"]]),
        contrast_close_rows=pick("cal_R_rms_pp", [r for r in adm if r["contrast_close"]]),
    )
    (out / "rows.json").write_text(json.dumps(rows, default=float))
    (out / "summary.json").write_text(json.dumps(summ, indent=1, default=float))
    print(json.dumps({k: summ[k] for k in ("wall_s", "n_configs", "n_admissible", "n_raw_joint", "n_raw_late_only",
                                           "n_contrast_pattern", "n_contrast_close")}, indent=1))
    for name in ("raw_joint_rows", "raw_late_only_rows", "contrast_close_rows", "best_contrast", "best_raw"):
        print("==", name)
        for r in summ[name][:4]:
            print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()
                   if not k.startswith("contrast_") and not k.startswith("raw_")})


if __name__ == "__main__":
    main()
