"""Declared scan, calibration and held-out evaluation of the 1D signed-sigma model.

Calibration (declared before running):
  stage 1  behind, 40 kb, t = 30, 45 min, windows 40-300 kb behind the fork
           -> c0, k_d, D_d per observation shape m (model far band taken as 0)
  stage 2  ahead,  40 kb, t = 30, 45 min, window centres 25-195 kb ahead
           -> parent parameters (sigma0, D, k, phi, sigma_cap); c0 fixed from stage 1
Held out: ahead at 10 and 60 min (40 kb), raw ahead at 75 min, 20/80-kb scales,
  behind at 60/75 min. All comparisons use contrasts relative to the far-ahead band
  (window centres 195-305 kb ahead) computed identically for data and model.
Comparators: N0 no change; N1 Harju Eq. 5 imposed profile; N2 fitted constant-in-time
  exponential (A, lambda) on the same calibration set.

Run: python analysis/signed_sigma_1d_20261117/run_scan.py [--workers 4]
"""
from __future__ import annotations

import argparse
import itertools
import json
import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import minimize_scalar

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import data as DATA  # noqa: E402
import model as M  # noqa: E402

OBS = [10.0, 30.0, 45.0, 60.0, 75.0]
GRID = dict(
    sigma0=[-0.03, -0.04, -0.05],
    D_kb2_per_s=[0.9, 3.0, 9.0, 30.0, 90.0],
    k_per_min=[0.0, 0.01, 0.03, 0.1, 0.3, 1.0],
    phi=[0.0, 0.5, 0.8, 0.9, 0.95, 0.98],
    sigma_cap=[0.06, 0.12, float("inf")],
)
DAUGHTER_GRID = dict(k_d=[0.02, 0.04, 0.07, 0.1, 0.15, 0.25, 0.4], D_d=[0.0, 600.0, float("inf")])
M_SHAPES = [1, 2]
FIXED = dict(gapr_stim=3.0, gapr_twist=0.013, gapr_mid=0.0, gapr_width=0.01, sigma_born=0.0,
             dx=1.0, dt=0.02, L_half=2025.0)
CAL_BEHIND = dict(times=(30, 45), scale=40, xi=(-300.0, -40.0))
CAL_AHEAD = dict(times=(30, 45), scale=40, xi=(25.0, 195.0))


# ------------------------------------------------------------------ evaluation helpers
def g_profile(snap, p, c0, m, s_ref):
    return M.g_of_sigma(snap["sigma"], p, c0, m, s_ref)


def window_from_g(g, xs, scale, dx):
    """sqrt(mean g^2) over windows; reflect at ter so windows can cross it."""
    g2 = np.r_[g**2, (g**2)[::-1]]
    cs = np.r_[0.0, np.cumsum(g2)]
    lo = np.clip(np.round((np.asarray(xs) - scale / 2) / dx).astype(int), 0, g2.size)
    hi = np.clip(np.round((np.asarray(xs) + scale / 2) / dx).astype(int), 0, g2.size)
    return np.sqrt((cs[hi] - cs[lo]) / np.maximum(hi - lo, 1))


class Targets:
    def __init__(self):
        recs, n = DATA.targets(scales=(20, 40, 80), times=tuple(int(t) for t in OBS))
        self.recs = recs
        self.fork_t, self.fork_x, self.v, self.t_init = DATA.fork_kinematics(n)
        for key in ("time", "scale", "x", "xi", "E", "R", "far"):
            setattr(self, key, np.array([r[key] for r in recs], float))
        self.arm = np.array([r["arm"] for r in recs])
        self.side = np.array([r["side"] for r in recs])
        self.xf = {t: float(np.interp(t, self.fork_t, self.fork_x)) for t in OBS}

    def mask(self, side, times, scale, xi=None):
        m = (self.side == side) & np.isin(self.time, times) & (self.scale == scale)
        if xi is not None:
            m &= (self.xi >= xi[0]) & (self.xi <= xi[1])
        return m


def model_E_table(g_by_time, T: "Targets", dx, gref):
    """Model E at every record position (arms share x) and model far-band contrast R."""
    Em = np.full(T.E.size, np.nan)
    Rm = np.full(T.E.size, np.nan)
    for t in OBS:
        g = g_by_time[t]
        for s in (20, 40, 80):
            sel = (T.time == t) & (T.scale == s)
            if not sel.any():
                continue
            E = window_from_g(g, T.x[sel], s, dx) / gref - 1.0
            Em[sel] = E
            xf = T.xf[t]
            far_x = np.arange(10.0, 2030.0, 10.0)
            far_x = far_x[(far_x - xf >= DATA.FAR[0]) & (far_x - xf <= DATA.FAR[1]) & (far_x - s / 2 > xf)]
            far = np.mean(window_from_g(g, far_x, s, dx) / gref - 1.0) if far_x.size else np.nan
            Rm[sel] = E - far
    return Em, Rm


def rms(a, b):
    d = np.asarray(a) - np.asarray(b)
    d = d[np.isfinite(d)]
    return float(np.sqrt(np.mean(d**2))) * 100 if d.size else float("nan")


def make_params(cfg):
    kw = dict(FIXED)
    kw.update(sigma0=cfg["sigma0"], D=cfg["D_kb2_per_s"] * 60.0, k=cfg["k_per_min"], phi=cfg["phi"],
              sigma_cap=cfg["sigma_cap"], k_d=cfg.get("k_d", 0.07), D_d=cfg.get("D_d", 0.0))
    for key in ("gapr_stim", "gapr_twist", "dx", "dt"):
        if key in cfg:
            kw[key] = cfg[key]
    return M.Params(**kw)


# ------------------------------------------------------------------ workers
_T = None


def _init():
    global _T
    _T = Targets()


def run_cfg(cfg, c0_by_m):
    """Run one configuration; return model E/R at all records for each shape m + diagnostics."""
    T = _T
    p = make_params(cfg)
    out = M.run(p, T.fork_t, T.fork_x, [0.0] + OBS)
    snaps = {t: out["snaps"][min(out["snaps"], key=lambda k: abs(k - t))] for t in [0.0] + OBS}
    res = dict(cfg=cfg, per_m={})
    for m in M_SHAPES:
        c0 = c0_by_m[m]
        s_ref = abs(p.sigma0)
        gref = M.g_of_sigma(np.array([p.sigma0]), p, c0, m, s_ref)[0]
        g_by_time = {t: g_profile(snaps[t], p, c0, m, s_ref) for t in OBS}
        Em, Rm = model_E_table(g_by_time, T, p.dx, gref)
        res["per_m"][m] = dict(E=Em, R=Rm)
    sf = out["sigma_front"]
    led = out["ledger"]
    res["diag"] = dict(
        sigma_front_at=[float(np.interp(t, sf[:, 0], sf[:, 1])) for t in OBS],
        sigma_front_max=float(sf[:, 1].max()),
        ledger_rel_err=float(np.abs(out["ledger_err"]).max() / led["initial"]),
        fork_sink=led["fork_sink"], removed=led["removed"], capped=led["capped"],
        sigma_profiles={t: snaps[t]["sigma"][snaps[t]["i_f"]:snaps[t]["i_f"] + 400].tolist() for t in OBS},
    )
    return res


# ------------------------------------------------------------------ comparators
def null_g(kind, t, T, A=0.1, lam=100.0, behind=True):
    x = (np.arange(int(2025 / 1.0)) + 0.5)
    xf = T.xf[t]
    g = np.ones_like(x)
    onset = T.t_init + 5.0 if kind == "N1" else T.t_init
    ahead = x > xf
    if t >= onset:
        g[ahead] = 1 - A * np.exp(-(x[ahead] - xf) / lam)
    if behind and kind == "N1":
        g[~ahead] = 1 + 0.1 * np.exp(-(xf - x[~ahead]) / 600.0)
    return g


def null_table(kind, T, A=0.1, lam=100.0):
    return model_E_table({t: null_g(kind, t, T, A, lam) for t in OBS}, T, 1.0, 1.0)


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--out", default=str(HERE / "results"))
    args = ap.parse_args()
    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()
    (out / "declared_protocol.json").write_text(json.dumps(dict(
        GRID=GRID, DAUGHTER_GRID=DAUGHTER_GRID, M_SHAPES=M_SHAPES, FIXED=FIXED,
        CAL_BEHIND=CAL_BEHIND, CAL_AHEAD=CAL_AHEAD, OBS=OBS, NEAR=DATA.NEAR, FAR=DATA.FAR,
        comparators=["N0 zero", "N1 Harju Eq.5 (A=0.1, 100 kb ahead from t_init+5; 0.1, 600 kb behind)",
                     "N2 fitted constant exponential ahead"]), indent=1, default=str))
    _init()
    T = _T
    print(f"fork v={T.v:.2f} kb/min, t_init={T.t_init:.2f} min, records={T.E.size}")

    # ---------- stage 1: daughters / behind calibration
    calb = T.mask("behind", CAL_BEHIND["times"], 40, CAL_BEHIND["xi"])
    stage1 = []
    for k_d, D_d in itertools.product(DAUGHTER_GRID["k_d"], DAUGHTER_GRID["D_d"]):
        p = M.Params(sigma0=-0.04, k=0.0, phi=1.0, k_d=k_d, D_d=D_d, **{k: v for k, v in FIXED.items()})
        o = M.run(p, T.fork_t, T.fork_x, [0.0] + OBS)
        snaps = {t: o["snaps"][min(o["snaps"], key=lambda q: abs(q - t))] for t in OBS}
        for m in M_SHAPES:
            def table(c0):
                gref = M.g_of_sigma(np.array([p.sigma0]), p, c0, m, 0.04)[0]
                g_by_time = {t: M.g_of_sigma(snaps[t]["sigma"], p, c0, m, 0.04) for t in OBS}
                Em, _ = model_E_table(g_by_time, T, p.dx, gref)
                return Em  # model far := 0 for the behind calibration (declared)
            f = lambda c0: rms(table(c0)[calb], T.R[calb])
            r = minimize_scalar(f, bounds=(0.005, 0.4), method="bounded", options=dict(xatol=1e-5))
            Em = table(r.x)
            stage1.append(dict(k_d=k_d, D_d=D_d, m=m, c0=float(r.x), cal_rms_pp=float(r.fun),
                               heldout_behind_60_75_pp=rms(Em[T.mask("behind", (60, 75), 40, (-300, -40))],
                                                          T.R[T.mask("behind", (60, 75), 40, (-300, -40))]),
                               E=Em))
    best1 = {m: min((s for s in stage1 if s["m"] == m), key=lambda s: s["cal_rms_pp"]) for m in M_SHAPES}
    c0_by_m = {m: best1[m]["c0"] for m in M_SHAPES}
    for m in M_SHAPES:
        b = best1[m]
        print(f"stage1 m={m}: c0={b['c0']:.4f} k_d={b['k_d']} D_d={b['D_d']} cal {b['cal_rms_pp']:.2f} pp, "
              f"held-out behind 60/75 {b['heldout_behind_60_75_pp']:.2f} pp")

    # ---------- stage 2: parent scan
    cfgs = [dict(zip(GRID, vals)) for vals in itertools.product(*GRID.values())]
    print(f"stage2: {len(cfgs)} parent configurations x {len(M_SHAPES)} shapes")
    t2 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers, initializer=_init) as ex:
        results = list(ex.map(run_cfg, cfgs, [c0_by_m] * len(cfgs), chunksize=8))
    t2 = time.perf_counter() - t2
    print(f"stage2 wall {t2:.1f} s")

    cal = T.mask("ahead", CAL_AHEAD["times"], 40, CAL_AHEAD["xi"])
    sets = {
        "cal_ahead_30_45_40kb": cal,
        "heldout_ahead_10_40kb": T.mask("ahead", (10,), 40, CAL_AHEAD["xi"]),
        "heldout_ahead_60_40kb": T.mask("ahead", (60,), 40, CAL_AHEAD["xi"]),
        "heldout_ahead_20kb_10to60": T.mask("ahead", (10, 30, 45, 60), 20, CAL_AHEAD["xi"]),
        "heldout_ahead_80kb_10to60": T.mask("ahead", (10, 30, 45, 60), 80, CAL_AHEAD["xi"]),
    }
    ter75 = T.mask("ahead", (75,), 40)
    near = {t: T.mask("ahead", (t,), 40, DATA.NEAR) for t in (10, 30, 45, 60)}
    rows = []
    for res in results:
        for m in M_SHAPES:
            Rm, Em = res["per_m"][m]["R"], res["per_m"][m]["E"]
            row = dict(res["cfg"], m=m, c0=c0_by_m[m])
            for name, msk in sets.items():
                row[name + "_rms_pp"] = rms(Rm[msk], T.R[msk])
            row["ter75_raw_rms_pp"] = rms(Em[ter75], T.E[ter75])
            for t, msk in near.items():
                row[f"model_near_R_t{int(t)}_pp"] = float(np.nanmean(Rm[msk]) * 100)
            row.update({f"sigma_front_t{int(t)}": s for t, s in zip(OBS, res["diag"]["sigma_front_at"])})
            row["sigma_front_max"] = res["diag"]["sigma_front_max"]
            row["torque_front_max_pN_nm_P24"] = M.torque_pN_nm(res["diag"]["sigma_front_max"])
            row["ledger_rel_err"] = res["diag"]["ledger_rel_err"]
            rows.append(row)
    data_near = {t: float(np.nanmean(T.R[msk]) * 100) for t, msk in near.items()}

    # ---------- comparators
    nulls = {}
    E0 = np.zeros_like(T.E)
    nulls["N0_zero"] = (E0, E0)
    nulls["N1_harju_eq5"] = null_table("N1", T)
    best_n2, best_val = None, np.inf
    for A in np.linspace(0.0, 0.3, 61):
        for lam in (10, 20, 30, 50, 75, 100, 150, 200, 300, 400):
            Em, Rm = null_table("N2", T, A, lam)
            v = rms(Rm[cal], T.R[cal])
            if v < best_val:
                best_val, best_n2 = v, (A, lam, Em, Rm)
    nulls[f"N2_fit_A{best_n2[0]:.3f}_lam{best_n2[1]}"] = (best_n2[2], best_n2[3])
    null_rows = []
    for name, (Em, Rm) in nulls.items():
        r = dict(name=name)
        for sname, msk in sets.items():
            r[sname + "_rms_pp"] = rms(Rm[msk], T.R[msk])
        r["ter75_raw_rms_pp"] = rms(Em[ter75], T.E[ter75])
        for t, msk in near.items():
            r[f"near_R_t{int(t)}_pp"] = float(np.nanmean(Rm[msk]) * 100)
        null_rows.append(r)

    # ---------- selection
    ranked = sorted(rows, key=lambda r: r["cal_ahead_30_45_40kb_rms_pp"])
    best = ranked[0]
    good = [r for r in ranked if r["cal_ahead_30_45_40kb_rms_pp"] <= 1.1 * best["cal_ahead_30_45_40kb_rms_pp"]]

    def summary(rs, key):
        v = np.array([r[key] for r in rs], float)
        return dict(min=float(np.nanmin(v)), median=float(np.nanmedian(v)), max=float(np.nanmax(v)))

    held_keys = [k for k in best if k.startswith("heldout") or k.startswith("ter75") or k.startswith("model_near")]
    report = dict(
        wall_s_total=time.perf_counter() - t_start, wall_s_stage2=t2, n_configs=len(cfgs),
        fork=dict(v=T.v, t_init=T.t_init),
        stage1_best={m: {k: v for k, v in best1[m].items() if k != "E"} for m in M_SHAPES},
        data_near_R_pp=data_near,
        best=best, n_good=len(good), good_set_summary={k: summary(good, k) for k in held_keys},
        good_set_fraction_positive_near_t10=float(np.mean([r["model_near_R_t10_pp"] > 0 for r in good])),
        all_fraction_positive_near_t10=float(np.mean([r["model_near_R_t10_pp"] > 0 for r in rows])),
        comparators=null_rows,
        max_ledger_rel_err=float(max(r["ledger_rel_err"] for r in rows)),
    )
    (out / "scan_rows.json").write_text(json.dumps(rows, default=float))
    (out / "stage1.json").write_text(json.dumps([{k: v for k, v in s.items() if k != "E"} for s in stage1]))
    (out / "summary.json").write_text(json.dumps(report, indent=1, default=float))
    best_res = next(r for r in results if r["cfg"] == {k: best[k] for k in GRID})
    np.savez_compressed(out / "best_and_data.npz",
                        rec_time=T.time, rec_scale=T.scale, rec_xi=T.xi, rec_arm=T.arm, rec_side=T.side,
                        data_E=T.E, data_R=T.R,
                        best_E=best_res["per_m"][best["m"]]["E"], best_R=best_res["per_m"][best["m"]]["R"],
                        behind_E=best1[best["m"]]["E"],
                        n2_E=nulls[[k for k in nulls if k.startswith("N2")][0]][0],
                        n2_R=nulls[[k for k in nulls if k.startswith("N2")][0]][1],
                        n1_E=nulls["N1_harju_eq5"][0], n1_R=nulls["N1_harju_eq5"][1])
    (out / "best_sigma_profiles.json").write_text(json.dumps(best_res["diag"]["sigma_profiles"]))
    print(json.dumps({k: report[k] for k in ("best", "n_good", "data_near_R_pp",
                                              "good_set_fraction_positive_near_t10",
                                              "all_fraction_positive_near_t10", "max_ledger_rel_err")},
                     indent=1, default=float))
    for r in null_rows:
        print(r)


if __name__ == "__main__":
    main()
