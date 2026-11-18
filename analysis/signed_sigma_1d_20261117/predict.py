"""Refinement check, perturbation predictions and figure for the selected fits.

Reads results/summary.json, scan_rows.json, stage1.json written by run_scan.py.
Perturbations (all relative to each run's own t=0 state, same observation operator):
  dGapR   : gapr_stim=1, gapr_twist=0
  gyrase- : sigma0 x0.7, k x0.7, k_d x0.7 (compaction scale s_ref kept at WT |sigma0|)
Run: python analysis/signed_sigma_1d_20261117/predict.py
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import data as DATA  # noqa: E402
import model as M  # noqa: E402
import run_scan as S  # noqa: E402

RES = HERE / "results"


def evaluate(p, T, c0, m, s_ref):
    out = M.run(p, T.fork_t, T.fork_x, [0.0] + S.OBS)
    snaps = {t: out["snaps"][min(out["snaps"], key=lambda k: abs(k - t))] for t in S.OBS}
    gref = M.g_of_sigma(np.array([p.sigma0]), p, c0, m, s_ref)[0]
    g = {t: M.g_of_sigma(snaps[t]["sigma"], p, c0, m, s_ref) for t in S.OBS}
    Em, Rm = S.model_E_table(g, T, p.dx, gref)
    sf = out["sigma_front"]
    led = out["ledger"]
    return dict(E=Em, R=Rm, snaps=snaps, sigma_front=sf, ledger=led,
                ledger_rel_err=float(np.abs(out["ledger_err"]).max() / led["initial"]))


def near_stats(res, T):
    o = {}
    for t in (10, 30, 45, 60):
        msk = T.mask("ahead", (t,), 40, DATA.NEAR)
        o[f"near_R_t{t}_pp"] = float(np.nanmean(res["R"][msk]) * 100)
    for t in (30, 45, 60, 75):
        msk = T.mask("behind", (t,), 40, (-100.0, -40.0))
        o[f"newborn_E_t{t}_pp"] = float(np.nanmean(res["E"][msk]) * 100)
    return o


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", choices=["declared", "diagnostic"], default="diagnostic")
    ap.add_argument("--dx", type=float, default=0.5)
    ap.add_argument("--dt", type=float, default=0.00125)
    args = ap.parse_args()
    global RES
    S._init()
    T = S._T
    if args.source == "declared":
        summ = json.loads((RES / "summary.json").read_text())
        rows = json.loads((RES / "scan_rows.json").read_text())
        best = summ["best"]
        m = int(best["m"])
        s1 = summ["stage1_best"][str(m)]
        stage1 = {str(k): v for k, v in summ["stage1_best"].items()}
        key = "cal_ahead_30_45_40kb_rms_pp"
        good = sorted(rows, key=lambda r: r[key])
        good = [r for r in good if r[key] <= 1.1 * good[0][key]]
    else:
        # POST-HOC: local daughters (D_d=0, k_d=0.02: stage-1 best local value for both m),
        # c0 from the diagnostic row; good set = rows matching the data sign pattern and all
        # four near-band means within 2.5 pp.
        dres = RES / "diagnostic_local_c0"
        summ = json.loads((dres / "summary.json").read_text())
        rows = json.loads((dres / "rows.json").read_text())
        best = summ["best"]
        m = int(best["m"])
        s1 = dict(c0=best["c0"], k_d=0.02, D_d=0.0)
        data_near = {10: 3.24, 30: -2.00, 45: -5.41, 60: -4.79}
        good = [r for r in rows if r["admissible"] and r["near_t10_pp"] > 0
                and all(r[f"near_t{t}_pp"] < 0 for t in (30, 45, 60))
                and all(abs(r[f"near_t{t}_pp"] - data_near[t]) < 2.5 for t in data_near)]
        stage1 = None
        RES = dres

    def params(r, **over):
        cfg = {k: r[k] for k in S.GRID}
        cfg.update(k_d=s1["k_d"], D_d=s1["D_d"], dx=args.dx, dt=args.dt)
        cfg.update(over)
        return S.make_params(cfg)

    report = dict(source=args.source, resolution=dict(dx=args.dx, dt=args.dt),
                  best_cfg={k: best[k] for k in S.GRID}, m=m, c0=s1["c0"], daughters=dict(k_d=s1["k_d"], D_d=s1["D_d"]))

    # refinement of the best fit
    cal = T.mask("ahead", S.CAL_AHEAD["times"], 40, S.CAL_AHEAD["xi"])
    h10 = T.mask("ahead", (10,), 40, S.CAL_AHEAD["xi"])
    h60 = T.mask("ahead", (60,), 40, S.CAL_AHEAD["xi"])
    ref = {}
    for dx, dt in ((1.0, 0.02), (1.0, 0.005), (0.5, 0.00125), (0.25, 0.0003125)):
        p = params(best, dx=dx, dt=dt)
        r = evaluate(p, T, s1["c0"], m, abs(p.sigma0))
        ref[f"dx{dx}_dt{dt}"] = dict(cal_rms_pp=S.rms(r["R"][cal], T.R[cal]), h10_rms_pp=S.rms(r["R"][h10], T.R[h10]),
                                    h60_rms_pp=S.rms(r["R"][h60], T.R[h60]), ledger_rel_err=r["ledger_rel_err"],
                                    **near_stats(r, T))
    report["refinement"] = ref

    # perturbations for best and across the good set
    pert = {}
    wt_best = evaluate(params(best), T, s1["c0"], m, abs(best["sigma0"]))
    no_gapr = evaluate(params(best, gapr_stim=1.0, gapr_twist=0.0), T, s1["c0"], m, abs(best["sigma0"]))
    gyr_cfg = dict(sigma0=0.7 * best["sigma0"], k_per_min=0.7 * best["k_per_min"], k_d=0.7 * s1["k_d"])
    gyr = evaluate(params(best, **gyr_cfg), T, s1["c0"], m, abs(best["sigma0"]))
    for name, r in (("WT", wt_best), ("dGapR", no_gapr), ("gyrase_minus", gyr)):
        led = r["ledger"]
        injected = led["fork_sink"] + led["removed"] + led["capped"]
        pert[name] = dict(**near_stats(r, T),
                          sigma_front_t=[float(np.interp(t, r["sigma_front"][:, 0], r["sigma_front"][:, 1])) for t in S.OBS],
                          torque_front_max_pN_nm_P24=float(M.torque_pN_nm(r["sigma_front"][:, 1].max())),
                          share_fork_sink=led["fork_sink"] / injected if injected else float("nan"),
                          share_distributed=led["removed"] / injected if injected else float("nan"),
                          share_swivel_cap=led["capped"] / injected if injected else float("nan"))
    report["perturbations_best"] = pert

    deltas = []
    for r in good:
        mm = int(r["m"])
        c0 = r["c0"]
        wt = near_stats(evaluate(params(r), T, c0, mm, abs(r["sigma0"])), T)
        ng = near_stats(evaluate(params(r, gapr_stim=1.0, gapr_twist=0.0), T, c0, mm, abs(r["sigma0"])), T)
        deltas.append({f"dGapR_minus_WT_near_t{t}_pp": ng[f"near_R_t{t}_pp"] - wt[f"near_R_t{t}_pp"] for t in (10, 30, 45, 60)})
    report["good_set_dGapR"] = {k: dict(min=float(min(d[k] for d in deltas)), max=float(max(d[k] for d in deltas)),
                                        n=len(deltas), n_negative=int(sum(d[k] < 0 for d in deltas)))
                                for k in deltas[0]}
    (RES / "predictions.json").write_text(json.dumps(report, indent=1, default=float))
    print(json.dumps(report, indent=1, default=float))
    figure(T, wt_best, no_gapr, gyr, summ, best)


def figure(T, wt, ng, gyr, summ, best):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = np.load(HERE / "results" / "best_and_data.npz", allow_pickle=False)
    fig = plt.figure(figsize=(13, 7.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 12)
    col = dict(right="#1f77b4", left="#ff7f0e")
    for j, t in enumerate((10, 30, 45, 60)):
        ax = fig.add_subplot(gs[0, 3 * j:3 * j + 3])
        for arm in ("right", "left"):
            msk = T.mask("ahead", (t,), 40, (5, 305)) & (T.arm == arm)
            ax.plot(T.xi[msk], 100 * T.R[msk], "o", ms=3, color=col[arm], alpha=0.7, label=f"data {arm}")
        msk = T.mask("ahead", (t,), 40, (5, 305)) & (T.arm == "right")
        o = np.argsort(T.xi[msk])
        ax.plot(T.xi[msk][o], 100 * wt["R"][msk][o], "k-", lw=2, label="signed-$\\sigma$ model")
        ax.plot(T.xi[msk][o], 100 * d["n2_R"][msk][o], "--", color="grey", label="fitted exponential (N2)")
        ax.plot(T.xi[msk][o], 100 * ng["R"][msk][o], ":", color="crimson", lw=1.8, label="model, GapR off")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_title(f"{t} min" + (" (held out)" if t in (10, 60) else " (calibration)"), fontsize=10)
        ax.set_xlabel("distance ahead of fork (kb)")
        if j == 0:
            ax.set_ylabel("40-kb distance change vs far band (%)")
            ax.legend(fontsize=7, loc="lower right")
        ax.set_ylim(-14, 12)
    ax = fig.add_subplot(gs[1, 0:4])
    ts = np.array([10, 30, 45, 60])
    for arm in ("right", "left"):
        y = [np.nanmean(T.R[T.mask("ahead", (t,), 40, DATA.NEAR) & (T.arm == arm)]) * 100 for t in ts]
        ax.plot(ts, y, "o", color=col[arm], ms=7, label=f"data {arm}")
    for name, r, sty in (("model WT", wt, "k-o"), ("GapR off", ng, "r:o"), ("gyrase -30%", gyr, "g--o")):
        y = [np.nanmean(r["R"][T.mask("ahead", (t,), 40, DATA.NEAR)]) * 100 for t in ts]
        ax.plot(ts, y, sty, label=name, ms=4)
    y = [np.nanmean(d["n2_R"][T.mask("ahead", (t,), 40, DATA.NEAR)]) * 100 for t in ts]
    ax.plot(ts, y, "--", color="grey", label="fitted exponential (N2)")
    y = [np.nanmean(d["n1_R"][T.mask("ahead", (t,), 40, DATA.NEAR)]) * 100 for t in ts]
    ax.plot(ts, y, "-.", color="purple", label="Harju Eq. 5 (N1)")
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("near band (25-105 kb ahead) minus far (%)")
    ax.set_title("contrast (what the fit used)", fontsize=10)
    ax.legend(fontsize=7, ncol=2)
    ax = fig.add_subplot(gs[1, 4:8])
    for band, mk, lab in ((DATA.NEAR, "o", "near"), (DATA.FAR, "s", "far")):
        for arm in ("right", "left"):
            y = [np.nanmean(T.E[T.mask("ahead", (t,), 40, band) & (T.arm == arm)]) * 100 for t in ts]
            ax.plot(ts, y, mk, color=col[arm], ms=6, mfc="none" if lab == "far" else None,
                    label=f"data {lab} {arm}")
        y = [np.nanmean(wt["E"][T.mask("ahead", (t,), 40, band)]) * 100 for t in ts]
        ax.plot(ts, y, "k-" + mk, ms=4, mfc="none" if lab == "far" else None, label=f"model {lab}")
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("raw 40-kb distance change vs t = 0 (%)")
    ax.set_title("raw values: model far band extends", fontsize=10)
    ax.legend(fontsize=6.5, ncol=2)
    ax = fig.add_subplot(gs[1, 8:12])
    s0 = best["sigma0"]
    for t, c in zip((10, 30, 45, 60, 75), plt.cm.viridis(np.linspace(0, 0.9, 5))):
        sn = wt["snaps"][t]
        i = sn["i_f"]
        dxk = 2025.0 / sn["sigma"].size
        xi = ((np.arange(sn["sigma"].size) + 0.5) * dxk)[i:] - sn["xf"]
        sel = xi <= 400
        ax.plot(xi[sel], sn["sigma"][i:][sel], color=c, label=f"{t} min")
    ax.axhline(s0, color="k", ls="--", lw=0.8)
    ax.axhline(0, color="k", lw=0.5)
    ax.axhline(-s0, color="k", ls=":", lw=0.8)
    ax.text(395, s0, "$\\sigma_0$", ha="right", va="bottom", fontsize=8)
    ax.text(395, -s0, "$|\\sigma_0|$: compaction above", ha="right", va="bottom", fontsize=8)
    ax.set_xlabel("distance ahead of fork (kb)")
    ax.set_ylabel("model superhelical density $\\sigma$")
    ax.legend(fontsize=7)
    fig.savefig(RES / "signed_sigma_fit.png", dpi=160)
    fig.savefig(RES / "signed_sigma_fit.pdf")
    print("figure written")


if __name__ == "__main__":
    main()
