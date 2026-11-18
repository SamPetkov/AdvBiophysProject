"""Final figure and numbers: the two regimes of the corrected signed-sigma model versus data.

Regime A ("relaxing parent", homogeneous transport): sigma0=-0.03, D=90 kb^2/s, k=0, phi=0.8,
  cap=0.06 (best contrast fit with positive 10-min contrast in the corrected diagnostic).
Regime B ("closed domains at cap"): sigma0=-0.03, D=90, k=0, phi=0, cap=0.12, closed barriers
  every 200 kb, averaged over 4 lattice phases.
Both: c0=0.08, m=1, local daughters (k_d=0.02). GapR-off variants: gapr_stim=1, gapr_twist=0.
Writes results/final_regimes.json and results/signed_sigma_regimes.png/.pdf.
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
import run_barrier_scan as B  # noqa: E402
import run_scan as S  # noqa: E402

REG = {
    "A relaxing parent": dict(sigma0=-0.03, D_kb2_per_s=90.0, k_per_min=0.0, phi=0.8, sigma_cap=0.06,
                              barrier_spacing=float("inf"), barrier_perm=1.0),
    "B closed domains at cap": dict(sigma0=-0.03, D_kb2_per_s=90.0, k_per_min=0.0, phi=0.0, sigma_cap=0.12,
                                    barrier_spacing=200.0, barrier_perm=0.0),
}
TS = (10, 30, 45, 60)


def band(arr, T, t, b, arm=None):
    msk = T.mask("ahead", (t,), 40, b)
    if arm:
        msk &= T.arm == arm
    return float(np.nanmean(arr[msk]) * 100)


def main():
    S._init()
    T = S._T
    out = {}
    curves = {}
    for name, cfg in REG.items():
        for gapr in (True, False):
            over = {} if gapr else dict(gapr_stim=1.0, gapr_twist=0.0)
            acc, smax = B.tables(cfg, [0.08], **over)
            Em, Rm = acc[0.08]
            key = name + ("" if gapr else " | GapR off")
            curves[key] = (Em, Rm)
            out[key] = dict(cfg=cfg, sigma_front_max=smax,
                            torque_front_max_pN_nm=float(M.torque_pN_nm(smax)),
                            near_raw={t: band(Em, T, t, DATA.NEAR) for t in TS},
                            far_raw={t: band(Em, T, t, DATA.FAR) for t in TS},
                            near_contrast={t: band(Rm, T, t, DATA.NEAR) for t in TS},
                            cal_raw_rms_pp=S.rms(Em[T.mask("ahead", (30, 45), 40, S.CAL_AHEAD["xi"])],
                                                 T.E[T.mask("ahead", (30, 45), 40, S.CAL_AHEAD["xi"])]))
    out["data"] = {arm: dict(near_raw={t: band(T.E, T, t, DATA.NEAR, arm) for t in TS},
                             far_raw={t: band(T.E, T, t, DATA.FAR, arm) for t in TS},
                             near_contrast={t: band(T.R, T, t, DATA.NEAR, arm) for t in TS}) for arm in ("right", "left")}
    out["raw_rms_zero_model"] = S.rms(np.zeros(int(T.mask("ahead", (30, 45), 40, S.CAL_AHEAD["xi"]).sum())),
                                      T.E[T.mask("ahead", (30, 45), 40, S.CAL_AHEAD["xi"])])
    (HERE / "results" / "final_regimes.json").write_text(json.dumps(out, indent=1, default=float))

    # sigma snapshots (phase 0) for the profile panel
    snaps = {}
    for name, cfg in REG.items():
        p = B.params(cfg, 0.0)
        o = M.run(p, T.fork_t, T.fork_x, list(map(float, TS)))
        snaps[name] = {t: o["snaps"][min(o["snaps"], key=lambda k: abs(k - t))] for t in TS}

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.4), constrained_layout=True)
    col = dict(right="#1f77b4", left="#ff7f0e")
    mcol = {"A relaxing parent": "#2a9d8f", "B closed domains at cap": "#7b2cbf"}
    ts = np.array(TS)
    for ax, kind, ylab in ((axs[0, 0], "near_raw", "near band 25-105 kb ahead, raw (%)"),
                           (axs[0, 1], "far_raw", "far band 195-305 kb ahead, raw (%)"),
                           (axs[0, 2], "near_contrast", "near minus far band (%)")):
        for arm in ("right", "left"):
            ax.plot(ts, [out["data"][arm][kind][t] for t in TS], "o", ms=8, color=col[arm], label=f"data {arm} arm")
        for name in REG:
            ax.plot(ts, [out[name][kind][t] for t in TS], "-o", ms=4, color=mcol[name], label=name)
            ax.plot(ts, [out[name + " | GapR off"][kind][t] for t in TS], ":", color=mcol[name], label=name + ", GapR off")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlabel("time (min)")
        ax.set_ylabel(ylab)
    axs[0, 0].legend(fontsize=7)
    axs[0, 0].set_title("A extends near band at 30-60 min; B compacts from the start", fontsize=9)
    axs[0, 1].set_title("A relaxes and extends the far band; B leaves it at baseline", fontsize=9)
    axs[0, 2].set_title("contrast: A gets the sign sequence only via the far band", fontsize=9)
    for j, name in enumerate(REG):
        ax = axs[1, j]
        for t, c in zip(TS, plt.cm.viridis(np.linspace(0, 0.85, len(TS)))):
            sn = snaps[name][t]
            dxk = 2025.0 / sn["sigma"].size
            xi = (np.arange(sn["sigma"].size) + 0.5) * dxk - sn["xf"]
            sel = (xi > 0) & (xi <= 400)
            ax.plot(xi[sel], sn["sigma"][sel], color=c, label=f"{t} min")
        ax.axhline(-0.03, color="k", ls="--", lw=0.8)
        ax.axhline(0.03, color="k", ls=":", lw=0.8)
        ax.axhline(0, color="k", lw=0.5)
        ax.text(398, -0.03, "native $\\sigma_0$", ha="right", va="bottom", fontsize=8)
        ax.text(398, 0.03, "$|\\sigma_0|$: compaction above", ha="right", va="bottom", fontsize=8)
        ax.set_title(f"regime {name.split()[0]}: model $\\sigma$ ahead (one barrier phase)", fontsize=9)
        ax.set_xlabel("distance ahead of fork (kb)")
        ax.set_ylabel("superhelical density $\\sigma$")
        ax.legend(fontsize=7)
    ax = axs[1, 2]
    ax.axis("off")
    txt = ("Why no constant-rate fork mechanism gives both:\n"
           "near-band loci are replicated 1-4 min later, so\n"
           "fork-frame states reach steady state within minutes\n"
           "of initiation (t = 3.4 min). A 10->30 min sign change\n"
           "needs a slow global variable (A: whole parent relaxes,\n"
           "far band extends), time-dependent rates, or a 10-min\n"
           "asynchrony artefact.\n\n"
           "Raw calibration RMS (30/45 min, 40 kb):\n"
           f"  no change {out['raw_rms_zero_model']:.2f} pp\n"
           f"  A {out['A relaxing parent']['cal_raw_rms_pp']:.2f} pp\n"
           f"  B {out['B closed domains at cap']['cal_raw_rms_pp']:.2f} pp\n"
           f"Max fork torque: A {out['A relaxing parent']['torque_front_max_pN_nm']:.0f}, "
           f"B {out['B closed domains at cap']['torque_front_max_pN_nm']:.0f} pN nm (P = 24 nm)")
    ax.text(0.0, 1.0, txt, va="top", ha="left", fontsize=9, family="monospace")
    fig.savefig(HERE / "results" / "signed_sigma_regimes.png", dpi=160)
    fig.savefig(HERE / "results" / "signed_sigma_regimes.pdf")
    print(json.dumps({k: v for k, v in out.items() if k != "data"}, indent=1, default=float))
    print(json.dumps(out["data"], indent=1))


if __name__ == "__main__":
    main()
