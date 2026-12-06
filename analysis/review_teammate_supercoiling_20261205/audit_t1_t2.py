"""T1 + T2: audit of the teammates' supercoiling-compaction model (Biophysics.pdf, Eqs. 1-20) against the
measured fork-registered 40-kb profile. Our review, 5 Dec 2026 (approved brief, BRIEF.md section 6).

T1  their model as written; with the corrected remaining-length distribution (exponential, F2); with a
    self-consistent baseline (F3); rho scan (F1); range vs the 25-105 kb readout band (F4).
T2  measured 40-kb relative extension vs distance from the fork, from the authors' deposited inferred-model
    means (Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv, fork bins from
    analysis/reproduction_bridge_tests/inputs/fork_positions.csv). Fit c0 + A exp(-(d-20 kb)/lambda) ahead of
    the fork; with exponential sampling their model has exactly this shape with lambda = L0. Then a linear
    proxy of fork-spread dilution (Gaussian fork SD 220 / 355 kb from our C1 docs) - NOT the inference.

Writes results/teammate_model_audit.json and results/fig_teammate_supercoiling_audit.{png,pdf}.
"""
from __future__ import annotations

import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import optimize  # noqa: E402

from check_model import ALPHA, S0, Cw, p_E1, p_exp, sbar, sig_star_approx  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "results"
PROF = ROOT / "Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv"
FORKS = ROOT / "analysis/reproduction_bridge_tests/inputs/fork_positions.csv"
TEAL, BERRY, ORANGE, INK, MUTED = "#0F7AA8", "#B8336A", "#C77D14", "#333333", "#8A949A"
SIG_THEIRS = 0.00206          # sigma* that reproduces their -2.1 % (E1, window starting at the fork); see check_model
BAND = (25.0, 105.0)          # C1/C2 "near" band, kb ahead (40-kb pair centres)
FAR = (195.0, 305.0)
SPREADS = (220.0, 355.0)      # fork SD across cells, kb (C1: Hi-C column sums; gDNA fit)
TIMES = (30.0, 45.0, 60.0)


def model_profile(d_kb, sig, p):
    """40-kb pair centred d kb ahead of the fork -> window start x = d - 20 kb (their Eq. 20). d < 20: window
    straddles the fork; we give it the value at x = 0 (favours their model)."""
    return np.array([Cw(max(d - 20.0, 0.0) * 1e3, sbar(sig), p) for d in np.atleast_1d(d_kb)])


def load_measured():
    rows = np.genfromtxt(PROF, delimiter=",", names=True)
    forks = np.genfromtxt(FORKS, delimiter=",", names=True)
    out = {}
    for t in TIMES:
        fr = forks[forks["time_min"] == t][0]
        rb, lb = int(fr["right_fork_bin"]), int(fr["left_fork_bin"])
        sel = rows[rows["time_min"] == t]
        rel = {}
        for c in (1, 2):
            s = sel[sel["copy"] == c]
            rel[c] = dict(zip(s["bin_one_based"].astype(int), s["relative_extension"]))
        # ahead of the fork the region is unreplicated (copies identical); behind, average the two copies
        mean_rel = {b: 0.5 * (rel[1][b] + rel[2][b]) for b in rel[1]}
        ter = (rb + lb) // 2
        arms = {}
        # right fork moves to higher bins (towards ter); left fork to lower bins
        arms["right"] = {(b - rb) * 10.0: mean_rel[b] for b in range(max(1, rb - 30), ter + 1)}
        arms["left"] = {(lb - b) * 10.0: mean_rel[b] for b in range(ter, min(405, lb + 30) + 1)}
        out[t] = dict(right_fork_bin=rb, left_fork_bin=lb, arms=arms)
    return out


def fit_ahead(d, y):
    m = (d >= 20) & (d <= 300)
    f = lambda dd, c0, A, lam: c0 + A * np.exp(-(dd - 20.0) / lam)  # noqa: E731
    p, cov = optimize.curve_fit(f, d[m], y[m], p0=(-0.02, -0.05, 50.0), bounds=([-1, -1, 1], [1, 1, 2000]))
    se = np.sqrt(np.diag(cov))
    res = y[m] - f(d[m], *p)
    return dict(c0=p[0], A=p[1], lambda_kb=p[2], se=dict(c0=se[0], A=se[1], lambda_kb=se[2]),
                rms_resid=float(np.sqrt(np.mean(res ** 2))), n=int(m.sum()), d_range_kb=[20, 300])


def band_mean(d, y, lo, hi):
    m = (d >= lo) & (d <= hi)
    return float(np.mean(y[m]))


def sigma_for_amplitude(A, L0_kb):
    """sigma* such that the corrected (exponential) model has Cw(0) = A for domain mean L0 (alpha = 0.8)."""
    L0 = L0_kb * 1e3

    def pe(L):
        return np.exp(-L / L0) / L0

    pe.sf = lambda a: np.exp(-a / L0)
    g = lambda s: Cw(0, sbar(s), pe) - A  # noqa: E731
    lo, hi = 1e-7, 0.3
    if g(lo) * g(hi) > 0:
        return None
    return optimize.brentq(g, lo, hi)


def spread_proxy(sig, spread_kb):
    d = np.arange(-1500.0, 1500.0 + 1e-9, 5.0)
    prof = np.zeros_like(d)
    pos = d >= 0
    prof[pos] = [Cw(max(x - 20.0, 0.0) * 1e3, sbar(sig), p_exp) for x in d[pos]]
    k = np.exp(-0.5 * (d / spread_kb) ** 2)
    k /= k.sum()
    conv = np.convolve(prof, k, mode="same")
    return d, prof, conv


def main():
    OUT.mkdir(exist_ok=True)
    res = {"inputs": {"profiles": str(PROF.relative_to(ROOT)), "forks": str(FORKS.relative_to(ROOT)),
                      "their_table": "sigma0=-0.025, b=10.5, c=0.7, alpha=0.8, L0=10 kb, sigma_tg=0.010, eps_g=0.025, "
                                     "sigma_tI=-0.040, eps_I=0.012, lp=50 nm, w=40 kb",
                      "sigma_star_reproducing_their_2p1pct": SIG_THEIRS}}
    # ---- T1: rho scan ----
    rhos = np.linspace(0.41, 0.95, 55)
    scan = []
    sb0 = sbar(S0)
    for r in rhos:
        s = sig_star_approx(r)
        sb = sbar(s)
        scan.append(dict(rho=r, sigma_star=s, sbar=sb, in_domain_alpha=np.sqrt((1 - sb) / ALPHA) - 1,
                         in_domain_selfconsistent=np.sqrt((1 - sb) / (1 - sb0)) - 1,
                         window_at_fork_E1=Cw(0, sb, p_E1), window_at_fork_exp=Cw(0, sb, p_exp),
                         window_at_fork_exp_selfconsistent=Cw(0, sb, p_exp, base_unc=1 - sb0)))
    res["T1_rho_scan"] = scan
    res["T1_selfconsistent_baseline_uncoiled_fraction_at_sigma0"] = 1 - sb0
    dgrid = np.arange(20.0, 301.0, 5.0)
    res["T1_profiles"] = {
        "d_kb": dgrid.tolist(),
        "as_written_E1": model_profile(dgrid, SIG_THEIRS, p_E1).tolist(),
        "corrected_exp": model_profile(dgrid, SIG_THEIRS, p_exp).tolist(),
    }
    for name, p in (("as_written_E1", p_E1), ("corrected_exp", p_exp)):
        y = np.array(res["T1_profiles"][name])
        res[f"T1_band_{name}"] = dict(near=band_mean(dgrid, y, *BAND), far=band_mean(dgrid, y, *FAR),
                                      at_20kb=float(y[0]))
    # exponential sampling => exact exponential decay with length L0 beyond x = 0 (memoryless); check numerically
    y = np.array(res["T1_profiles"]["corrected_exp"])
    pred = y[0] * np.exp(-(dgrid - 20.0) / 10.0)
    res["T1_check_exp_profile_is_exponential_L0"] = float(np.max(np.abs(y - pred)))
    # ---- T2: measured profile ----
    meas = load_measured()
    res["T2_measured"] = {}
    for t, m in meas.items():
        e = {"right_fork_bin": m["right_fork_bin"], "left_fork_bin": m["left_fork_bin"]}
        for arm, dd in m["arms"].items():
            d = np.array(sorted(dd))
            yv = np.array([dd[k] for k in d])
            fit = fit_ahead(d, yv)
            fit["near_minus_far"] = band_mean(d, yv, *BAND) - band_mean(d, yv, *FAR)
            fit["sigma_star_needed_if_L0_equals_lambda"] = sigma_for_amplitude(fit["A"], fit["lambda_kb"])
            fit["sigma_star_needed_if_L0_10kb"] = sigma_for_amplitude(fit["A"], 10.0)
            e[arm] = fit
            e[arm + "_profile"] = {"d_kb": d.tolist(), "rel_ext": yv.tolist()}
        res["T2_measured"][str(int(t))] = e
    # ---- T2: fork-spread dilution (linear proxy) ----
    res["T2_spread_proxy"] = {"note": "linear average of the corrected single-cell profile over a Gaussian fork "
                                      "spread; not the authors' inference (that would be T3)"}
    proxy_curves = {}
    for sf in SPREADS:
        d, prof, conv = spread_proxy(SIG_THEIRS, sf)
        nb = band_mean(d, conv, *BAND) - band_mean(d, conv, *FAR)
        nb0 = band_mean(d, prof, *BAND) - band_mean(d, prof, *FAR)
        res["T2_spread_proxy"][f"SD_{int(sf)}kb"] = dict(near_minus_far_single_fork=nb0, near_minus_far_spread=nb,
                                                         peak_single=float(prof.min()), peak_spread=float(conv.min()))
        proxy_curves[sf] = (d, prof, conv)
    (OUT / "teammate_model_audit.json").write_text(json.dumps(res, indent=1, default=float))
    figure(res, meas, proxy_curves)
    print(json.dumps({k: v for k, v in res.items() if k.startswith("T1_band") or k == "T2_spread_proxy"
                      or k == "T1_check_exp_profile_is_exponential_L0"}, indent=1, default=float))
    for t, e in res["T2_measured"].items():
        for arm in ("right", "left"):
            f = e[arm]
            print(f"{t} min {arm:5s}: c0 {f['c0']*100:+.2f} %, A {f['A']*100:+.2f} %, lambda {f['lambda_kb']:.0f} "
                  f"+/- {f['se']['lambda_kb']:.0f} kb, rms {f['rms_resid']*100:.2f} %, near-far {f['near_minus_far']*100:+.2f} pp, "
                  f"sigma* (L0=lambda) {f['sigma_star_needed_if_L0_equals_lambda']}, sigma* (L0=10) {f['sigma_star_needed_if_L0_10kb']}")


def figure(res, meas, proxy_curves):
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#888888", "axes.labelcolor": INK, "xtick.color": "#555555",
                         "ytick.color": "#555555"})
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.6))
    # (a) rho scan
    ax = axs[0]
    sc = res["T1_rho_scan"]
    r = [s["rho"] for s in sc]
    ax.axhline(0, color="#BBBBBB", lw=0.8)
    ax.plot(r, [100 * s["window_at_fork_E1"] for s in sc], color=TEAL, lw=2, label="as written (E₁, α = 0.8)")
    ax.plot(r, [100 * s["window_at_fork_exp"] for s in sc], color=BERRY, lw=2, ls="--", label="corrected sampling (exponential)")
    ax.plot(r, [100 * s["window_at_fork_exp_selfconsistent"] for s in sc], color=ORANGE, lw=2, ls="-.",
            label="corrected sampling + self-consistent baseline")
    ax.set_ylim(-15, 35)
    ax.text(0.94, 0.4, "expansion", fontsize=8, color=MUTED, ha="right")
    ax.text(0.94, -1.3, "compression", fontsize=8, color=MUTED, ha="right")
    ax.set_xlabel("ρ = k_z / k_g  (not given in the PDF)")
    ax.set_ylabel("40-kb window starting at the fork (%)")
    ax.set_title("(a) prediction depends on ρ and on two choices", fontsize=10, loc="left")
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    ax.annotate("Eq. 4 gives σ* ≤ 0\nfor ρ ≤ 0.40", xy=(0.415, -14.3), fontsize=8, color=MUTED)
    # (b) profile vs distance, model vs measured
    ax = axs[1]
    ax.axvspan(*BAND, color="#EEEEEE", zorder=0)
    ax.text(np.mean(BAND), 5.2, "C1/C2 'near' band", ha="center", fontsize=8, color=MUTED)
    ax.axhline(0, color="#BBBBBB", lw=0.8)
    m45 = meas[45.0]
    for arm, mk in (("right", "o"), ("left", "s")):
        dd = m45["arms"][arm]
        d = np.array(sorted(dd))
        y = np.array([dd[k] for k in d])
        keep = (d >= -100) & (d <= 300)
        ax.plot(d[keep], 100 * y[keep], mk, ms=3.5, color=INK, alpha=0.75, label=f"measured 45 min, {arm} arm")
    dg = np.array(res["T1_profiles"]["d_kb"])
    ax.plot(dg, 100 * np.array(res["T1_profiles"]["as_written_E1"]), color=TEAL, lw=2, label="their model as written (σ* = 0.0021)")
    ax.plot(dg, 100 * np.array(res["T1_profiles"]["corrected_exp"]), color=BERRY, lw=2, ls="--", label="same σ*, corrected sampling")
    ax.axvline(0, color=MUTED, lw=1, ls=":")
    ax.text(3, -14.5, "fork", fontsize=8, color=MUTED)
    ax.set_xlim(-100, 300)
    ax.set_ylim(-15, 15)
    ax.set_xlabel("distance ahead of the fork (kb, centre of 40-kb pair)")
    ax.set_ylabel("40-kb distance vs t = 0 (%)")
    ax.set_title("(b) range: model dies out in ~20 kb", fontsize=10, loc="left")
    ax.legend(fontsize=7.5, frameon=False, loc="upper right")
    # (c) fork-spread dilution proxy
    ax = axs[2]
    ax.axvspan(*BAND, color="#EEEEEE", zorder=0)
    ax.axhline(0, color="#BBBBBB", lw=0.8)
    d, prof, _ = proxy_curves[SPREADS[0]]
    ax.plot(d, 100 * prof, color=BERRY, lw=2, ls="--", label="one cell (corrected, σ* = 0.0021)")
    for sf, ls in zip(SPREADS, ("-", ":")):
        d, _, conv = proxy_curves[sf]
        ax.plot(d, 100 * conv, color=TEAL, lw=2, ls=ls, label=f"population, fork SD {int(sf)} kb")
    ax.set_xlim(-400, 600)
    ax.set_ylim(-5, 0.5)
    ax.set_xlabel("distance from the (mean) fork (kb)")
    ax.set_ylabel("40-kb distance vs t = 0 (%)")
    ax.set_title("(c) fork spread across cells dilutes it (linear proxy)", fontsize=10, loc="left")
    ax.legend(fontsize=8, frameon=False, loc="lower right")
    fig.suptitle("Teammates' supercoiling model (Biophysics.pdf): reproduction and checks — our review, 5 Dec 2026",
                 fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig_teammate_supercoiling_audit.{ext}", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
