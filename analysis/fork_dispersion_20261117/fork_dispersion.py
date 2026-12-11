"""Fork-position dispersion in the Le et al. 2013 synchronized Hi-C used by Harju et al.

Descriptive data check for audit item H7 and literature question Q8. No model of chromosome
mechanics is fitted here.

Input: the authors' own raw ("before_normalization") Hi-C maps, as read by their script
`.cache/4D_MaxEnt_analysis/Find_fork_positions_from_Hi-C.jl` (pinned commit 65451b7).
Step 1 reproduces their relative column sums exactly:
    rel_i(t) = [c_i(t) * N / sum c(t)] / [c_i(0) * N / sum c(0)],  c_i = column sum.
Step 2 fits a copy-number model in which the population is asynchronous:
    replicated fraction r(d, t) = Phi((t - d / v_arm - m) / sd)   (initiation time ~ N(m, sd^2)),
    rel(d, t) = (1 + a r) / mean_genome(1 + a r).
Parameters: m, sd (min), v_R, v_L (kb/min), a (copy-number read gain; 1 = proportional).
Fitted on 30/45/60 min (the times Harju use for their fork fit); 10 and 75 min are checked
out of sample. A synchronous fit (sd fixed at 0.01 min) is the comparison.
Step 3 (per-time, per-arm descriptive erf fits) gives a model-light spread estimate.

Outputs: results/fork_dispersion.json, results/fork_dispersion.png
"""
from __future__ import annotations

import json
import pathlib

import numpy as np
from scipy.optimize import least_squares
from scipy.special import ndtr

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HIC = ROOT / ".cache/4D_MaxEnt_analysis/Input_sims/crescentus_Hi-c/Data_Le_2013"
TIMES = (0, 10, 30, 45, 60, 75)
N = 405
BIN = 10.0                       # kb
HALF = N * BIN / 2.0             # ori-ter distance per arm (kb), arms meet at ter
# Harju model fork bins (fork_positions.csv, recovered author export)
HARJU_FORKS = {10: (19, 387), 30: (74, 332), 45: (115, 291), 60: (157, 249), 75: (198, 208)}


def rel_colsums():
    def cs(t):
        f = next(HIC.glob(f"*_{t}min_overlap_before_normalization.txt"))
        m = np.loadtxt(f)
        c = m.sum(axis=1)
        return c * N / c.sum()
    c0 = cs(0)
    good = c0 > 0.2                  # drop nearly unmappable bins
    rel = {t: np.where(good, cs(t) / np.where(good, c0, 1.0), np.nan) for t in TIMES if t > 0}
    return rel, good


def arm_distance():
    """Distance from ori (kb) and arm label for each bin centre; ori at the 0/1 bin edge."""
    i = np.arange(N)
    xc = BIN * (i + 0.5)
    right = xc <= HALF
    d = np.where(right, xc, N * BIN - xc)
    return d, right


SYNC_SD_MIN = 1.0   # near-synchronous comparison (~35 kb); a true step has zero gradient for the optimiser


def model_rel(p, t, d, right, sync=False):
    m, sd, vR, vL, a = p
    sd = SYNC_SD_MIN if sync else sd
    v = np.where(right, vR, vL)
    r = ndtr((t - d / v - m) / sd)
    y = 1.0 + a * r
    return y / y.mean()


def fit(rel, good, d, right, times, sync=False):
    def res(p):
        out = []
        for t in times:
            mr = model_rel(p, t, d, right, sync)
            ok = good & np.isfinite(rel[t])
            out.append((rel[t][ok] - mr[ok]))
        return np.concatenate(out)
    best = None
    for m0 in (-5.0, 0.0, 3.0, 6.0, 10.0, 15.0):
        for sd0, v0 in ((2.0, 27.0), (6.0, 33.0), (12.0, 40.0)):
            p0 = [m0, sd0, v0, v0, 1.0]
            lb = [-20.0, 0.01, 5.0, 5.0, 0.05]
            ub = [40.0, 40.0, 80.0, 80.0, 3.0]
            r = least_squares(res, p0, bounds=(lb, ub))
            if best is None or r.cost < best.cost:
                best = r
    J = best.jac
    dof = max(1, best.fun.size - best.x.size)
    s2 = 2 * best.cost / dof
    try:
        cov = np.linalg.inv(J.T @ J) * s2
        se = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        se = np.full(best.x.size, np.nan)
    return best.x, se, float(np.sqrt(2 * best.cost / best.fun.size))


def rms_at(p, rel, good, d, right, t, sync=False):
    mr = model_rel(p, t, d, right, sync)
    ok = good & np.isfinite(rel[t])
    return float(np.sqrt(np.mean((rel[t][ok] - mr[ok]) ** 2)))


def per_time_erf(rel, good, d, right, t):
    """Per-time descriptive fit with independent mean fork per arm and a common spread."""
    def mr(p):
        muR, muL, s, a = p
        mu = np.where(right, muR, muL)
        r = ndtr((mu - d) / s)
        y = 1.0 + a * r
        return y / y.mean()
    ok = good & np.isfinite(rel[t])
    best = None
    for s0 in (30.0, 100.0, 300.0):
        for mu0 in (200.0, 700.0, 1200.0):
            r = least_squares(lambda p: (rel[t] - mr(p))[ok], [mu0, mu0, s0, 1.0],
                              bounds=([0, 0, 5.0, 0.02], [HALF, HALF, 2000.0, 3.0]))
            if best is None or r.cost < best.cost:
                best = r
    J = best.jac
    s2 = 2 * best.cost / max(1, best.fun.size - 4)
    se = np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J) * s2), 0, None))
    return dict(zip(("muR_kb", "muL_kb", "spread_sd_kb", "gain_a"), map(float, best.x)),
                se=dict(zip(("muR_kb", "muL_kb", "spread_sd_kb", "gain_a"), map(float, se))),
                rms=float(np.sqrt(2 * best.cost / best.fun.size)))


def main():
    rel, good = rel_colsums()
    d, right = arm_distance()
    out = {"n_bins_used": int(good.sum()), "n_bins": N}
    fit_times = (30, 45, 60)
    pA, seA, rmsA = fit(rel, good, d, right, fit_times)
    pS, seS, rmsS = fit(rel, good, d, right, fit_times, sync=True)
    names = ("m_init_min", "sd_init_min", "vR_kb_per_min", "vL_kb_per_min", "gain_a")
    out["async_fit_30_45_60"] = dict(params=dict(zip(names, map(float, pA))), se=dict(zip(names, map(float, seA))),
                                     rms_fit=rmsA, rms_by_time={t: rms_at(pA, rel, good, d, right, t) for t in rel})
    out["sync_fit_30_45_60"] = dict(params=dict(zip(names, map(float, pS)), sd_init_min=SYNC_SD_MIN), rms_fit=rmsS,
                                    rms_by_time={t: rms_at(pS, rel, good, d, right, t, sync=True) for t in rel})
    pAll, seAll, rmsAll = fit(rel, good, d, right, (10, 30, 45, 60, 75))
    out["async_fit_all_times"] = dict(params=dict(zip(names, map(float, pAll))), se=dict(zip(names, map(float, seAll))),
                                      rms_fit=rmsAll)
    m, sd, vR, vL, a = pA
    vbar = 0.5 * (vR + vL)
    out["derived_from_async_fit"] = {
        "fraction_initiated": {t: float(ndtr((t - m) / sd)) for t in (10, 20, 30, 45, 60, 75)},
        "fork_position_sd_among_initiated_kb_approx": float(vbar * sd),
        "note": "fork SD among initiated cells ~ v*sd away from ori and ter; truncated near both",
    }
    out["per_time_erf"] = {t: per_time_erf(rel, good, d, right, t) for t in (30, 45, 60)}
    out["harju_model_fork_kb"] = {t: (BIN * (r + 0.5), BIN * (N - l - 0.5)) for t, (r, l) in HARJU_FORKS.items()}
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / "fork_dispersion.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 5, figsize=(17, 3.4), sharey=True, constrained_layout=True)
    xg = (np.arange(N) + 0.5) * BIN / 1000.0
    for ax, t in zip(axs, (10, 30, 45, 60, 75)):
        ax.plot(xg, rel[t], ".", ms=2, color="0.5", label="data (authors' column-sum ratio)")
        ax.plot(xg, model_rel(pA, t, d, right), color="#7b2cbf", label="asynchronous fit (30/45/60)")
        ax.plot(xg, model_rel(pS, t, d, right, sync=True), color="#e76f51", ls="--", label="synchronous fit")
        for b in HARJU_FORKS[t]:
            ax.axvline((b + 0.5) * BIN / 1000.0, color="k", lw=0.6, ls=":")
        ax.set_title(f"{t} min" + ("" if t in fit_times else " (not fitted)"), fontsize=9)
        ax.set_xlabel("genome position (Mb; ori at 0 and 4.05)")
    axs[0].set_ylabel("Hi-C column sum relative to 0 min")
    axs[0].legend(fontsize=7, loc="lower center")
    fig.suptitle(f"Fork dispersion: initiation-time SD {sd:.1f} min ≈ {vbar*sd:.0f} kb fork-position SD; "
                 "dotted: Harju's single model fork per arm", fontsize=10)
    fig.savefig(HERE / "results" / "fork_dispersion.png", dpi=150)


if __name__ == "__main__":
    main()
