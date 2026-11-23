"""Independent check of Gemini's cov_t claims (scratch only; reads project data, writes nothing there).

Runs T1 (and M2 kappa=-0.4) in the three kinematic brackets with a scratch copy of Gemini's code,
reproduces our run_stage1 T1_gain0.44 with our own code path, and runs leakage diagnostics:
  - marginal mismatch log(rel_syn/rel_real) per time and bracket
  - oracle-marginal normalisation: synthetic raw maps balanced to the REAL SI 2.1 target
  - marginal-only predictor of the scored contrasts
  - SI vs PureICE + marginal-step decomposition on the real data
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import json  # noqa: E402
import pathlib  # noqa: E402
import time  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_phase1b_tournament as T  # noqa: E402  (scratch copy; imports scratch copy of scale_mechanisms_model)

SMM, hic, G = T.SMM, T.hic, T.G
ROOT = T.ROOT
sys.path.insert(0, str(ROOT / "analysis/fork_mechanisms_20261120"))
import population as POP  # noqa: E402


def rel_target(raws, mask):
    f0 = raws[0].sum(1)
    f0 = f0 / f0.sum()
    out = {}
    for t, m in raws.items():
        ft = m.sum(1)
        ft = ft / ft.sum()
        out[t] = np.where(mask, ft / np.where(mask, f0, 1.0), 0.0)
    return out


def oracle_normalise(raw_syn, tgt_real, mask):
    out = {}
    for t, m in raw_syn.items():
        target = np.ones(G.N) if t == 0 else tgt_real[t]
        out[t] = hic.balance(m, target, mask)
    return out


def contrasts_from_nm(nm, valid, times=(30, 45, 60)):
    return T.extract_contrasts(T.window_logratio_ext(nm, valid, times, ref_t=0), times)


def marg_only(tgt, valid, times=(30, 45, 60)):
    """Predictor L(i) = 0.5 [log f_t(i-d) + log f_t(i+d)] with f_t the SI 2.1 target (normalised to mean 1 on valid)."""
    Lw = {}
    for t in times:
        f = tgt[t].copy()
        f = f / f[valid].mean()
        lf = np.where(valid & (f > 0), np.log(np.where(f > 0, f, 1.0)), np.nan)
        Lw[t] = {}
        for s, d in T.SCALES_EXT.items():
            a, b = (G.IDX - d) % G.N, (G.IDX + d) % G.N
            Lw[t][s] = 0.5 * (lf[a] + lf[b])
    return T.extract_contrasts(Lw, times)


def full_marg(tgt, valid, times=(30, 45, 60)):
    """Rank-one limit: L(i) = log f(i-d) + log f(i+d)."""
    Lw = {}
    for t in times:
        f = tgt[t] / tgt[t][valid].mean()
        lf = np.where(valid & (f > 0), np.log(np.where(f > 0, f, 1.0)), np.nan)
        Lw[t] = {}
        for s, d in T.SCALES_EXT.items():
            a, b = (G.IDX - d) % G.N, (G.IDX + d) % G.N
            Lw[t][s] = lf[a] + lf[b]
    return T.extract_contrasts(Lw, times)


def single_marg(tgt, valid, times=(30, 45, 60)):
    """Per-bin log target at the window centre: L(i) = log f(i)."""
    Lw = {}
    for t in times:
        f = tgt[t] / tgt[t][valid].mean()
        lf = np.where(valid & (f > 0), np.log(np.where(f > 0, f, 1.0)), np.nan)
        Lw[t] = {s: lf.copy() for s in T.SCALES_EXT}
    return T.extract_contrasts(Lw, times)


def bmean(c, t, s, b="behind-far"):
    return 0.5 * (c[(t, s, b, "right")] + c[(t, s, b, "left")])


def main():
    t0 = time.perf_counter()
    rc = json.loads((ROOT / "analysis/physical_model_20261117/results/validation.json").read_text())["rc"]
    br = SMM.make_kinematics_brackets()
    a_fit = br["a044"][30]["a"]
    raws = {t: hic.load_raw(t) for t in hic.TIMES}
    valid = hic.valid_mask(raws[0])
    allv = np.ones(G.N, bool)
    nm_si = hic.harju_normalise(raws, valid)
    nm_ice = {t: hic.balance(raws[t], np.ones(G.N), valid) for t in hic.TIMES}
    real_si = contrasts_from_nm(nm_si, valid)
    real_ice = contrasts_from_nm(nm_ice, valid)
    tgt_real = rel_target(raws, valid)

    keys_all = [(t, s, b, a) for t in (30, 45) for s in (20, 40, 80) for b in T.CONTRASTS for a in ("right", "left")
                if np.isfinite(real_si[(t, s, b, a)])]
    sp = {
        "cal": [k for k in keys_all if k[0] == 30 and k[1] == 40],
        "hold": [k for k in keys_all if not (k[0] == 30 and k[1] == 40)],
        "h30_20_80": [k for k in keys_all if k[0] == 30 and k[1] in (20, 80)],
        "h45": [k for k in keys_all if k[0] == 45],
        "h60": [(60, s, b, a) for s in (20, 40, 80) for b in T.CONTRASTS for a in ("right", "left")
                if np.isfinite(real_si[(60, s, b, a)])],
    }
    arm = [real_si[(t, s, b, "right")] - real_si[(t, s, b, "left")] for t in (30, 45) for s in (20, 40, 80) for b in T.CONTRASTS]
    out = dict(noise_floor=float(np.sqrt(np.mean(np.square(arm)) / 2)), n=dict((k, len(v)) for k, v in sp.items()))

    def score(c):
        return {k: T.rms_on(real_si, c, v) for k, v in sp.items()}

    # --- real-data decomposition (claim 2)
    dec = {}
    for t in (30, 45, 60):
        for s in (20, 40, 80, 120):
            m_half = marg_only(tgt_real, valid)
            m_full = full_marg(tgt_real, valid)
            m_one = single_marg(tgt_real, valid)
            dec[f"{t}|{s}"] = dict(SI=bmean(real_si, t, s), ICE=bmean(real_ice, t, s),
                                   SI_minus_ICE=bmean(real_si, t, s) - bmean(real_ice, t, s),
                                   marg_half=bmean(m_half, t, s), marg_full=bmean(m_full, t, s),
                                   marg_centre_logf=bmean(m_one, t, s))
    out["real_decomposition_behind_far"] = dec
    # marginal-only predictor scored like a model (no contact model at all)
    out["marg_only_predictor_scores"] = score(marg_only(tgt_real, valid))
    out["marg_full_predictor_scores"] = score(full_marg(tgt_real, valid))
    # real ICE contrasts + half-marginal as predictor of real SI (identity check, should be ~0 if decomposition exact)
    mh = marg_only(tgt_real, valid)
    ice_plus = {k: real_ice[k] + mh[k] for k in real_ice}
    out["ICE_plus_halfmarg_vs_SI_rms"] = score(ice_plus)
    out["SI_contrast_rms_vs_zero"] = score({k: 0.0 for k in real_si})
    print(json.dumps(out, indent=1), flush=True)

    # --- synthetic runs with Gemini's code (T1 and M2 kappa=-0.4)
    runs = {}
    raws_syn = {}
    with ProcessPoolExecutor(max_workers=12) as pool:
        for cname, mech, params in (("T1", "T1", {}), ("M2_k-0.4", "M2", {"kappa": -0.4})):
            unrep = dict(prob=1.0, ti=np.inf, ti_lo=np.inf, ti_hi=np.inf, t=0.0, rep=np.zeros(G.N, bool),
                         ages=np.full(G.N, np.nan), x=G.x_truth(G.IDX), vR=br["a1"][0]["vR"], vL=br["a1"][0]["vL"], XR=0.0, XL=0.0)
            C_unrep, _ = SMM._eval_single_cell((unrep, rc, (2.0, 25.0), mech, params))
            raw_a1 = {t: SMM.population_map_multiscale(t, br["a1"][t], rc, mech=mech, params=params, pool=pool)[0] for t in (0, 30, 45, 60)}
            raw_a044 = {t: a_fit * raw_a1[t] + (1 - a_fit) * C_unrep for t in raw_a1}
            raw_cov = {0: C_unrep}
            for t in (30, 45, 60):
                raw_cov[t] = SMM.population_map_multiscale(t, br["cov_t"][t], rc, mech=mech, params=params, pool=pool)[0]
            for btag, rm in (("a1", raw_a1), ("a044", raw_a044), ("cov_t", raw_cov)):
                key = f"{cname}__{btag}"
                raws_syn[key] = rm
                c_std = contrasts_from_nm(hic.harju_normalise(rm, allv), valid)
                c_ice = contrasts_from_nm({t: hic.balance(rm[t], np.ones(G.N), allv) for t in rm}, valid)
                c_orc = contrasts_from_nm(oracle_normalise(rm, tgt_real, valid), valid)
                tgt_syn = rel_target(rm, valid)
                mm = {str(t): float(np.sqrt(np.mean(np.log(tgt_syn[t][valid] / tgt_real[t][valid]) ** 2))) for t in (30, 45, 60)}
                runs[key] = dict(
                    standard=score(c_std), oracle_real_marginal=score(c_orc),
                    ice_rms_vs_real_ice={k: T.rms_on(real_ice, c_ice, v) for k, v in sp.items()},
                    marginal_logrms_vs_real=mm,
                    si_beh_far_30={s: bmean(c_std, 30, s) for s in (20, 40, 80, 120)},
                    slope30_120_20=bmean(c_std, 30, 120) - bmean(c_std, 30, 20),
                    dec_30_40=dict(SI=bmean(c_std, 30, 40), ICE=bmean(c_ice, 30, 40),
                                   marg_half=bmean(marg_only(tgt_syn, valid), 30, 40)),
                )
                print(f"[{time.perf_counter() - t0:6.0f}s] {key}: {json.dumps(runs[key])}", flush=True)
        # --- our own Stage-1 code path for T1_gain0.44 (population.population_map, pmin 1e-7, run_stage1 pops)
        pop0 = POP.dispersion_params()
        pop0["a"] = 1.0
        v = 0.5 * (pop0["vR"] + pop0["vL"])
        pops = {0: dict(pop0), 30: dict(pop0, m=30 - 292 * 2.5 / v), 45: dict(pop0)}
        raw_ours = {t: POP.population_map(t, dict(pops[t], a=a_fit), rc, tau=(2.0, 25.0), phys="T1", pool=pool)[0] for t in (0, 30, 45)}
        nm_o = hic.harju_normalise(raw_ours, allv)
        c_o = T.extract_contrasts(T.window_logratio_ext(nm_o, valid, (30, 45), ref_t=0), (30, 45))
        runs["ours_T1_gain0.44"] = dict(cal=T.rms_on(real_si, c_o, sp["cal"]), hold=T.rms_on(real_si, c_o, sp["hold"]),
                                        max_abs_diff_vs_gemini_a044=float(max(abs(c_o[k] - contrasts_from_nm(hic.harju_normalise(raws_syn["T1__a044"], allv), valid)[k]) for k in keys_all)))
        print("ours:", runs["ours_T1_gain0.44"], flush=True)
    out["runs"] = runs
    (HERE / "results/check_covt.json").write_text(json.dumps(out, indent=1))
    print(f"done {time.perf_counter() - t0:.0f}s")


if __name__ == "__main__":
    main()
