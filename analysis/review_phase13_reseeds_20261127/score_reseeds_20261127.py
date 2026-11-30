"""Score the Phase 13C reseeds (our review, 27 Nov 2026; not Gemini's). Brief approved by the user on 27 Nov 2026.

Read-only on all Phase 11/12/13 inputs; writes only results/reseed_scores_local_20261128.json (default) or
results/reseed_scores_procida_crosscheck_20261128.json (--procida-crosscheck) in this folder. results/reseed_scores_20261127.json
is the first, stopped Procida scoring (kept as a record).

Runs (Gemini's exact settings, only --seed differs; two builds of Gemini's unchanged .cpp: Gemini's own Windows
binary, run locally into runs_local/ (primary), and a Procida g++ 8.3 build, job 69661, in runs/ (cross-build check
only, see BUILD below)): three new seeds for each of the five L = 46.8 models and the two static L = 18 denominators, plus a rerun of
Gemini's seed 601 as a reproduction check. Index 0 of every model is Gemini's original run.

Steps (decision rules fixed in the brief before any reseed was scored):
  1. Assert that the original runs reproduce the 210 stored 13C values (same scoring as review_checks_20261127.py,
     which copies Gemini's eval_pair: CtrA 3h vs 0h, seven regularisers).
  2. Reproduction check: r13_p1_s601_repro vs Gemini's f13_ks020_L46p8_z2. Stop rule: if any score differs by more
     than 0.001, write the check and exit with status 3 before using any reseed.
  3. Pair elongated seed i with static seed i (B_hk^2 with its own static run, the others with static B_hk p=1),
     giving four independent paired scores per model, metric and regulariser.
  4. Noise: SD across the four seeds per model; pooled SD across the five models (15 dof) with the max/min SD ratio.
     A model difference is "resolved" if |mean_a - mean_b| > 2 SE, SE = pooled SD * sqrt(2/4). With four seeds this
     is a rough threshold, not an exact test. The paired design shares a static seed between models at each index,
     which makes this SE conservative for pairs with the same denominator.
  5. Rank frequency: over the 4^5 = 1024 seed combinations, how often each model is best on each RMS metric.
  6. Re-test the review's claims (counts of B_hk^2 differences larger than one reseed; cliff ratio and gain; cliff6
     best model; SEC7 loss; reseeded p=1 best on 81-blk).
  7. Secondary: replica-level Welch / Mann-Whitney tests on the 64 pooled replicas per model, and the run-to-run SD
     of the run means compared with the within-run SEM. Added 30 Nov 2026 (review of this script): a run-level Welch
     test on the four run means per model, since the pooled test assumes run-to-run variation adds nothing beyond
     the within-run replica spread; ties in the rank frequency are split equally between the tied models.
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import itertools  # noqa: E402
import json  # noqa: E402
import pathlib  # noqa: E402
import sys  # noqa: E402

import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
P13_DIR = HERE.parent / "phase13_microscopic_closure_and_audit_20261126"
sys.path.insert(0, str(P13_DIR))
import run_phase13c_fwd_3d_closure as P13C  # noqa: E402  (sets sys.path for the P11/P12 helpers)

MSE, P12C, G, hic, P8A, P9A, P11C, UKE = P13C.MSE, P13C.P12C, P13C.G, P13C.hic, P13C.P8A, P13C.P9A, P13C.P11C, P13C.UKE
ROOT = P13C.ROOT
ZONES, QUAD_KEYS, ARM_KEYS, CLIFF_KEYS = P13C.ZONES, P13C.QUAD_KEYS, P13C.ARM_KEYS, P13C.CLIFF_KEYS
STORED = json.loads((P13_DIR / "results" / "phase13c_fwd_3d_closure.json").read_text())
RV = json.loads((P13_DIR / "results" / "review_checks_20261127.json").read_text())
# Build selection (added 28 Nov 2026). "local": reruns with Gemini's own Windows binary (runs_local/), the primary
# analysis. "procida": the Procida g++ 8.3 / glibc build (runs/); its seed-601 rerun fails the stop rule because
# exp/log/sin/cos differ between glibc and the Windows UCRT, so it is scored only as a cross-build check
# (--procida-crosscheck lets the script continue past the failed check and is recorded in the output).
BUILD = "procida" if "--procida-crosscheck" in sys.argv else "local"
RUNS = HERE / ("runs" if BUILD == "procida" else "runs_local")
OUT = HERE / "results" / ("reseed_scores_procida_crosscheck_20261128.json" if BUILD == "procida"
                          else "reseed_scores_local_20261128.json")
S11, S12, S13 = P13C.S11_DIR, P13C.S12_DIR, P13C.S13_DIR

MODES = (("soft22_w00", "soft22", 0.0), ("soft22_w02", "soft22", 0.02), ("soft22_w04", "soft22", 0.04),
         ("soft22_w08", "soft22", 0.08), ("hard_eps5", "hard", 5.0), ("hard_eps0p5", "hard", 0.5),
         ("hard_eps0p05", "hard", 0.05))
METRICS = ("grid81_rms", "shift10_rms", "quad4_rms", "sec7_rms", "armRL7_rms", "cliff_6zone_rms")
ALLK = METRICS + ("cliff_drop",)
MODELS = ("B_hk_p1_z2", "B_hk_p2_z2", "B_smooth_k32_z2", "B_smooth_k26_z2", "B_hk_no38_z2")
# index 0 = Gemini's original run (seed in the comment); 1-3 = our reseeds
RUNSETS = {
    "B_hk_p1_z2": [("f13_ks020_L46p8_z2", S13)] + [(f"r13_p1_s{s}", RUNS) for s in (701, 702, 703)],  # 601
    "B_hk_p2_z2": [("f13_L46p8_Bhk_p2_z2", S13)] + [(f"r13_p2_s{s}", RUNS) for s in (711, 712, 713)],  # 603
    "B_smooth_k32_z2": [("f13_L46p8_smooth_k32_z2", S13)] + [(f"r13_k32_s{s}", RUNS) for s in (721, 722, 723)],  # 602
    "B_smooth_k26_z2": [("f12_L46p8_smooth", S12)] + [(f"r13_k26_s{s}", RUNS) for s in (731, 732, 733)],  # 505
    "B_hk_no38_z2": [("f12_L46p8_no38", S12)] + [(f"r13_no38_s{s}", RUNS) for s in (741, 742, 743)],  # 504
    "static_p1": [("f12_wt_z2", S12)] + [(f"r13_wtp1_s{s}", RUNS) for s in (751, 752, 753)],  # 501
    "static_p2": [("f13_wt_Bhk_p2_z2", S13)] + [(f"r13_wtp2_s{s}", RUNS) for s in (761, 762, 763)],  # 604
}
DENOM = {m: ("static_p2" if m == "B_hk_p2_z2" else "static_p1") for m in MODELS}
EXTRA = [("r13_p1_s601_repro", RUNS), ("f11_ks020_L46p8", S11), ("f11_ks020_wt", S11)]
N_SEED = 4
REP_COLS = ("p_right_pct", "mean_zR_minus_zL", "mean_R_arm_110_125")


def main() -> None:
    man5 = json.loads((ROOT / "analysis/gse74364_prospective_20261123/results/gse74364_geo_manifest.json").read_text())
    c5 = ROOT / "analysis/gse74364_prospective_20261123/geo_cache"
    v0 = hic.valid_mask(hic.load_raw(0))
    MC0 = P8A.load_gz(c5 / man5["ctrA_0h_ncoi"]["file"])
    MC3 = P8A.load_gz(c5 / man5["ctrA_3h_ncoi"]["file"])
    vc = v0 & hic.valid_mask(MC0) & hic.valid_mask(MC3)
    ic_c0, ic_c3 = hic.balance(MC0, np.ones(G.N), vc), hic.balance(MC3, np.ones(G.N), vc)
    real_cliff_c3 = MSE.measure_fine_cliff_50kb(ic_c3, ic_c0, vc)

    ii, jj = np.meshgrid(np.arange(G.N), np.arange(G.N), indexing="ij")
    nonadj = (np.abs(ii - jj) > 1) & ~((ii == 0) & (jj == G.N - 1)) & ~((ii == G.N - 1) & (jj == 0))
    raw_s, raw_h, ncfg, reps, mets = {}, {}, {}, {}, {}
    for rn, d in [x for v in RUNSETS.values() for x in v] + EXTRA:
        raw_s[rn] = np.where(nonadj, np.loadtxt(d / f"{rn}_contact_soft22.txt"), 0.0)
        raw_h[rn] = np.where(nonadj, np.loadtxt(d / f"{rn}_contact_hard.txt"), 0.0)
        mets[rn] = json.loads((d / f"{rn}_metrics.json").read_text())
        ncfg[rn] = float(mets[rn]["n_configs"])
        reps[rn] = P11C.load_replicas_csv(d / f"{rn}_replicas.csv")
        assert ncfg[rn] == 3200 and mets[rn]["n_replicas"] == 16, rn

    rm_ref = P8A.measure_2d_contrasts(ic_c3, ic_c0, vc)
    ra_ref = P9A.measure_arm_intra_diff(ic_c3, ic_c0, vc)
    g81_ref = UKE.grid81_dlog(ic_c3, ic_c0, vc)

    def score(ic_e: np.ndarray, ic_ref: np.ndarray) -> dict:  # identical to review_checks_20261127.score
        mm = P8A.measure_2d_contrasts(ic_e, ic_ref, vc)
        ma = P9A.measure_arm_intra_diff(ic_e, ic_ref, vc)
        g81 = UKE.grid81_dlog(ic_e, ic_ref, vc)
        cf = MSE.measure_fine_cliff_50kb(ic_e, ic_ref, vc)
        return dict(
            grid81_rms=round(float(np.sqrt(np.mean((g81 - g81_ref) ** 2))), 4),
            shift10_rms=round(float(np.sqrt(np.mean([(mm["sh_dlog"][str(d)] - rm_ref["sh_dlog"][str(d)]) ** 2 for d in P8A.DELTAS_DIST]))), 4),
            quad4_rms=round(float(np.sqrt(np.mean([(mm["quads"][q] - rm_ref["quads"][q]) ** 2 for q in QUAD_KEYS]))), 4),
            sec7_rms=round(float(np.sqrt(np.mean([(mm["sec"][z] - rm_ref["sec"][z]) ** 2 for z in ZONES]))), 4),
            armRL7_rms=round(float(np.sqrt(np.mean([(ma["R_minus_L"][ak] - ra_ref["R_minus_L"][ak]) ** 2 for ak in ARM_KEYS]))), 4),
            cliff_6zone_rms=round(float(np.sqrt(np.mean([(cf[z] - real_cliff_c3[z]) ** 2 for z in CLIFF_KEYS]))), 4),
            cliff_drop=round(float(cf["cliff_drop_30_35_minus_40_45"]), 4),
        )

    out: dict = dict(note="Our review of Gemini Phase 13 (27 Nov 2026): reseeds of the 13C 3D runs. Scoring identical to "
                          "review_checks_20261127.py (CtrA 3h vs 0h). Index 0 of every list is Gemini's original run. "
                          f"Build: {BUILD} (reseeds read from {RUNS.name}/).",
                     runs={k: [rn for rn, _ in v] for k, v in RUNSETS.items()})
    out["run_metrics"] = {rn: dict(seed_run=rn, mean_axial_span=mets[rn]["mean_axial_span"],
                                   p_right_arm_pct=mets[rn]["p_right_arm_pct"],
                                   mean_signed_zR_minus_zL_40_150=mets[rn]["mean_signed_zR_minus_zL_40_150"],
                                   params=mets[rn]["params"]) for rn in raw_s}

    S: dict = {}  # S[mode][model] = list of 4 paired score dicts
    F: dict = {}  # F[mode][model] = elongated seed i vs static seed 0 (elongated-only noise)
    D: dict = {}  # D[mode][denominator] = elongated seed 0 vs static seed i (denominator-only noise)
    n_rep = 0
    repro: dict = {}
    for mode, kern, prm in MODES:
        cache: dict = {}

        def bal(rn: str) -> np.ndarray:
            if rn not in cache:
                if kern == "soft22":
                    cache[rn] = P12C.apply_random_ligation_floor(hic.balance(raw_s[rn], np.ones(G.N), vc), vc, prm)
                else:
                    cache[rn] = hic.balance(np.where(nonadj, raw_h[rn] + prm / ncfg[rn], 0.0), np.ones(G.N), vc)
            return cache[rn]

        st = {k: [bal(rn) for rn, _ in RUNSETS[k]] for k in ("static_p1", "static_p2")}
        S[mode], F[mode], D[mode] = {}, {}, {}
        for m in MODELS:
            el = [bal(rn) for rn, _ in RUNSETS[m]]
            S[mode][m] = [score(el[i], st[DENOM[m]][i]) for i in range(N_SEED)]
            F[mode][m] = [S[mode][m][0]] + [score(el[i], st[DENOM[m]][0]) for i in range(1, N_SEED)]
            # 1. reproduction of the stored values from Gemini's original pair
            ref = STORED["comparisons_by_regularizer"][mode]["vs_ctrA_3h"][m]
            for k in METRICS:
                assert S[mode][m][0][k] == ref[k], (mode, m, k, S[mode][m][0][k], ref[k])
                n_rep += 1
            assert S[mode][m][0]["cliff_drop"] == ref["cliff_50kb"]["cliff_drop_30_35_minus_40_45"], (mode, m)
        for den, m0 in (("static_p1", "B_hk_p1_z2"), ("static_p2", "B_hk_p2_z2")):
            e0 = bal(RUNSETS[m0][0][0])
            D[mode][den] = [score(e0, st[den][i]) for i in range(N_SEED)]
        # 2. reproduction check of this build (BUILD) against Gemini's seed-601 run
        a, b = score(bal("r13_p1_s601_repro"), st["static_p1"][0]), S[mode]["B_hk_p1_z2"][0]
        repro[mode] = {k: round(a[k] - b[k], 4) for k in ALLK}
    out["n_stored_values_reproduced"] = n_rep
    d_soft = float(np.max(np.abs(raw_s["r13_p1_s601_repro"] - raw_s["f13_ks020_L46p8_z2"])))
    d_hard = float(np.max(np.abs(raw_h["r13_p1_s601_repro"] - raw_h["f13_ks020_L46p8_z2"])))
    max_sc = max(abs(v) for r in repro.values() for v in r.values())
    rep_cols_equal = all(np.array_equal(reps["r13_p1_s601_repro"][c], reps["f13_ks020_L46p8_z2"][c]) for c in REP_COLS)
    out["reproduction_check_seed601"] = dict(
        max_abs_diff_raw_soft22=d_soft, max_abs_diff_raw_hard=d_hard, max_abs_score_diff=max_sc,
        replica_columns_identical=rep_cols_equal, score_diffs=repro, stop_rule="max_abs_score_diff <= 0.001",
        passed=bool(max_sc <= 0.001), build=BUILD, runs_dir=RUNS.name)
    if max_sc > 0.001 and BUILD == "procida":
        out["reproduction_check_seed601"]["continued_as_cross_build_check"] = True
        print(f"repro check failed (max score diff {max_sc}); continuing as cross-build check only")
    elif max_sc > 0.001:
        OUT.parent.mkdir(exist_ok=True)
        OUT.write_text(json.dumps(out, indent=2))
        print(f"STOP: reproduction check failed (max score diff {max_sc}); wrote {OUT}")
        sys.exit(3)

    # 3-5. noise, resolved differences, rank frequency
    def arr(mode: str, m: str, k: str, src: dict = S) -> np.ndarray:
        return np.array([s[k] for s in src[mode][m]])

    stats: dict = {}
    for mode, _, _ in MODES:
        stats[mode] = {}
        for k in ALLK:
            per = {m: dict(values=arr(mode, m, k).tolist(), mean=round(float(arr(mode, m, k).mean()), 4),
                           sd=round(float(arr(mode, m, k).std(ddof=1)), 4),
                           sd_fixed_denominator=round(float(arr(mode, m, k, F).std(ddof=1)), 4)) for m in MODELS}
            var = [float(arr(mode, m, k).var(ddof=1)) for m in MODELS]
            psd = float(np.sqrt(np.mean(var)))
            sds = [np.sqrt(v) for v in var]
            se = psd * np.sqrt(2.0 / N_SEED)
            pairs = {}
            for ma, mb in itertools.combinations(MODELS, 2):
                dm = float(arr(mode, ma, k).mean() - arr(mode, mb, k).mean())
                d0 = float(S[mode][ma][0][k] - S[mode][mb][0][k])
                pairs[f"{ma}-{mb}"] = dict(mean_diff=round(dm, 4), se=round(se, 4), z=round(dm / se, 2) if se > 0 else None,
                                           resolved=bool(abs(dm) > 2 * se), original_diff=round(d0, 4),
                                           original_single_run_resolved=bool(abs(d0) > 2 * np.sqrt(2) * psd))
            ent = dict(per_model=per, pooled_sd=round(psd, 4), pooled_df=len(MODELS) * (N_SEED - 1),
                       sd_max_over_min=round(max(sds) / min(sds), 2) if min(sds) > 0 else None,
                       denominator_only_sd={den: round(float(np.std([s[k] for s in D[mode][den]], ddof=1)), 4) for den in D[mode]},
                       pairs=pairs)
            if k in METRICS:
                best_count = {m: 0.0 for m in MODELS}
                n_ties = 0
                for combo in itertools.product(range(N_SEED), repeat=len(MODELS)):
                    vals = {m: S[mode][m][i][k] for m, i in zip(MODELS, combo)}
                    vmin = min(vals.values())
                    tied = [m for m in MODELS if vals[m] == vmin]
                    n_ties += len(tied) > 1
                    for m in tied:  # ties split equally (30 Nov 2026)
                        best_count[m] += 1.0 / len(tied)
                ncomb = N_SEED ** len(MODELS)
                stored_best = RV["rank_best_first"][mode][k][0]
                ent.update(rank_by_mean=sorted(MODELS, key=lambda m: per[m]["mean"]),
                           best_fraction={m: round(c / ncomb, 3) for m, c in best_count.items()},
                           stored_best=stored_best, stored_best_fraction=round(best_count[stored_best] / ncomb, 3),
                           n_tied_combinations=n_ties)
            stats[mode][k] = ent
    out["stats"] = stats

    # 6. the review's claims, re-tested
    regs = [m for m, _, _ in MODES]
    soft = [r for r in regs if r.startswith("soft22")]
    hard = [r for r in regs if r.startswith("hard")]
    others = ("B_hk_p1_z2", "B_smooth_k32_z2", "B_smooth_k26_z2", "B_hk_no38_z2")

    def pr(mode: str, k: str, a: str, b: str) -> dict:
        key = f"{a}-{b}" if f"{a}-{b}" in stats[mode][k]["pairs"] else f"{b}-{a}"
        p = dict(stats[mode][k]["pairs"][key])
        if key != f"{a}-{b}":
            p["mean_diff"], p["original_diff"] = -p["mean_diff"], -p["original_diff"]
            p["z"] = -p["z"] if p["z"] is not None else None
        return p

    claims: dict = {}
    claims["p2_vs_others_resolved_counts"] = {}
    for k in ALLK:
        cells = [pr(r, k, "B_hk_p2_z2", o) for r in regs for o in others]
        old = [RV["p2_differences_vs_reseed"][r][f"p2_minus_{o}:{k}"]["exceeds"] for r in regs for o in others]
        claims["p2_vs_others_resolved_counts"][k] = dict(
            n_cells=len(cells), resolved_by_mean=sum(c["resolved"] for c in cells),
            original_single_run_resolved=sum(c["original_single_run_resolved"] for c in cells),
            old_one_reseed_rule=sum(old))
    claims["cliff_drop_p2_vs_k32"] = {r: dict(ratio_of_means=round(stats[r]["cliff_drop"]["per_model"]["B_hk_p2_z2"]["mean"]
                                                                   / stats[r]["cliff_drop"]["per_model"]["B_smooth_k32_z2"]["mean"], 2),
                                              **pr(r, "cliff_drop", "B_hk_p2_z2", "B_smooth_k32_z2")) for r in regs}
    claims["cliff_drop_p2_vs_p1"] = {r: pr(r, "cliff_drop", "B_hk_p2_z2", "B_hk_p1_z2") for r in regs}
    claims["cliff6_best"] = {}
    for r in regs:
        rk = stats[r]["cliff_6zone_rms"]["rank_by_mean"]
        claims["cliff6_best"][r] = dict(best_by_mean=rk[0], second=rk[1], stored_best=stats[r]["cliff_6zone_rms"]["stored_best"],
                                        best_fraction=stats[r]["cliff_6zone_rms"]["best_fraction"],
                                        best_minus_second=pr(r, "cliff_6zone_rms", rk[0], rk[1]))
    claims["sec7_p2_minus_smooth"] = {r: dict(k32=pr(r, "sec7_rms", "B_hk_p2_z2", "B_smooth_k32_z2"),
                                              k26=pr(r, "sec7_rms", "B_hk_p2_z2", "B_smooth_k26_z2")) for r in regs}
    claims["grid81_best"] = {}
    for r in regs:
        rk = stats[r]["grid81_rms"]["rank_by_mean"]
        claims["grid81_best"][r] = dict(best_by_mean=rk[0], second=rk[1], best_fraction=stats[r]["grid81_rms"]["best_fraction"],
                                        best_minus_second=pr(r, "grid81_rms", rk[0], rk[1]))
    # f11 (older binary) against the four exact-Z2 p=1 seeds
    claims["f11_vs_p1_seeds"] = {}
    for mode, kern, prm in MODES:
        def bal2(rn: str) -> np.ndarray:
            if kern == "soft22":
                return P12C.apply_random_ligation_floor(hic.balance(raw_s[rn], np.ones(G.N), vc), vc, prm)
            return hic.balance(np.where(nonadj, raw_h[rn] + prm / ncfg[rn], 0.0), np.ones(G.N), vc)
        f = score(bal2("f11_ks020_L46p8"), bal2("f11_ks020_wt"))
        claims["f11_vs_p1_seeds"][mode] = {
            k: dict(f11=f[k], p1_mean=stats[mode][k]["per_model"]["B_hk_p1_z2"]["mean"], p1_sd=stats[mode][k]["per_model"]["B_hk_p1_z2"]["sd"],
                    z=round((f[k] - stats[mode][k]["per_model"]["B_hk_p1_z2"]["mean"]) / stats[mode][k]["pooled_sd"], 2)
                    if stats[mode][k]["pooled_sd"] > 0 else None) for k in ALLK}
    out["claims"] = claims

    # 7. replica level (64 pooled replicas per model)
    pool = {m: {c: np.concatenate([reps[rn][c] for rn, _ in RUNSETS[m]]) for c in REP_COLS} for m in MODELS}
    tests = {}
    for a, b, cols in (("B_hk_p1_z2", "B_smooth_k26_z2", REP_COLS), ("B_hk_p2_z2", "B_smooth_k26_z2", REP_COLS),
                       ("B_smooth_k26_z2", "B_smooth_k32_z2", REP_COLS), ("B_hk_p2_z2", "B_hk_p1_z2", REP_COLS),
                       ("B_hk_p1_z2", "B_hk_no38_z2", REP_COLS), ("B_hk_p1_z2", "B_smooth_k32_z2", REP_COLS),
                       ("B_hk_p2_z2", "B_smooth_k32_z2", REP_COLS)):
        for c in cols:
            tests[f"{a}_vs_{b}:{c}"] = P11C.compare_replicas(pool[a][c], pool[b][c])
    mix = {}
    for m in MODELS:
        mix[m] = {}
        for c in REP_COLS:
            run_means = [float(np.mean(reps[rn][c])) for rn, _ in RUNSETS[m]]
            within_sem = [float(np.std(reps[rn][c], ddof=1) / np.sqrt(len(reps[rn][c]))) for rn, _ in RUNSETS[m]]
            mix[m][c] = dict(run_means=[round(x, 4) for x in run_means], sd_of_run_means=round(float(np.std(run_means, ddof=1)), 4),
                             mean_within_run_sem=round(float(np.mean(within_sem)), 4))
    # run-level Welch test on the four run means (30 Nov 2026): the unit is the run, not the replica
    from scipy import stats as sps
    run_tests = {}
    for a, b, cols in (("B_hk_p2_z2", "B_hk_p1_z2", REP_COLS), ("B_hk_p2_z2", "B_smooth_k32_z2", REP_COLS),
                       ("B_hk_p2_z2", "B_smooth_k26_z2", REP_COLS), ("B_smooth_k26_z2", "B_smooth_k32_z2", REP_COLS),
                       ("B_hk_p1_z2", "B_smooth_k26_z2", REP_COLS), ("B_hk_p1_z2", "B_smooth_k32_z2", REP_COLS),
                       ("B_hk_p1_z2", "B_hk_no38_z2", REP_COLS)):
        for c in cols:
            xa, xb = mix[a][c]["run_means"], mix[b][c]["run_means"]
            t = sps.ttest_ind(xa, xb, equal_var=False)
            run_tests[f"{a}_vs_{b}:{c}"] = dict(diff_a_minus_b=round(float(np.mean(xa) - np.mean(xb)), 4), t=round(float(t.statistic), 3),
                                                 df=round(float(t.df), 2), p_welch=float(f"{t.pvalue:.4g}"), n_runs=[len(xa), len(xb)])
    out["replica_tests_pooled64_unadjusted"] = tests
    out["run_level_welch_4runs_unadjusted"] = run_tests
    out["run_to_run_vs_within_run"] = mix

    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2))
    print(f"reproduced {n_rep} stored values; repro max score diff {max_sc}; wrote {OUT}")


if __name__ == "__main__":
    main()
