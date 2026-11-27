"""Review checks for Gemini's Phase 13 (written by our review on 27 Nov 2026, not by Gemini).

Read-only on all Phase 11/12/13 inputs; writes only results/review_checks_20261127.json.

1. Reproduces a sample of the stored 13C regulariser comparisons exactly (assert) before computing anything new.
2. Score-level seed noise at L = 46.8: f11_ks020_L46p8 and f13_ks020_L46p8_z2 have identical parameters and
   numerically identical barrier files (only the seed and the p_right tie-break indicator differ; the indicator does
   not touch the contact maps). Both are scored against CtrA 3h with the same static denominator. The difference
   of the two scores is what one reseed does to each metric; model-to-model differences are compared with it.
3. Denominator effect: B_hk^2 is the only model divided by its own static run (f13_wt_Bhk_p2_z2); re-score it with
   the static B_hk p=1 denominator (f12_wt_z2) used for every other model.
4. Per-regulariser ranking of the L = 46.8 models on each metric.
5. Same-kappa control for the "localisation" replica test: B_smooth at kappa = 26 (f12_L46p8_smooth) vs kappa = 32
   and vs B_hk^2 (kappa = 26). kappa enters the C++ as k = v0 / (1 + kappa * B), so equal sum(B) at different kappa
   is not equal effective barrier strength.
6. 13A calibration ties and 13B controls, read from the stored JSON.
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_phase13c_fwd_3d_closure as P13C  # noqa: E402  (sets sys.path for P11/P12 helpers)

MSE, P12C, UKE, G, hic, P2, P4S, P8A, P9A, P11C = (
    P13C.MSE, P13C.P12C, P13C.UKE, P13C.G, P13C.hic, P13C.P2, P13C.P4S, P13C.P8A, P13C.P9A, P13C.P11C)
ROOT = P13C.ROOT
ZONES, QUAD_KEYS, ARM_KEYS, CLIFF_KEYS = P13C.ZONES, P13C.QUAD_KEYS, P13C.ARM_KEYS, P13C.CLIFF_KEYS
OUT = HERE / "results" / "review_checks_20261127.json"
STORED = json.loads((HERE / "results" / "phase13c_fwd_3d_closure.json").read_text())

RUN_DIRS = {
    "f13_ks020_L46p8_z2": P13C.S13_DIR, "f13_L46p8_smooth_k32_z2": P13C.S13_DIR,
    "f13_L46p8_Bhk_p2_z2": P13C.S13_DIR, "f13_wt_Bhk_p2_z2": P13C.S13_DIR,
    "f12_wt_z2": P13C.S12_DIR, "f12_L46p8_no38": P13C.S12_DIR, "f12_L46p8_smooth": P13C.S12_DIR,
    "f12_L46p8_sym_z2": P13C.S12_DIR,
    "f11_ks020_wt": P13C.S11_DIR, "f11_ks020_L46p8": P13C.S11_DIR,
}
MODES = (("soft22_w00", "soft22", 0.0), ("soft22_w02", "soft22", 0.02), ("soft22_w04", "soft22", 0.04),
         ("soft22_w08", "soft22", 0.08), ("hard_eps5", "hard", 5.0), ("hard_eps0p5", "hard", 0.5),
         ("hard_eps0p05", "hard", 0.05))
METRICS = ("grid81_rms", "shift10_rms", "quad4_rms", "sec7_rms", "armRL7_rms", "cliff_6zone_rms")
MODELS = ("B_hk_p1_z2", "B_hk_p2_z2", "B_smooth_k32_z2", "B_smooth_k26_z2", "B_hk_no38_z2")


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
    raw_s, raw_h, ncfg, reps = {}, {}, {}, {}
    for rn, d in RUN_DIRS.items():
        raw_s[rn] = np.where(nonadj, np.loadtxt(d / f"{rn}_contact_soft22.txt"), 0.0)
        raw_h[rn] = np.where(nonadj, np.loadtxt(d / f"{rn}_contact_hard.txt"), 0.0)
        ncfg[rn] = float(json.loads((d / f"{rn}_metrics.json").read_text())["n_configs"])
        reps[rn] = P11C.load_replicas_csv(d / f"{rn}_replicas.csv")

    # Same scoring as run_phase13c_fwd_3d_closure.eval_pair (copied; that function is nested in main()).
    rm_ref = P8A.measure_2d_contrasts(ic_c3, ic_c0, vc)
    ra_ref = P9A.measure_arm_intra_diff(ic_c3, ic_c0, vc)
    g81_ref = UKE.grid81_dlog(ic_c3, ic_c0, vc)

    def score(ic_e: np.ndarray, ic_ref: np.ndarray) -> dict:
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

    out: dict = dict(note="Our review of Gemini Phase 13, 27 Nov 2026. CtrA 3h vs 0h scoring identical to Gemini's eval_pair.")
    seed, denom, ranks, beyond = {}, {}, {}, {}
    n_reproduced = 0
    for mode, kern, prm in MODES:
        def bal(rn: str) -> np.ndarray:
            if kern == "soft22":
                return P12C.apply_random_ligation_floor(hic.balance(raw_s[rn], np.ones(G.N), vc), vc, prm)
            return hic.balance(np.where(nonadj, raw_h[rn] + prm / ncfg[rn], 0.0), np.ones(G.N), vc)

        st_p1, st_p2, st_p1_f11 = bal("f12_wt_z2"), bal("f13_wt_Bhk_p2_z2"), bal("f11_ks020_wt")
        sc = {
            "B_hk_p1_z2": score(bal("f13_ks020_L46p8_z2"), st_p1),
            "B_hk_p2_z2": score(bal("f13_L46p8_Bhk_p2_z2"), st_p2),
            "B_smooth_k32_z2": score(bal("f13_L46p8_smooth_k32_z2"), st_p1),
            "B_smooth_k26_z2": score(bal("f12_L46p8_smooth"), st_p1),
            "B_hk_no38_z2": score(bal("f12_L46p8_no38"), st_p1),
        }
        # 1. reproduction of the stored values
        for m in MODELS:
            ref = STORED["comparisons_by_regularizer"][mode]["vs_ctrA_3h"][m]
            for k in METRICS:
                assert sc[m][k] == ref[k], (mode, m, k, sc[m][k], ref[k])
                n_reproduced += 1
            assert sc[m]["cliff_drop"] == ref["cliff_50kb"]["cliff_drop_30_35_minus_40_45"], (mode, m)
        # 2. reseed: same physics, other seed, same denominator
        f11_same_den = score(bal("f11_ks020_L46p8"), st_p1)
        f11_own_den = score(bal("f11_ks020_L46p8"), st_p1_f11)
        seed[mode] = dict(
            reseed_delta_same_denominator={k: round(f11_same_den[k] - sc["B_hk_p1_z2"][k], 4) for k in METRICS + ("cliff_drop",)},
            reseed_delta_both_runs_reseeded={k: round(f11_own_den[k] - sc["B_hk_p1_z2"][k], 4) for k in METRICS + ("cliff_drop",)},
        )
        # 3. B_hk^2 with the common static denominator
        p2_common = score(bal("f13_L46p8_Bhk_p2_z2"), st_p1)
        denom[mode] = dict(p2_own_static=sc["B_hk_p2_z2"], p2_common_static=p2_common)
        # 4. ranking and model differences vs reseed size
        ranks[mode] = {k: sorted(MODELS, key=lambda m: sc[m][k]) for k in METRICS}
        bd = {}
        for other in ("B_hk_p1_z2", "B_smooth_k32_z2", "B_smooth_k26_z2", "B_hk_no38_z2"):
            for k in METRICS + ("cliff_drop",):
                diff = sc["B_hk_p2_z2"][k] - sc[other][k]
                noise = max(abs(seed[mode]["reseed_delta_same_denominator"][k]), abs(seed[mode]["reseed_delta_both_runs_reseeded"][k]))
                bd[f"p2_minus_{other}:{k}"] = dict(diff=round(diff, 4), reseed=round(noise, 4), exceeds=bool(abs(diff) > noise))
        beyond[mode] = bd
    out["n_stored_values_reproduced"] = n_reproduced
    out["reseed_L46p8"] = seed
    out["p2_denominator_effect"] = denom
    out["rank_best_first"] = ranks
    out["p2_differences_vs_reseed"] = beyond
    out["p2_best_count"] = {
        mode: {k: ranks[mode][k][0] == "B_hk_p2_z2" for k in METRICS} for mode, _, _ in MODES}

    # 5. same-kappa smooth control (replica-level, 16 independent replicas each)
    def cmp(a: str, b: str, col: str) -> dict:
        return P11C.compare_replicas(reps[a][col], reps[b][col])
    out["replica_tests_unadjusted"] = dict(
        smooth_k26_vs_smooth_k32_zRmzL=cmp("f12_L46p8_smooth", "f13_L46p8_smooth_k32_z2", "mean_zR_minus_zL"),
        p2_vs_smooth_k26_zRmzL=cmp("f13_L46p8_Bhk_p2_z2", "f12_L46p8_smooth", "mean_zR_minus_zL"),
        p1_vs_smooth_k26_zRmzL=cmp("f13_ks020_L46p8_z2", "f12_L46p8_smooth", "mean_zR_minus_zL"),
        p1_f13_vs_p1_f11_zRmzL=cmp("f13_ks020_L46p8_z2", "f11_ks020_L46p8", "mean_zR_minus_zL"),
        p1_f13_vs_p1_f11_pR=cmp("f13_ks020_L46p8_z2", "f11_ks020_L46p8", "p_right_pct"),
    )
    # 6. 13A ties and 13B controls (stored JSON)
    a = json.loads((HERE / "results" / "phase13a_sphase_closure.json").read_text())
    env = json.loads((HERE / "results" / "phase13a_pmin1e4_envelope.json").read_text())
    ties = {}
    for mech, rows in a["cal30_scans"].items():
        best = sorted(rows, key=lambda r: r["cal30_rms_unrounded"])[:4]
        ev = {(x["A_parS"], x["c_col"]): x for x in env["envelopes"][mech]["all_evaluated"]}
        As = sorted({r["A_parS"] for r in rows})
        ties[mech] = dict(
            A_grid=As, cal30_pmin1e3_selected=a["selected_by_cal30"][mech],
            top4_pmin1e3=[dict(A=r["A_parS"], c_col=r["c_col"], cal30_1e3=round(r["cal30_rms_unrounded"], 5),
                               unseen_75m_1e4=ev.get((r["A_parS"], r["c_col"]), {}).get("unseen_75m_rms")) for r in best],
        )
    out["13A_calibration_ties"] = ties
    b = json.loads((HERE / "results" / "phase13b_coop_cliff.json").read_text())
    out["13B_keys"] = sorted(b.keys())
    OUT.write_text(json.dumps(out, indent=2))
    print(f"reproduced {n_reproduced} stored values; wrote {OUT}")


if __name__ == "__main__":
    main()
