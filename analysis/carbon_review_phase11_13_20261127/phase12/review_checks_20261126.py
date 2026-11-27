"""Review checks for Phase 12 (26 Nov 2026 review; docs/CARBON_REVIEW_PHASE11_12_20261126.md).

Read-only on all Phase 12 inputs; writes only results/review_checks_20261126.json, which build_phase12_doc.py reads for
its "Review corrections" section. Scoring replicates eval_ic_vs of run_phase12c_fwd_3d_analysis.py (81-block, armRL7,
50-kb cliff, ori-ter) and is asserted to reproduce the stored 12C values before anything new is computed.
  1. Zero-change null on CtrA 3h: predict dlog = 0 everywhere (81-block RMS, armRL7 RMS).
  2. Hard-kernel pseudocount sweep: eps = f / N_cfg, f in (5, 0.5, 0.05, 0.005); 12C uses f = 0.5.
  3. Background floor w_bg extended beyond the stored 0.04 edge, for the k_stall = 0.020 population ensemble and for the
     kappa = 0 symmetric control (f12_L46p8_sym_z2), soft22, vs CtrA 3h; model and CtrA 3h ori-ter contact.
  4. EV run (f11_ks020_L46p8) vs phantom (f12_ks020_L46p8_phantom_matched): Welch t on per-replica span, zmax - ori,
     ori z, ter z, R110.
  5. 12A2 ForkAbsorb vs the pulse-only solution (two_state_off, dk_off = 0) at the same A_parS, tau: max relative
     difference over 0..85 min, and the largest fraction of SMC mass beyond the fork front in the pulse solution.
  6. 12A near-equivalent cal30 points re-evaluated with the 12A scoring code at pmin = 1e-4 (as the reported
     evaluation): the selected 12A3 point (reproduction check) and three runner-up points.
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import csv  # noqa: E402
import json  # noqa: E402
import pathlib  # noqa: E402
import sys  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import ttest_ind  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
P11 = ROOT / "analysis" / "phase11_quantitative_3d_and_unified_kinetics_20261124"
for p in (str(HERE), str(P11)):
    if p not in sys.path:
        sys.path.insert(0, p)

import microscopic_sphase_engine as MSE  # noqa: E402
import unified_kinetics_engine as UKE  # noqa: E402
import gnet as G  # noqa: E402
import hic  # noqa: E402
import population as POP  # noqa: E402
import run_phase2_tournament as P2  # noqa: E402
import run_phase4_cellcycle_tournament as P4C  # noqa: E402
import run_phase8a_chiral_slip_tournament as P8A  # noqa: E402
import run_phase9a_chiral_closure as P9A  # noqa: E402
import run_phase11c_fwd_3d_analysis as P11C  # noqa: E402
import run_phase12a_microscopic_sphase as P12A  # noqa: E402  (main() not called)
import run_phase12c_fwd_3d_analysis as P12C  # noqa: E402  (main() not called)
import test3a_gdna_and_perturbations as T3A  # noqa: E402

ZONES = [z for _, _, z in P2.SEC_ZONES]
ARM_KEYS = [str(s * 10) for s in P9A.ARM_SCALES]
CLIFF_KEYS = [k for k, _, _ in MSE.FINE_CLIFF_ZONES]
S12, S11 = HERE / "track12c_runs", P11 / "track11c_stage2"


def score(ic_e, ref_ic, vm, ic_real, ic_base, real_cf):
    g81 = UKE.grid81_dlog(ic_e, ref_ic, vm); g81r = UKE.grid81_dlog(ic_real, ic_base, vm)
    ma = P9A.measure_arm_intra_diff(ic_e, ref_ic, vm); mr = P9A.measure_arm_intra_diff(ic_real, ic_base, vm)
    cf = MSE.measure_fine_cliff_50kb(ic_e, ref_ic, vm)
    return dict(grid81_rms=float(np.sqrt(np.mean((g81 - g81r) ** 2))),
                armRL7_rms=float(np.sqrt(np.mean([(ma["R_minus_L"][a] - mr["R_minus_L"][a]) ** 2 for a in ARM_KEYS]))),
                cliff_6zone_rms=float(np.sqrt(np.mean([(cf[z] - real_cf[z]) ** 2 for z in CLIFF_KEYS]))),
                cliff_drop=float(cf["cliff_drop_30_35_minus_40_45"]),
                ori_ter_x1e4=float(UKE.ori_ter_contact_x1e4(ic_e, vm)))


def maps_part(out):
    man5 = json.loads((ROOT / "analysis/gse74364_prospective_20261123/results/gse74364_geo_manifest.json").read_text())
    c5 = ROOT / "analysis/gse74364_prospective_20261123/geo_cache"
    v0 = hic.valid_mask(hic.load_raw(0))
    L = {k: P8A.load_gz(c5 / man5[k]["file"]) for k in ("ctrA_0h_ncoi", "ctrA_2h_ncoi", "ctrA_3h_ncoi")}
    vc = v0.copy()
    for k in L:
        vc &= hic.valid_mask(L[k])
    one = np.ones(G.N)
    c0, c3 = hic.balance(L["ctrA_0h_ncoi"], one, vc), hic.balance(L["ctrA_3h_ncoi"], one, vc)
    real_cf = MSE.measure_fine_cliff_50kb(c3, c0, vc)
    g81r = UKE.grid81_dlog(c3, c0, vc); mr = P9A.measure_arm_intra_diff(c3, c0, vc)
    out["zero_change_null_ctrA3h"] = dict(grid81_rms=float(np.sqrt(np.mean(g81r ** 2))),
                                         armRL7_rms=float(np.sqrt(np.mean([mr["R_minus_L"][a] ** 2 for a in ARM_KEYS]))))
    out["ctrA3h_real_ori_ter_x1e4"] = float(UKE.ori_ter_contact_x1e4(c3, vc))

    ii, jj = np.meshgrid(np.arange(G.N), np.arange(G.N), indexing="ij")
    nonadj = (np.abs(ii - jj) > 1) & ~((ii == 0) & (jj == G.N - 1)) & ~((ii == G.N - 1) & (jj == 0))

    def load(d, rn, kern, f=0.5):
        m = np.loadtxt(d / f"{rn}_contact_{kern}.txt")
        if kern == "hard":
            n = json.loads((d / f"{rn}_metrics.json").read_text())["n_configs"]
            m = m + f / n
        return np.where(nonadj, m, 0.0)

    bal = lambda M: hic.balance(M, one, vc)
    runs = {"B_hk_mono_L46p8": (S11, "f11_ks020_L46p8"), "B_smooth_L46p8": (S12, "f12_L46p8_smooth"),
            "B_hk_no38_L46p8": (S12, "f12_L46p8_no38")}
    j12 = json.loads((HERE / "results/phase12c_fwd_3d_closure.json").read_text())
    for kern in ("soft22", "hard"):  # reproduction check against the stored 12C values
        ref = bal(load(S12, "f12_wt_z2", kern))
        for key, (d, rn) in runs.items():
            s = score(bal(load(d, rn, kern)), ref, vc, c3, c0, real_cf)
            stored = j12["comparisons_by_kernel"][kern]["vs_ctrA_3h"][key]
            for q in ("grid81_rms", "armRL7_rms", "cliff_6zone_rms"):
                assert abs(s[q] - stored[q]) < 6e-5, (kern, key, q, s[q], stored[q])
    sweep = []
    for f in (5.0, 0.5, 0.05, 0.005):
        ref = bal(load(S12, "f12_wt_z2", "hard", f))
        row = dict(f=f)
        for key, (d, rn) in runs.items():
            row[key] = score(bal(load(d, rn, "hard", f)), ref, vc, c3, c0, real_cf)
        sweep.append(row)
    out["hard_pseudocount_sweep_vs_ctrA3h"] = sweep

    w26 = P11C.discrete_lognormal_weights((1.5, 2.0, 2.6, 3.2), mean_g=2.6, cv=0.30)
    g2k = {1.5: "f11_ks020_L27", 2.0: "f11_ks020_L36", 2.6: "f11_ks020_L46p8", 3.2: "f11_ks020_L57p6"}
    pop = bal(sum(w * load(S11, g2k[g], "soft22") for g, w in w26.items()))
    refw = bal(load(S12, "f12_wt_z2", "soft22")); sym = bal(load(S12, "f12_L46p8_sym_z2", "soft22"))
    stored_bg = {r["w_bg"]: r for r in j12["soft22_random_ligation_floor_sensitivity"]}
    rows = []
    for w in (0.0, 0.02, 0.04, 0.08, 0.16, 0.32, 0.64):
        r = P12C.apply_random_ligation_floor(refw, vc, w)
        sp = score(P12C.apply_random_ligation_floor(pop, vc, w), r, vc, c3, c0, real_cf)
        ss = score(P12C.apply_random_ligation_floor(sym, vc, w), r, vc, c3, c0, real_cf)
        if w in stored_bg:
            assert abs(sp["grid81_rms"] - stored_bg[w]["ctrA3h_pop_grid81_rms"]) < 6e-5, (w, sp["grid81_rms"])
        rows.append(dict(w_bg=w, pop_grid81_rms=sp["grid81_rms"], pop_armRL7_rms=sp["armRL7_rms"],
                         pop_ori_ter_x1e4=sp["ori_ter_x1e4"], sym_grid81_rms=ss["grid81_rms"]))
    out["wbg_extended_sweep_vs_ctrA3h"] = rows


def replica_part(out):
    def load(p):
        cols = {}
        with open(p) as f:
            for row in csv.DictReader(f):
                for k, v in row.items():
                    cols.setdefault(k, []).append(float(v))
        return {k: np.array(v) for k, v in cols.items()}
    ev = load(S11 / "f11_ks020_L46p8_replicas.csv"); ph = load(S12 / "f12_ks020_L46p8_phantom_matched_replicas.csv")
    q = {"span": lambda d: d["mean_span"], "zmax_minus_ori": lambda d: d["mean_zmax"] - d["mean_ori_z"],
         "ori_z": lambda d: d["mean_ori_z"], "ter_z": lambda d: d["mean_ter_z"], "R110": lambda d: d["mean_R_arm_110_125"]}
    res = {}
    for k, fn in q.items():
        a, b = fn(ev), fn(ph); t, p = ttest_ind(a, b, equal_var=False)
        res[k] = dict(ev_mean=float(a.mean()), phantom_mean=float(b.mean()), welch_t=float(t), p_welch=float(p), n=(int(a.size), int(b.size)))
    out["ev_vs_phantom_ks020_L46p8"] = res


def forkabsorb_part(out, BR, BL, k0, ks, J0):
    a12 = json.loads((HERE / "results/phase12a_microscopic_sphase.json").read_text())
    sel = a12["selected_by_cal30"]["12A2_ForkAbsorb"]; v = a12["fork_speeds_kb_per_min"]
    rec = tuple(range(0, 86))
    fa = MSE.solve_kb_td_microscopic(BR, BL, k0, 0.005, ks, J0, 85.0, "fork_absorb", A_parS=sel["A_parS"], tau_load=sel["tau"],
                                     v_fork_R=v["vR"], v_fork_L=v["vL"], record_times=rec)
    pu = MSE.solve_kb_td_microscopic(BR, BL, k0, 0.005, ks, J0, 85.0, "two_state_off", A_parS=sel["A_parS"], tau_load=sel["tau"],
                                     dk_off=0.0, v_fork_R=v["vR"], v_fork_L=v["vL"], record_times=rec)
    rel = max(float(np.max(np.abs(fa[t] - pu[t])) / max(np.max(pu[t]), 1e-300)) for t in rec if t > 0)
    M = len(BR); worst = 0.0
    for t in rec[1:]:
        nR = max(3, min(int(np.floor(v["vR"] * t / 10.0)) + 1, M)); nL = max(3, min(int(np.floor(v["vL"] * t / 10.0)) + 1, M))
        tot = pu[t].sum(); beyond = pu[t][nR:, :].sum() + pu[t][:, nL:].sum()
        worst = max(worst, beyond / tot if tot > 0 else 0.0)
    out["forkabsorb_vs_pulse_only"] = dict(A_parS=sel["A_parS"], tau=sel["tau"], max_rel_diff=rel, max_mass_fraction_beyond_fork=worst)


def ridge_part(out, BR, BL, kap0, kst, J0):
    man3 = json.loads((ROOT / "analysis/external_validation_20261121/results/geo_manifest.json").read_text())
    p4s = json.loads((ROOT / "analysis/confined_rod_20261122/results/phase4_static_and_external.json").read_text())
    p4c = json.loads((ROOT / "analysis/confined_rod_20261122/results/phase4_cellcycle_tournament.json").read_text())
    p4f = json.loads((ROOT / "analysis/confined_rod_20261122/results/phase4f_3d_ext_and_10m.json").read_text())
    rc = float(p4s["rc"]); sf = p4s["static_fit"]; kp0, L0 = float(sf["k_perp"]), float(sf["L0"])
    raw0 = hic.load_raw(0)
    gdna0 = T3A.load_gdna_10kb(man3["gDNA_0m"]["file"])
    valid_g = hic.valid_mask(raw0) & (gdna0 > 0.2)
    r_sec = {(int(t), z): float(val) for t, zv in p4c["real_sec_profile"].items() for z, val in zv.items()}
    real10 = {z: float(val) for z, val in p4f["real_sec_10m"].items()}
    pop_gd = p4c["brackets"]["gdna_direct"]; vR, vL = float(pop_gd["vR"]), float(pop_gd["vL"])
    rho_wt = UKE.solve_kb_ss(BR, BL, kap0, 0.005, kst, J0, ter_bc="absorbing")
    P_ref = float(np.max(np.sum(rho_wt, axis=1)))
    unrep0 = dict(prob=1.0, ti=np.inf, ti_lo=np.inf, ti_hi=np.inf, t=0.0, rep=np.zeros(G.N, bool),
                  ages=np.full(G.N, np.nan), x=G.x_truth(G.IDX), vR=vR, vL=vL, XR=0.0, XL=0.0)
    C0 = P12A._eval_cell_micro((unrep0, rc, (2.0, 25.0), kp0, L0, rho_wt, rho_wt))
    nm0 = hic.balance(C0, np.ones(G.N), valid_g)

    def eval_times(snaps, pool):
        nm = {0: nm0}; a = float(pop_gd.get("a", 1.0))
        for t in (10, 30, 45, 60, 75):
            cells = POP.states(t, pop_gd["m"], pop_gd["sd"], vR, vL, pmin=1e-4)
            ptot = sum(c["prob"] for c in cells); C = np.zeros((G.N, G.N))
            age = lambda c: rho_wt if not np.isfinite(c["ti"]) else snaps[min(int(round(max(float(c["t"]) - float(c["ti"]), 0.0))), 85)]
            for part in pool.map(P12A._eval_cell_micro, [(c, rc, (2.0, 25.0), kp0, L0, rho_wt, age(c)) for c in cells], chunksize=4):
                C += part
            C /= ptot
            if a < 1.0:
                C = a * C + (1.0 - a) * C0
            nm[t] = hic.balance(C, np.ones(G.N), valid_g)
        return nm

    def sc(nm):
        prof = {t: P4C.sec_zones_of(nm[t], nm[0], valid_g) for t in (10, 30, 45, 60, 75)}
        def rr(keys):
            rv = np.array([r_sec[k] for k in keys]); sv = np.array([prof[t][z] for t, z in keys])
            return float(np.sqrt(np.mean((sv - rv) ** 2))), float(np.corrcoef(sv, rv)[0, 1])
        return dict(cal30=rr([(30, z) for z in ZONES]), u75=rr([(75, z) for z in ZONES]),
                    p4575=rr([(t, z) for t in (45, 60, 75) for z in ZONES]))

    specs = [("12A3_selected", 12.0, 0.015, False), ("12A3_runner_up", 20.0, 0.015, False),
             ("12A3_third_A48_edge", 48.0, 0.04, False), ("12A5_runner_up", 20.0, 0.025, True)]
    res = {}
    with ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 4)) as pool:
        for lbl, A, c, act in specs:
            sn = MSE.solve_kb_td_microscopic(BR, BL, kap0, 0.005, kst, J0, t_total=85.0, mechanism="smc_collision", A_parS=A, tau_load=20.0,
                                             c_col=c, P_ref=P_ref, v_fork_R=vR, v_fork_L=vL, active_sphase_clock=act, record_times=tuple(range(0, 86)))
            res[lbl] = dict(A_parS=A, c_col=c, active_clock=act, **sc(eval_times(sn, pool)))
            print(lbl, res[lbl], flush=True)
    a12 = json.loads((HERE / "results/phase12a_microscopic_sphase.json").read_text())
    st = a12["full_sphase_evaluation_pmin1e4"]["12A3_SMCCollision"]
    assert abs(res["12A3_selected"]["cal30"][0] - st["cal30_sec_rms"]) < 6e-5 and abs(res["12A3_selected"]["u75"][0] - st["unseen_75m_rms"]) < 6e-5
    res["acceptance_criteria"] = a12["acceptance_criteria"]
    out["sphase_near_equivalent_points_pmin1e4"] = res


def main() -> None:
    out = dict(design=__doc__)
    maps_part(out)
    replica_part(out)
    p11a = json.loads((P11 / "results/phase11a_bounded_bell_and_grid.json").read_text())
    lk = p11a["static_extended_grid_audit"]["locked_absorbing_B_hk"]
    k0, ks, J0 = float(lk["kappa_0"]), float(lk["k_stall_per_min"]), float(lk["J0"])
    BR, BL = UKE.arm_split(MSE.build_phase12_barrier_fields()["B_hk"])
    forkabsorb_part(out, BR, BL, k0, ks, J0)
    ridge_part(out, BR, BL, k0, ks, J0)
    (HERE / "results/review_checks_20261126.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "design"}, indent=1)[:6000])


if __name__ == "__main__":
    main()
