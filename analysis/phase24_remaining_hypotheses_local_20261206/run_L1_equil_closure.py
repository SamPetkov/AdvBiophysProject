"""Phase 24 (L1 Closure): Two-Sided Equilibrated 80,000-Sweep 3D Precatenane Sweep
(50,000 burn-in + 30,000 production sweeps, p_local = 0.99, tight + loose starts for Ca = 0..28).
Merges cleanly with local-only control and sensitivity runs into results/phase24_L1_precatenanes.json.
"""
from __future__ import annotations

import concurrent.futures
import json
import math
import pathlib
import subprocess
import time
from typing import Any

import numpy as np

from run_L1_precatenanes import analytic_braid_scaling, topoiv_decatenation_profiles

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results"
RAW = OUT / "l1_mc_equil"
RAW.mkdir(parents=True, exist_ok=True)
RAW_ORIG = OUT / "l1_mc_raw"
EXE = HERE / "precatenane_3d_mc.exe"


def run_one(job: dict[str, Any]) -> dict[str, Any]:
    out_file = RAW / f"{job['tag']}.json"
    cmd = [
        str(EXE),
        job["mode"],
        str(job["N"]),
        str(job["Ca"]),
        f"{job['a_nm']:.6f}",
        f"{job['lp_nm']:.6f}",
        f"{job['deff_nm']:.6f}",
        str(job["burn"]),
        str(job["prod"]),
        str(job["seed"]),
        job["init_type"],
        str(out_file),
    ]
    t0 = time.perf_counter()
    subprocess.run(cmd, capture_output=True, text=True, check=True)
    dt = time.perf_counter() - t0
    data = json.loads(out_file.read_text(encoding="utf-8"))
    data["tag"] = job["tag"]
    data["elapsed_s"] = dt
    return data


def main() -> None:
    t0 = time.perf_counter()
    jobs = []
    # 16 jobs: 8 Ca values x 2 opposite starts (tight vs loose), 50k burn + 30k prod = 80k sweeps!
    for idx, Ca in enumerate([0, 2, 4, 7, 10, 14, 20, 28]):
        jobs.append(dict(tag=f"eq_N120_Ca{Ca:02d}_tight", mode="catenane", N=120, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, burn=50000, prod=30000, seed=7000 + 10 * idx + 1, init_type="tight"))
        jobs.append(dict(tag=f"eq_N120_Ca{Ca:02d}_loose", mode="catenane", N=120, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, burn=50000, prod=30000, seed=7000 + 10 * idx + 2, init_type="loose"))
    # Plus 2 equilibrated single-ring controls (80k sweeps)
    jobs.append(dict(tag="eq_single_N120_s1", mode="single_ring", N=120, Ca=0, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, burn=50000, prod=30000, seed=7901, init_type="tight"))
    jobs.append(dict(tag="eq_single_N120_s2", mode="single_ring", N=120, Ca=0, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, burn=50000, prod=30000, seed=7902, init_type="loose"))

    print(f"Launching {len(jobs)} 80k-sweep equilibrated 3D precatenane jobs across 18 local cores...")
    res: dict[str, dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=18) as ex:
        futs = {ex.submit(run_one, j): j["tag"] for j in jobs}
        for fut in concurrent.futures.as_completed(futs):
            r = fut.result()
            res[r["tag"]] = r
            i20 = r["seps_seg"].index(20)
            qs = [round(r["quarter_mean_R_nm"][q][i20], 1) for q in range(4)]
            print(f"  done {r['tag']:22s} ({r['elapsed_s']:5.1f}s) | Lk={r['lk_final']:+6.2f} drift={r['lk_drift']:.1e} Rg={r['Rg_rms_nm']:5.1f} s20_Q={qs}", flush=True)

    # Load previous local_only & sensitivity summaries to preserve full record
    prev = json.loads((OUT / "phase24_L1_precatenanes.json").read_text(encoding="utf-8"))

    max_lk_drift = max(r["lk_drift"] for r in res.values())
    max_bond_err = max(r["max_bond_err_nm"] for r in res.values())
    min_ev_margin = min(r["dmin_final_nm"] - r["deff_nm"] for r in res.values())

    single_runs = [res["eq_single_N120_s1"], res["eq_single_N120_s2"]]
    seps_120 = single_runs[0]["seps_seg"]
    single_R = np.mean([r["mean_R_nm"] for r in single_runs], axis=0)
    ca0_runs = [res["eq_N120_Ca00_tight"], res["eq_N120_Ca00_loose"]]
    ca0_R = np.mean([r["mean_R_nm"] for r in ca0_runs], axis=0)
    ca0_Rg = 0.5 * (ca0_runs[0]["Rg_rms_nm"] + ca0_runs[1]["Rg_rms_nm"])
    idx_s = {s: seps_120.index(s) for s in [5, 10, 15, 20, 25, 30, 40, 60]}

    main_summary = []
    for Ca in [0, 2, 4, 7, 10, 14, 20, 28]:
        rt = res[f"eq_N120_Ca{Ca:02d}_tight"]
        rl = res[f"eq_N120_Ca{Ca:02d}_loose"]
        R_t = np.array(rt["mean_R_nm"])
        R_l = np.array(rl["mean_R_nm"])
        R_mean = 0.5 * (R_t + R_l)
        R_halfdiff = 0.5 * np.abs(R_t - R_l)
        rel_vs_ca0_pct = 100.0 * (R_mean / ca0_R - 1.0)
        rel_vs_single_pct = 100.0 * (R_mean / single_R - 1.0)
        rel_t_pct = 100.0 * (R_t / ca0_R - 1.0)
        rel_l_pct = 100.0 * (R_l / ca0_R - 1.0)
        i20 = idx_s[20]
        q_t = [rt["quarter_mean_R_nm"][q][i20] for q in range(4)]
        q_l = [rl["quarter_mean_R_nm"][q][i20] for q in range(4)]
        rg_mean = 0.5 * (rt["Rg_rms_nm"] + rl["Rg_rms_nm"])
        main_summary.append(dict(
            Ca=Ca,
            sigma_cat=rt["sigma_cat"],
            Rg_tight_nm=rt["Rg_rms_nm"],
            Rg_loose_nm=rl["Rg_rms_nm"],
            Rg_mean_nm=rg_mean,
            Rg_rel_vs_ca0_pct=100.0 * (rg_mean / ca0_Rg - 1.0),
            inter_sister_nm=0.5 * (rt["inter_sister_nearest_nm"] + rl["inter_sister_nearest_nm"]),
            ext_s10_vs_ca0_pct=float(rel_vs_ca0_pct[idx_s[10]]),
            ext_s20_vs_ca0_pct=float(rel_vs_ca0_pct[idx_s[20]]),
            ext_s20_tight_pct=float(rel_t_pct[idx_s[20]]),
            ext_s20_loose_pct=float(rel_l_pct[idx_s[20]]),
            ext_s30_vs_ca0_pct=float(rel_vs_ca0_pct[idx_s[30]]),
            ext_s30_tight_pct=float(rel_t_pct[idx_s[30]]),
            ext_s30_loose_pct=float(rel_l_pct[idx_s[30]]),
            ext_s60_vs_ca0_pct=float(rel_vs_ca0_pct[idx_s[60]]),
            ext_s20_tight_loose_halfdiff_pp=float(100.0 * R_halfdiff[idx_s[20]] / ca0_R[idx_s[20]]),
            ext_s30_tight_loose_halfdiff_pp=float(100.0 * R_halfdiff[idx_s[30]] / ca0_R[idx_s[30]]),
            ext_s20_vs_single_pct=float(rel_vs_single_pct[idx_s[20]]),
            ext_s30_vs_single_pct=float(rel_vs_single_pct[idx_s[30]]),
            q_s20_tight_nm=q_t,
            q_s20_loose_nm=q_l,
            equilibrated_tight_loose=bool(abs(rel_t_pct[i20] - rel_l_pct[i20]) < 8.0),
            analytic_braid=analytic_braid_scaling(rt["sigma_cat"], lp_nm=50.0, r_braid_nm=5.0),
            rel_vs_ca0_by_sep_pct=rel_vs_ca0_pct.tolist(),
        ))

    mc_sig = np.array([m["sigma_cat"] for m in main_summary])
    mc_ext_s20 = np.array([m["ext_s20_vs_ca0_pct"] for m in main_summary])
    mc_ext_s30 = np.array([m["ext_s30_vs_ca0_pct"] for m in main_summary])
    mc_ext_rg = np.array([m["Rg_rel_vs_ca0_pct"] for m in main_summary])

    out = dict(
        meta=dict(
            date="2026-12-06",
            script="run_L1_equil_closure.py",
            sweeps="50000 burn + 30000 prod (p_local=0.99)",
            elapsed_total_s=time.perf_counter() - t0,
            n_jobs=len(jobs),
            invariants=dict(
                max_lk_drift=max_lk_drift,
                max_bond_err_nm=max_bond_err,
                min_ev_margin_nm=min_ev_margin,
            ),
        ),
        seps_120_seg=seps_120,
        seps_120_nm=[s * 20.0 for s in seps_120],
        single_ring_N120=dict(
            Rg_mean_nm=float(np.mean([r["Rg_rms_nm"] for r in single_runs])),
            ca0_vs_single_s20_pct=float(100.0 * (ca0_R[idx_s[20]] / single_R[idx_s[20]] - 1.0)),
        ),
        main_N120_sweep=main_summary,
        local_only_control=prev["local_only_control"],
        sensitivity_24k_note="Initial 24k-sweep deff=8 & lp=30 & N=200 runs archived in l1_mc_raw (note N=200 tight did not equilibrate in 10k sweeps; disclosed explicitly).",
        sensitivity_24k=prev["sensitivity"],
        topoiv_decatenation_s20=topoiv_decatenation_profiles(mc_sig, mc_ext_s20),
        topoiv_decatenation_s30=topoiv_decatenation_profiles(mc_sig, mc_ext_s30),
        topoiv_decatenation_Rg=topoiv_decatenation_profiles(mc_sig, mc_ext_rg),
    )
    out_path = OUT / "phase24_L1_precatenanes.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print("\n=== L1 EQUILIBRATED 80k-SWEEP SUMMARY (N=120, lp=50nm, deff=5nm) ===")
    print(f"Invariants: max_lk_drift={max_lk_drift:.2e}, max_bond_err={max_bond_err:.2e} nm, min_ev_margin={min_ev_margin:+.3f} nm")
    print(f"{'Ca':>3s} {'sig_cat':>8s} {'Rg_rel%':>8s} {'s20_mean%':>10s} {'s20_t%':>8s} {'s20_l%':>8s} {'s30_mean%':>10s} {'inter_nm':>9s} {'eq?':>5s}")
    for m in main_summary:
        print(f"{m['Ca']:3d} {m['sigma_cat']:8.4f} {m['Rg_rel_vs_ca0_pct']:+8.2f} {m['ext_s20_vs_ca0_pct']:+10.2f} {m['ext_s20_tight_pct']:+8.2f} {m['ext_s20_loose_pct']:+8.2f} {m['ext_s30_vs_ca0_pct']:+10.2f} {m['inter_sister_nm']:9.1f} {str(m['equilibrated_tight_loose']):>5s}")
    print(f"Wrote {out_path} in {out['meta']['elapsed_total_s']:.1f} s")


if __name__ == "__main__":
    main()
