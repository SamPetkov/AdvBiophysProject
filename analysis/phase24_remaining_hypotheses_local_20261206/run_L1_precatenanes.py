"""Phase 24 (L1): Parallel 24-Core 3D Precatenane (Braided Two-Sister WLC) Sweep +
Analytical Marko-Charvin Elastic Braid & Topo IV Decatenation Kinetics.

Runs compiled precatenane_3d_mc.exe across up to 22 local CPU cores in parallel:
  1) Main sweep (N=120, L=2400 nm = 7.06 kb = 48 lp, a=20 nm, lp=50 nm, deff=5 nm):
     - Single isolated ring (control, 2 seeds)
     - Catenanes at Ca in {0, 2, 4, 7, 10, 14, 20, 28} (sigma_cat = 0 .. 0.0417):
       2 independent seeds each, starting from BOTH tight AND loose initial conditions
       to prove two-sided equilibration!
  2) Strict local-only (100% swept-triangle, zero self-knotting possible) control at Ca=0, 10, 20.
  3) Finite-size scaling check at N=200 (L=4000 nm = 11.76 kb = 80 lp): Ca in {0, 12, 24, 34}
     (matching sigma_cat = 0, 0.0107, 0.0214, 0.0304).
  4) Sensitivity checks at deff=8 nm (low salt / NAP-thickened) and lp=30 nm (HU-softened DNA).
  5) Analytical Marko (1997) / Charvin et al. (2005) braid elasticity + Topo IV decatenation ODE
     mapped to Harju's deposited behind-fork 40-kb profiles!

Outputs:
  results/phase24_L1_precatenanes.json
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

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "results"
RAW = OUT / "l1_mc_raw"
RAW.mkdir(parents=True, exist_ok=True)
EXE = HERE / "precatenane_3d_mc.exe"

B_HELIX = 10.5
B0_NM = 0.34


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
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    dt = time.perf_counter() - t0
    data = json.loads(out_file.read_text(encoding="utf-8"))
    data["tag"] = job["tag"]
    data["group"] = job["group"]
    data["elapsed_s"] = dt
    return data


def analytic_braid_scaling(sigma_cat: float, lp_nm: float = 50.0, r_braid_nm: float = 5.0) -> dict[str, float]:
    """First-principles geometric + elastic braid scaling (Marko 1997 / Charvin et al. 2005).
    One full catenation turn (Ca=1) corresponds to two strands crossing twice; pitch P = L / Ca = (b * b0) / sigma_cat.
    Helical pitch angle psi satisfies tan(psi) = 2 * pi * r_braid / P.
    1) Geometric axial shortening along braid centerline: cos(psi) = 1 / sqrt(1 + (2*pi*r_braid / P)^2).
    2) Bundle stiffening: two uncoupled parallel duplexes in a braided bundle have bending modulus 2*B -> l_p,eff = 2*l_p.
       (At high braiding or braid buckling into supercoiled plectonemic braids, effective span shrinks!)
    For Gaussian/WLC interior arc of length Delta_s >> l_p:
       R(Delta_s) / R_single(Delta_s) = sqrt( (l_p,eff / l_p) * cos(psi) ).
    Note: pure geometric helical shortening with NO stiffening gives sqrt(cos(psi)) - 1 < 0;
          ideal 2-duplex bundle stiffening gives sqrt(2 * cos(psi)) - 1 (up to +41.4% at small sigma_cat,
          falling as cos(psi) drops at large sigma_cat!).
    """
    if sigma_cat <= 0.0:
        return dict(sigma_cat=0.0, pitch_nm=float("inf"), cos_psi=1.0,
                    pure_geom_ext_pct=0.0, ideal_bundle_2lp_ext_pct=0.0)
    pitch_nm = (B_HELIX * B0_NM) / sigma_cat
    tan_psi = 2.0 * math.pi * r_braid_nm / pitch_nm
    cos_psi = 1.0 / math.sqrt(1.0 + tan_psi * tan_psi)
    return dict(
        sigma_cat=sigma_cat,
        pitch_nm=pitch_nm,
        cos_psi=cos_psi,
        pure_geom_ext_pct=100.0 * (math.sqrt(cos_psi) - 1.0),
        ideal_bundle_2lp_ext_pct=100.0 * (math.sqrt(2.0 * cos_psi) - 1.0),
    )


def topoiv_decatenation_profiles(
    mc_sigma: np.ndarray,
    mc_ext_pct: np.ndarray,
    v_fork_kb_min: float = 27.54,
) -> dict[str, Any]:
    """Map simulated single-sister extension E(sigma_cat) onto behind-fork distance d_beh
    under Topo IV decatenation:
      sigma_cat(d_beh) = sigma_cat_0 * exp(-d_beh / (v_fork * tau_topoiv))
    where sigma_cat_0 = phi_swivel * |sigma_fork| is initial precatenane density right behind the fork
    (Cebrian et al. 2015, Postow et al. 2001: typical sigma_cat_0 ~ 0.01 - 0.035;
     E. coli/Caulobacter sister cohesion/decatenation timescale tau_topoiv ~ 5 - 20 min, Wang et al. 2008).
    """
    d_grid = np.arange(0.0, 1005.0, 20.0)
    curves = {}
    for sig0 in [0.010, 0.020, 0.030, 0.040]:
        for tau in [5.0, 15.0, 30.0, 66.0]:
            sig_d = sig0 * np.exp(-d_grid / (v_fork_kb_min * tau))
            ext_d = np.interp(sig_d, mc_sigma, mc_ext_pct)
            m40 = (d_grid >= 40.0) & (d_grid <= 300.0)
            curves[f"sig0_{sig0:.3f}_tau_{int(tau)}m"] = dict(
                sigma_cat_0=sig0,
                tau_topoiv_min=tau,
                at_fork_pct=float(ext_d[0]),
                mean_40_300kb_pct=float(ext_d[m40].mean()),
                at_300kb_pct=float(np.interp(300.0, d_grid, ext_d)),
                at_600kb_pct=float(np.interp(600.0, d_grid, ext_d)),
                d_kb=d_grid.tolist(),
                ext_pct=ext_d.tolist(),
            )
    return curves


def main() -> None:
    t_start = time.perf_counter()
    jobs: list[dict[str, Any]] = []

    # 1) Main N=120 sweep (L=2400 nm = 7.06 kb, a=20 nm, lp=50 nm, deff=5 nm)
    # 12k burn + 12k prod = 24k sweeps (~45-55 s per job, all in parallel across 22 cores!)
    jobs.append(dict(tag="single_N120_s1", group="single_N120", mode="single_ring", N=120, Ca=0, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, burn=12000, prod=12000, seed=1001, init_type="tight"))
    jobs.append(dict(tag="single_N120_s2", group="single_N120", mode="single_ring", N=120, Ca=0, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, burn=12000, prod=12000, seed=1002, init_type="loose"))

    for idx, Ca in enumerate([0, 2, 4, 7, 10, 14, 20, 28]):
        # Tight start (seed A) + Loose start (seed B) -> proves two-sided equilibration!
        jobs.append(dict(tag=f"cat_N120_Ca{Ca:02d}_tight", group="main_N120", mode="catenane", N=120, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, burn=12000, prod=12000, seed=2000 + 10 * idx + 1, init_type="tight"))
        jobs.append(dict(tag=f"cat_N120_Ca{Ca:02d}_loose", group="main_N120", mode="catenane", N=120, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, burn=12000, prod=12000, seed=2000 + 10 * idx + 2, init_type="loose"))

    # 2) Strict 100% local-only (zero self-knotting possible) control at Ca = 0, 10, 20
    for idx, Ca in enumerate([0, 10, 20]):
        jobs.append(dict(tag=f"local_N120_Ca{Ca:02d}_tight", group="local_ctrl_N120", mode="catenane_local", N=120, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, burn=60000, prod=40000, seed=3000 + idx, init_type="tight"))

    # 3) Finite-size scaling check: N=200 (L=4000 nm = 11.76 kb = 80 lp)
    # Match sigma_cat = 0, 0.0107 (Ca=12), 0.0214 (Ca=24), 0.0304 (Ca=34)
    for idx, Ca in enumerate([0, 12, 24, 34]):
        jobs.append(dict(tag=f"cat_N200_Ca{Ca:02d}_tight", group="finitesize_N200", mode="catenane", N=200, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, burn=10000, prod=10000, seed=4000 + idx, init_type="tight"))

    # 4) Sensitivity: deff=8 nm and lp=30 nm at Ca=0, 10, 20 (N=120)
    for idx, Ca in enumerate([0, 10, 20]):
        jobs.append(dict(tag=f"sens_deff8_Ca{Ca:02d}", group="sens_deff8", mode="catenane", N=120, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=8.0, burn=12000, prod=12000, seed=5000 + idx, init_type="tight"))
        jobs.append(dict(tag=f"sens_lp30_Ca{Ca:02d}", group="sens_lp30", mode="catenane", N=120, Ca=Ca, a_nm=20.0, lp_nm=30.0, deff_nm=5.0, burn=12000, prod=12000, seed=6000 + idx, init_type="tight"))

    print(f"Launching {len(jobs)} 3D precatenane MC jobs across 20 local CPU cores...")
    results_by_tag: dict[str, dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=20) as ex:
        futs = {ex.submit(run_one, j): j["tag"] for j in jobs}
        for fut in concurrent.futures.as_completed(futs):
            tag = futs[fut]
            r = fut.result()
            results_by_tag[tag] = r
            print(f"  done {tag:26s} ({r['elapsed_s']:5.1f}s) | Lk={r['lk_final']:+6.2f} drift={r['lk_drift']:.1e} dmin={r['dmin_final_nm']:.2f} Rg={r['Rg_rms_nm']:.1f} inter={r['inter_sister_nearest_nm']:.1f}", flush=True)

    # Verify strict topological & geometric invariants across ALL jobs
    max_lk_drift = max(r["lk_drift"] for r in results_by_tag.values())
    max_bond_err = max(r["max_bond_err_nm"] for r in results_by_tag.values())
    min_ev_margin = min(r["dmin_final_nm"] - r["deff_nm"] for r in results_by_tag.values())

    # Aggregate main N=120 sweep relative to Ca=0 (and relative to single_ring)
    # Use interior arc separations s = 10, 15, 20, 25, 30 segments (200..600 nm = 4..12 lp, <= L/4!)
    single_runs = [results_by_tag["single_N120_s1"], results_by_tag["single_N120_s2"]]
    seps_120 = single_runs[0]["seps_seg"]
    single_R = np.mean([r["mean_R_nm"] for r in single_runs], axis=0)
    ca0_runs = [results_by_tag["cat_N120_Ca00_tight"], results_by_tag["cat_N120_Ca00_loose"]]
    ca0_R = np.mean([r["mean_R_nm"] for r in ca0_runs], axis=0)

    # Helper to extract separation indices for s in {10, 20, 30} (200, 400, 600 nm = 4, 8, 12 lp)
    idx_s = {s: seps_120.index(s) for s in [5, 10, 15, 20, 25, 30, 40, 60]}
    main_summary = []
    for Ca in [0, 2, 4, 7, 10, 14, 20, 28]:
        rt = results_by_tag[f"cat_N120_Ca{Ca:02d}_tight"]
        rl = results_by_tag[f"cat_N120_Ca{Ca:02d}_loose"]
        R_t = np.array(rt["mean_R_nm"])
        R_l = np.array(rl["mean_R_nm"])
        R_mean = 0.5 * (R_t + R_l)
        R_halfdiff = 0.5 * np.abs(R_t - R_l)
        rel_vs_ca0_pct = 100.0 * (R_mean / ca0_R - 1.0)
        rel_vs_single_pct = 100.0 * (R_mean / single_R - 1.0)
        # Quarter-to-quarter drift on s=20 (400 nm = 8 lp)
        i20 = idx_s[20]
        q_t = [rt["quarter_mean_R_nm"][q][i20] for q in range(4)]
        q_l = [rl["quarter_mean_R_nm"][q][i20] for q in range(4)]
        # Relative extension at key interior arcs (s=10, 20, 30 = 200, 400, 600 nm)
        main_summary.append(dict(
            Ca=Ca,
            sigma_cat=rt["sigma_cat"],
            Rg_tight_nm=rt["Rg_rms_nm"],
            Rg_loose_nm=rl["Rg_rms_nm"],
            Rg_mean_nm=0.5 * (rt["Rg_rms_nm"] + rl["Rg_rms_nm"]),
            Rg_rel_vs_ca0_pct=100.0 * (0.5 * (rt["Rg_rms_nm"] + rl["Rg_rms_nm"]) / (0.5 * (ca0_runs[0]["Rg_rms_nm"] + ca0_runs[1]["Rg_rms_nm"])) - 1.0),
            inter_sister_nm=0.5 * (rt["inter_sister_nearest_nm"] + rl["inter_sister_nearest_nm"]),
            ext_s10_vs_ca0_pct=float(rel_vs_ca0_pct[idx_s[10]]),
            ext_s20_vs_ca0_pct=float(rel_vs_ca0_pct[idx_s[20]]),
            ext_s30_vs_ca0_pct=float(rel_vs_ca0_pct[idx_s[30]]),
            ext_s60_vs_ca0_pct=float(rel_vs_ca0_pct[idx_s[60]]),
            ext_s20_tight_loose_halfdiff_pp=float(100.0 * R_halfdiff[idx_s[20]] / ca0_R[idx_s[20]]),
            ext_s20_vs_single_pct=float(rel_vs_single_pct[idx_s[20]]),
            ext_s30_vs_single_pct=float(rel_vs_single_pct[idx_s[30]]),
            q_s20_tight_nm=q_t,
            q_s20_loose_nm=q_l,
            analytic_braid=analytic_braid_scaling(rt["sigma_cat"], lp_nm=50.0, r_braid_nm=5.0),
            rel_vs_ca0_by_sep_pct=rel_vs_ca0_pct.tolist(),
        ))

    # Local-only control comparison
    loc0 = results_by_tag["local_N120_Ca00_tight"]
    local_ctrl_summary = {}
    for Ca in [0, 10, 20]:
        r = results_by_tag[f"local_N120_Ca{Ca:02d}_tight"]
        rel = 100.0 * (np.array(r["mean_R_nm"]) / np.array(loc0["mean_R_nm"]) - 1.0)
        local_ctrl_summary[str(Ca)] = dict(
            sigma_cat=r["sigma_cat"],
            Rg_nm=r["Rg_rms_nm"],
            ext_s20_vs_ca0_pct=float(rel[idx_s[20]]),
            ext_s30_vs_ca0_pct=float(rel[idx_s[30]]),
            lk_drift=r["lk_drift"],
        )

    # Finite-size N=200 summary
    fs0 = results_by_tag["cat_N200_Ca00_tight"]
    seps_200 = fs0["seps_seg"]
    fs_summary = []
    for Ca in [0, 12, 24, 34]:
        r = results_by_tag[f"cat_N200_Ca{Ca:02d}_tight"]
        rel = 100.0 * (np.array(r["mean_R_nm"]) / np.array(fs0["mean_R_nm"]) - 1.0)
        fs_summary.append(dict(
            Ca=Ca,
            sigma_cat=r["sigma_cat"],
            Rg_rel_vs_ca0_pct=100.0 * (r["Rg_rms_nm"] / fs0["Rg_rms_nm"] - 1.0),
            ext_s20_vs_ca0_pct=float(rel[seps_200.index(20)]),
            ext_s30_vs_ca0_pct=float(rel[seps_200.index(30)]),
            ext_s50_vs_ca0_pct=float(rel[seps_200.index(50)]),
        ))

    # Sensitivity summaries (deff=8, lp=30)
    sens_summary = {}
    for grp, pref in [("deff_8nm", "sens_deff8"), ("lp_30nm", "sens_lp30")]:
        r0 = results_by_tag[f"{pref}_Ca00"]
        rows_s = []
        for Ca in [0, 10, 20]:
            r = results_by_tag[f"{pref}_Ca{Ca:02d}"]
            rel = 100.0 * (np.array(r["mean_R_nm"]) / np.array(r0["mean_R_nm"]) - 1.0)
            rows_s.append(dict(
                Ca=Ca, sigma_cat=r["sigma_cat"],
                Rg_rel_vs_ca0_pct=100.0 * (r["Rg_rms_nm"] / r0["Rg_rms_nm"] - 1.0),
                ext_s20_vs_ca0_pct=float(rel[idx_s[20]]),
                ext_s30_vs_ca0_pct=float(rel[idx_s[30]]),
            ))
        sens_summary[grp] = rows_s

    # Topo IV decatenation profiles mapped from s=30 (600 nm = 12 lp) interior scaling
    mc_sig = np.array([m["sigma_cat"] for m in main_summary])
    mc_ext_s30 = np.array([m["ext_s30_vs_ca0_pct"] for m in main_summary])
    mc_ext_rg = np.array([m["Rg_rel_vs_ca0_pct"] for m in main_summary])
    topoiv_s30 = topoiv_decatenation_profiles(mc_sig, mc_ext_s30)
    topoiv_rg = topoiv_decatenation_profiles(mc_sig, mc_ext_rg)

    out = dict(
        meta=dict(
            date="2026-12-06",
            script="run_L1_precatenanes.py",
            elapsed_total_s=time.perf_counter() - t_start,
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
        local_only_control=local_ctrl_summary,
        finite_size_N200=fs_summary,
        sensitivity=sens_summary,
        topoiv_decatenation_s30=topoiv_s30,
        topoiv_decatenation_Rg=topoiv_rg,
    )
    out_path = OUT / "phase24_L1_precatenanes.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print("\n=== L1 SUMMARY: 3D Precatenane Single-Sister Extension vs Ca (N=120, lp=50nm, deff=5nm) ===")
    print(f"Invariants: max_lk_drift={max_lk_drift:.2e}, max_bond_err={max_bond_err:.2e} nm, min_ev_margin={min_ev_margin:+.3f} nm")
    print(f"{'Ca':>3s} {'sig_cat':>8s} {'Rg_rel%':>8s} {'s10(4lp)%':>10s} {'s20(8lp)%':>10s} {'s30(12lp)%':>11s} {'t/l_diff':>9s} {'inter_nm':>9s} {'2lp_th%':>8s} {'geom_th%':>9s}")
    for m in main_summary:
        ab = m["analytic_braid"]
        print(f"{m['Ca']:3d} {m['sigma_cat']:8.4f} {m['Rg_rel_vs_ca0_pct']:+8.2f} {m['ext_s10_vs_ca0_pct']:+10.2f} {m['ext_s20_vs_ca0_pct']:+10.2f} {m['ext_s30_vs_ca0_pct']:+11.2f} {m['ext_s20_tight_loose_halfdiff_pp']:9.2f} {m['inter_sister_nm']:9.1f} {ab['ideal_bundle_2lp_ext_pct']:+8.2f} {ab['pure_geom_ext_pct']:+9.2f}")
    print("\nLocal-only (100% swept-triangle) control:", local_ctrl_summary)
    print("Finite-size N=200 (11.8 kb):", fs_summary)
    print("Sensitivity:", sens_summary)
    print(f"Wrote {out_path} in {out['meta']['elapsed_total_s']:.1f} s")


if __name__ == "__main__":
    main()
