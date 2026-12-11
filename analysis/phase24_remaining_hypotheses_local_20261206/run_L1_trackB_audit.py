"""Phase 24 Track B: Audit-Proof 3D Precatenane Closure (140k-sweep tight==loose equilibration
with k_max=40 global crankshafts + D=630 nm Caulobacter cylindrical confinement +
ParABS single-sister pulling tension F=0.02, 0.10, 0.50 pN measuring tension transfer!).

Runs across 18 local CPU cores in parallel (~5-6 min total).
Output: results/phase24_L1_trackB_audit.json
"""
from __future__ import annotations

import concurrent.futures
import json
import pathlib
import subprocess
import time
from typing import Any

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results"
RAW = OUT / "l1_trackB_raw"
RAW.mkdir(parents=True, exist_ok=True)
EXE = HERE / "precatenane_3d_mc_v2.exe"


def run_one(job: dict[str, Any]) -> dict[str, Any]:
    out_file = RAW / f"{job['tag']}.json"
    cmd = [
        str(EXE),
        job["mode"], str(job["N"]), str(job["Ca"]),
        f"{job['a_nm']:.4f}", f"{job['lp_nm']:.4f}", f"{job['deff_nm']:.4f}",
        f"{job['R_conf']:.4f}", f"{job['F_pN']:.6f}", job["pull_mode"],
        str(job["burn"]), str(job["prod"]), str(job["seed"]), job["init_type"], str(out_file),
    ]
    t0 = time.perf_counter()
    subprocess.run(cmd, capture_output=True, text=True, check=True)
    d = json.loads(out_file.read_text(encoding="utf-8"))
    d["tag"] = job["tag"]
    d["group"] = job["group"]
    d["elapsed_s"] = time.perf_counter() - t0
    return d


def main() -> None:
    t0 = time.perf_counter()
    jobs = []

    # 1) Full two-sided tight==loose equilibration closure (k_max=40, 80k burn + 60k prod = 140k sweeps!)
    #    Focus on baseline + every Ca that showed >4 pp spread previously: Ca = 0, 7, 10, 14, 20, 28
    for idx, Ca in enumerate([0, 7, 10, 14, 20, 28]):
        jobs.append(dict(tag=f"eq2_Ca{Ca:02d}_tight", group="equil_free", mode="catenane", N=120, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, R_conf=0.0, F_pN=0.0, pull_mode="none", burn=80000, prod=60000, seed=8000 + 10 * idx + 1, init_type="tight"))
        jobs.append(dict(tag=f"eq2_Ca{Ca:02d}_loose", group="equil_free", mode="catenane", N=120, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, R_conf=0.0, F_pN=0.0, pull_mode="none", burn=80000, prod=60000, seed=8000 + 10 * idx + 2, init_type="loose"))

    # 2) Cylindrical Caulobacter nucleoid confinement (D = 630 nm -> R_conf = 315 nm) at Ca = 0, 10, 20 (tight + loose!)
    for idx, Ca in enumerate([0, 10, 20]):
        jobs.append(dict(tag=f"conf630_Ca{Ca:02d}_tight", group="confined_D630", mode="catenane", N=120, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, R_conf=315.0, F_pN=0.0, pull_mode="none", burn=70000, prod=50000, seed=8200 + 10 * idx + 1, init_type="tight"))
        jobs.append(dict(tag=f"conf630_Ca{Ca:02d}_loose", group="confined_D630", mode="catenane", N=120, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, R_conf=315.0, F_pN=0.0, pull_mode="none", burn=70000, prod=50000, seed=8200 + 10 * idx + 2, init_type="loose"))

    # 3) ParABS single-sister pulling tension on Sister 2 (F = 0.02, 0.10, 0.50 pN) inside D = 630 nm cylinder
    #    at Ca = 0, 10, 20 -> directly tests BOTH sign under tension AND mechanical transfer from Sister 2 -> Sister 1!
    for fi, F in enumerate([0.02, 0.10, 0.50]):
        flab = f"F{int(round(F * 100)):03d}"
        for ci, Ca in enumerate([0, 10, 20]):
            jobs.append(dict(tag=f"pull_{flab}_Ca{Ca:02d}", group="pull_sister2_D630", mode="catenane", N=120, Ca=Ca, a_nm=20.0, lp_nm=50.0, deff_nm=5.0, R_conf=315.0, F_pN=F, pull_mode="sister2", burn=70000, prod=50000, seed=8500 + 30 * fi + ci, init_type="tight"))

    print(f"Launching {len(jobs)} Track B 3D precatenane jobs across 16 local cores...")
    res: dict[str, dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=16) as ex:
        futs = {ex.submit(run_one, j): j["tag"] for j in jobs}
        for fut in concurrent.futures.as_completed(futs):
            r = fut.result()
            res[r["tag"]] = r
            i20 = r["seps_seg"].index(20)
            print(f"  done {r['tag']:22s} ({r['elapsed_s']:5.1f}s) | Lk={r['lk_final']:+6.2f} dr={r['lk_drift']:.1e} R1(s20)={r['mean_R1_nm'][i20]:5.1f} R2(s20)={r['mean_R2_nm'][i20]:5.1f} dz1={r['mean_dz1_nm']:+6.1f} dz2={r['mean_dz2_nm']:+6.1f}", flush=True)

    # Invariants
    max_lk_drift = max(r["lk_drift"] for r in res.values())
    max_bond_err = max(r["max_bond_err_nm"] for r in res.values())
    min_ev_margin = min(r["dmin_final_nm"] - 5.0 for r in res.values())
    max_wall_viol = max((r["max_rxy_nm"] - (r["R_conf_nm"] - 2.5)) for r in res.values() if r["R_conf_nm"] > 0.0)

    seps = res["eq2_Ca00_tight"]["seps_seg"]
    i20, i30 = seps.index(20), seps.index(30)

    # 1. Free equilibration summary
    def avg_both_sisters(r: dict[str, Any], idx: int) -> float:
        return 0.5 * (r["mean_R1_nm"][idx] + r["mean_R2_nm"][idx])

    free_ca0_s20 = 0.5 * (avg_both_sisters(res["eq2_Ca00_tight"], i20) + avg_both_sisters(res["eq2_Ca00_loose"], i20))
    free_ca0_s30 = 0.5 * (avg_both_sisters(res["eq2_Ca00_tight"], i30) + avg_both_sisters(res["eq2_Ca00_loose"], i30))
    free_rows = []
    for Ca in [0, 7, 10, 14, 20, 28]:
        rt, rl = res[f"eq2_Ca{Ca:02d}_tight"], res[f"eq2_Ca{Ca:02d}_loose"]
        t20, l20 = avg_both_sisters(rt, i20), avg_both_sisters(rl, i20)
        t30, l30 = avg_both_sisters(rt, i30), avg_both_sisters(rl, i30)
        free_rows.append(dict(
            Ca=Ca, sigma_cat=rt["sigma_cat"],
            s20_tight_pct=100.0 * (t20 / free_ca0_s20 - 1.0),
            s20_loose_pct=100.0 * (l20 / free_ca0_s20 - 1.0),
            s20_mean_pct=100.0 * (0.5 * (t20 + l20) / free_ca0_s20 - 1.0),
            s20_halfdiff_pp=50.0 * abs(t20 - l20) / free_ca0_s20,
            s30_mean_pct=100.0 * (0.5 * (t30 + l30) / free_ca0_s30 - 1.0),
            equil_converged=bool(100.0 * abs(t20 - l20) / free_ca0_s20 < 8.0),
            q1_tight=rt["q1_s20_nm"], q1_loose=rl["q1_s20_nm"],
        ))

    # 2. Confined D=630 nm summary
    c0_s20 = 0.5 * (avg_both_sisters(res["conf630_Ca00_tight"], i20) + avg_both_sisters(res["conf630_Ca00_loose"], i20))
    c0_s30 = 0.5 * (avg_both_sisters(res["conf630_Ca00_tight"], i30) + avg_both_sisters(res["conf630_Ca00_loose"], i30))
    conf_rows = []
    for Ca in [0, 10, 20]:
        rt, rl = res[f"conf630_Ca{Ca:02d}_tight"], res[f"conf630_Ca{Ca:02d}_loose"]
        t20, l20 = avg_both_sisters(rt, i20), avg_both_sisters(rl, i20)
        t30, l30 = avg_both_sisters(rt, i30), avg_both_sisters(rl, i30)
        conf_rows.append(dict(
            Ca=Ca, sigma_cat=rt["sigma_cat"],
            s20_tight_pct=100.0 * (t20 / c0_s20 - 1.0),
            s20_loose_pct=100.0 * (l20 / c0_s20 - 1.0),
            s20_mean_pct=100.0 * (0.5 * (t20 + l20) / c0_s20 - 1.0),
            s20_halfdiff_pp=50.0 * abs(t20 - l20) / c0_s20,
            s30_mean_pct=100.0 * (0.5 * (t30 + l30) / c0_s30 - 1.0),
            vs_unconfined_Ca0_s20_pct=100.0 * (0.5 * (t20 + l20) / free_ca0_s20 - 1.0),
        ))

    # 3. Single-sister ParABS pulling tension summary (relative to F=0, Ca=0 confined baseline c0_s20!)
    pull_rows = []
    for F in [0.02, 0.10, 0.50]:
        flab = f"F{int(round(F * 100)):03d}"
        for Ca in [0, 10, 20]:
            r = res[f"pull_{flab}_Ca{Ca:02d}"]
            r1_pct = 100.0 * (r["mean_R1_nm"][i20] / c0_s20 - 1.0)
            r2_pct = 100.0 * (r["mean_R2_nm"][i20] / c0_s20 - 1.0)
            r1_s30 = 100.0 * (r["mean_R1_nm"][i30] / c0_s30 - 1.0)
            r2_s30 = 100.0 * (r["mean_R2_nm"][i30] / c0_s30 - 1.0)
            pull_rows.append(dict(
                F_pN=F, Ca=Ca, sigma_cat=r["sigma_cat"],
                sister1_unpulled_s20_pct=r1_pct,
                sister2_pulled_s20_pct=r2_pct,
                asymmetry_s2_minus_s1_s20_pp=r2_pct - r1_pct,
                sister1_unpulled_s30_pct=r1_s30,
                sister2_pulled_s30_pct=r2_s30,
                mean_dz1_nm=r["mean_dz1_nm"],
                mean_dz2_nm=r["mean_dz2_nm"],
                transfer_ratio_dz1_over_dz2=(r["mean_dz1_nm"] / r["mean_dz2_nm"]) if abs(r["mean_dz2_nm"]) > 10.0 else None,
            ))

    out = dict(
        meta=dict(
            date="2026-12-06",
            script="run_L1_trackB_audit.py",
            elapsed_total_s=time.perf_counter() - t0,
            n_jobs=len(jobs),
            invariants=dict(
                max_lk_drift=max_lk_drift,
                max_bond_err_nm=max_bond_err,
                min_ev_margin_nm=min_ev_margin,
                max_wall_violation_nm=max_wall_viol,
            ),
        ),
        equil_free_N120=free_rows,
        confined_D630_N120=conf_rows,
        pull_sister2_D630_N120=pull_rows,
    )
    out_path = OUT / "phase24_L1_trackB_audit.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print("\n=== TRACK B SUMMARY ===")
    print(f"Invariants: max_lk_drift={max_lk_drift:.2e}, max_bond_err={max_bond_err:.2e}, min_ev={min_ev_margin:+.3f}, max_wall_viol={max_wall_viol:+.3f}")
    print("1) Unconfined 140k-sweep tight==loose:")
    for r in free_rows:
        print(f"   Ca={r['Ca']:2d} (sig={r['sigma_cat']:.4f}): s20={r['s20_mean_pct']:+6.2f}% (tight={r['s20_tight_pct']:+6.2f}%, loose={r['s20_loose_pct']:+6.2f}%, eq={r['equil_converged']}) | s30={r['s30_mean_pct']:+6.2f}%")
    print("2) Confined D=630 nm Caulobacter cylinder:")
    for r in conf_rows:
        print(f"   Ca={r['Ca']:2d} (sig={r['sigma_cat']:.4f}): s20={r['s20_mean_pct']:+6.2f}% (tight={r['s20_tight_pct']:+6.2f}%, loose={r['s20_loose_pct']:+6.2f}%) | s30={r['s30_mean_pct']:+6.2f}%")
    print("3) ParABS pull on Sister 2 inside D=630 nm cylinder (vs Ca=0, F=0 confined):")
    for r in pull_rows:
        print(f"   F={r['F_pN']:.2f} pN, Ca={r['Ca']:2d}: S1(unpulled)={r['sister1_unpulled_s20_pct']:+6.2f}%, S2(pulled)={r['sister2_pulled_s20_pct']:+6.2f}% (diff={r['asymmetry_s2_minus_s1_s20_pp']:+5.2f}pp) | dz1={r['mean_dz1_nm']:+6.1f}, dz2={r['mean_dz2_nm']:+6.1f} (ratio={r['transfer_ratio_dz1_over_dz2']})")
    print(f"Wrote {out_path} in {out['meta']['elapsed_total_s']:.1f} s")


if __name__ == "__main__":
    main()
