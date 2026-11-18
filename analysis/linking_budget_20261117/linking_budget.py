"""Linking-number argument versus Harju's inferred 40-kb local-extension profiles.

17 November 2026. Reads retained inferred-model means only (no Hi-C, no MaxEnt
refit, no simulation). Everything below is closed-form algebra applied to those
means; see docs/LINKING_NUMBER_ARGUMENT_20261117.md for the argument.

Run:  python analysis/linking_budget_20261117/linking_budget.py
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
from collections import defaultdict

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
AHEAD = ROOT / "analysis/chromosome_profile_audit/inputs/fork_profiles.csv"
PROFILES = ROOT / "Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv"
AHEAD100 = ROOT / "Reproduction/Figure4/results/20261109/ahead_100kb_raw.csv"
TABLE_S2 = ROOT / "Reproduction/Figure4/results/20261109/table_s2_raw.csv"

BP_PER_TURN = 10.5
KBT = 4.1  # pN nm, ~25-30 C
OMEGA0 = 2 * math.pi / (BP_PER_TURN * 0.34)  # rad/nm


def load_ahead():
    rows = list(csv.DictReader(open(AHEAD)))
    out = {}
    for r in rows:
        d = {int(k[1:]): float(v) for k, v in r.items() if k.startswith("d")}
        out[(int(r["time_min"]), r["arm"])] = (int(r["right_fork_bin"]), d)
    return out


def load_profiles():
    E = defaultdict(dict)
    for r in csv.DictReader(open(PROFILES)):
        E[(int(float(r["time_min"])), int(r["copy"]))][int(r["bin_one_based"])] = float(r["relative_extension"])
    return E


def band_mean(d, lo, hi, offset=0):
    """Mean of registered-distance centres in [lo+offset, hi+offset] (10-kb grid)."""
    keys = [k for k in d if lo + offset <= k <= hi + offset]
    return float(np.mean([d[k] for k in keys]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", default=str(pathlib.Path(__file__).parent / "results" / "summary.json"))
    args = ap.parse_args()

    ahead = load_ahead()
    E = load_profiles()

    # ---- fork trajectory (right-arm fork bin * 10 kb), linear fit 30-75 min
    times = [10, 30, 45, 60, 75]
    xf = np.array([10.0 * ahead[(t, "right")][0] for t in times])
    v, b = np.polyfit(np.array(times[1:], float), xf[1:], 1)
    t_init = -b / v

    # ---- ahead: near (30-100 kb) and far (200-300 kb) bands, offsets -20..+20
    ahead_tab = []
    for t in (10, 30, 45, 60):
        for arm in ("right", "left"):
            d = ahead[(t, arm)][1]
            row = {"time_min": t, "arm": arm}
            for o in (-20, -10, 0, 10, 20):
                near, far = band_mean(d, 30, 100, o), band_mean(d, 200, 300, o)
                row[f"near_off{o:+d}"] = near
                row[f"contrast_pp_off{o:+d}"] = 100 * (near - far)
            row["max_near_bin_0_100"] = max(d[k] for k in d if 20 <= k <= 100)
            ahead_tab.append(row)

    # ---- behind: copy-averaged extension 40-100 kb behind fork ("newborn", age ~1.5-3.6 min)
    def behind_mean(t, arm, lo, hi):
        fb = ahead[(t, "right")][0]
        fbin = fb if arm == "right" else 406 - fb
        sgn = -1 if arm == "right" else 1
        vals = []
        for dist in range(lo, hi + 1, 10):
            bb = fbin + sgn * dist // 10
            if 1 <= bb <= 405:
                vals.append(0.5 * (E[(t, 1)][bb] + E[(t, 2)][bb]))
        return float(np.mean(vals))

    behind_tab = [
        {"time_min": t, "arm": arm,
         "newborn_40_100kb": behind_mean(t, arm, 40, 100),
         "older_200_300kb": behind_mean(t, arm, 200, 300)}
        for t in (30, 45, 60, 75) for arm in ("right", "left")
    ]

    a100 = {int(float(r["time_min"])): (float(r["right_mean"]), float(r["left_mean"]))
            for r in csv.DictReader(open(AHEAD100))}
    tau = [float(r["paper_tau_min"]) for r in csv.DictReader(open(TABLE_S2))]

    # ---- V-model algebra (compaction even in sigma about the relaxed state)
    Eb = float(np.mean([r["newborn_40_100kb"] for r in behind_tab if r["time_min"] == 30]))
    c0 = Eb / (1 + Eb)  # g(sigma0) = 1 - c0 ; newborn relaxed => E_b = c0/(1-c0)
    early_max = max(r["max_near_bin_0_100"] for r in ahead_tab if r["time_min"] == 10)
    plateau = {
        "fig4d_strict_gt10": -0.05384446899741187,
        **{f"near_t{t}": float(np.mean([r["near_off+0"] for r in ahead_tab if r["time_min"] == t])) for t in (30, 45, 60)},
        **{f"contrast_t{t}": float(np.mean([r["contrast_pp_off+0"] for r in ahead_tab if r["time_min"] == t])) / 100 for t in (30, 45, 60)},
    }
    ratio_lin = {k: 1 + abs(e) * (1 - c0) / c0 for k, e in plateau.items()}
    ratio_quad = {k: math.sqrt(1 + abs(e) * (1 - c0) / c0) for k, e in plateau.items()}

    # ---- retention fraction needed for the sign crossing between 10 and 30 min
    turns_per_min = 1000 * v / BP_PER_TURN
    alpha = []
    for s0 in (0.02, 0.03, 0.04, 0.06):
        for ell in (50, 100, 200):
            for tc in (10, 20, 30):
                alpha.append({"abs_sigma0": s0, "domain_kb": ell, "crossing_time_min": tc,
                              "alpha_retained": 2 * s0 * ell / (v * (tc - t_init))})

    # ---- torque at the inferred set-point sigma* = r*|sigma0|
    torque = []
    for s0 in (0.03, 0.04, 0.05):
        for P in (12.0, 24.0):
            for key in ("fig4d_strict_gt10", "near_t45"):
                s_star = ratio_lin[key] * s0
                torque.append({"abs_sigma0": s0, "P_nm": P, "plateau": key, "sigma_star": s_star,
                               "torque_pN_nm_plectonemic": KBT * P * OMEGA0 * s_star,
                               "torque_pN_nm_pure_twist_C95": KBT * 95.0 * OMEGA0 * s_star})

    summary = {
        "source_level": "retained inferred-model means; no biological CI",
        "fork_speed_kb_per_min": v, "initiation_time_min": t_init,
        "unwinding_turns_per_s_per_fork": turns_per_min / 60,
        "ahead_bands": ahead_tab, "ahead_100kb_means": a100,
        "behind_bands": behind_tab, "table_s2_tau_min_range": [min(tau), max(tau)],
        "V_model": {
            "newborn_behind_extension_t30": Eb, "c0": c0,
            "bound_early_ahead_extension": c0 / (1 - c0),
            "observed_max_near_bin_t10": early_max,
            "bound_satisfied": early_max <= c0 / (1 - c0),
            "plateau_values": plateau,
            "sigma_star_over_abs_sigma0_linear": ratio_lin,
            "sigma_star_over_abs_sigma0_quadratic": ratio_quad,
        },
        "retention_alpha_grid": alpha,
        "torque_grid": torque,
    }
    out = pathlib.Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, indent=1))

    # ---- console report
    print(f"fork speed {v:.2f} kb/min, initiation {t_init:.2f} min, {turns_per_min/60:.1f} turns/s per fork")
    print("\nAHEAD near(30-100) / contrast near-far (pp) at offsets -20..+20 kb")
    for r in ahead_tab:
        cs = " ".join(f"{r[f'contrast_pp_off{o:+d}']:+5.1f}" for o in (-20, -10, 0, 10, 20))
        print(f"  {r['time_min']:>2} {r['arm']:<5} near {100*r['near_off+0']:+5.1f}%  contrasts {cs}")
    print("\nBEHIND copy-averaged: newborn 40-100 kb / older 200-300 kb")
    for r in behind_tab:
        print(f"  {r['time_min']:>2} {r['arm']:<5} {100*r['newborn_40_100kb']:+5.1f}%  {100*r['older_200_300kb']:+5.1f}%")
    print(f"\nV-model: E_b(newborn,30 min)={100*Eb:.2f}%  c0={c0:.4f}  bound on early ahead ext={100*c0/(1-c0):.2f}%"
          f"  observed max near bin at 10 min={100*early_max:.2f}%")
    for k in plateau:
        print(f"  {k:<20} E={100*plateau[k]:+.2f}%  sigma*/|sigma0| linear {ratio_lin[k]:.2f}  quadratic {ratio_quad[k]:.2f}")
    print("\nretained fraction alpha (|sigma0|=0.04):")
    for a in alpha:
        if a["abs_sigma0"] == 0.04:
            print(f"  domain {a['domain_kb']:>3} kb crossing {a['crossing_time_min']} min -> alpha {a['alpha_retained']:.4f}")
    print("\ntorque at sigma* (pN nm):")
    for q in torque:
        print(f"  |s0|={q['abs_sigma0']} P={q['P_nm']:>4} {q['plateau']:<18} s*={q['sigma_star']:.3f}"
              f"  plectonemic {q['torque_pN_nm_plectonemic']:5.1f}  pure-twist {q['torque_pN_nm_pure_twist_C95']:5.1f}")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
