"""Independent first-principles verification of all 28/30 finished TM4b spread-aware Procida runs.

Reads strictly read-only from:
  - analysis/review_teammate_supercoiling_20261205/tm4b/results/tm4b_readout/infS_*.json
  - analysis/review_teammate_supercoiling_20261205/tm4b/results/tm4b_compare.json
  - analysis/review_teammate_supercoiling_20261205/tm4/results/tm4_compare.json

Writes strictly to our own Round 10/11 directory:
  - analysis/phase23_teammate_audit_and_fork_profiles_20261206/results/tm4b_28_independent_verification.json
"""
from __future__ import annotations

import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TM4B_DIR = ROOT / "analysis/review_teammate_supercoiling_20261205/tm4b"
READOUT_DIR = TM4B_DIR / "results/tm4b_readout"
COMPARE_JSON = TM4B_DIR / "results/tm4b_compare.json"
TM4_JSON = ROOT / "analysis/review_teammate_supercoiling_20261205/tm4/results/tm4_compare.json"
OUT_JSON = HERE / "results/tm4b_28_independent_verification.json"

WINDOWS = ("bands_fork_registered", "bands_fork_registered_previous_window")
TARGETS = ("NOMECH", "N1", "SCLN", "SCLNPLATGLOB", "REAL")
TIMES = (30, 45)
BANDS = ("near", "behind")
ALL_BANDS = ("near", "far", "behind")
ARMS = ("right", "left")
KEYS = [(t, c, a) for t in TIMES for c in BANDS for a in ARMS]
HALF_TRUTH = {"near": -2.2, "behind": 4.2}
TRUTH_ZERO = 0.5
MATCH_TOL = 3.0


def _stats(vals: list[float]) -> tuple[float, float, float]:
    n = len(vals)
    mean = sum(vals) / n
    if n <= 1:
        return mean, float("nan"), float("nan")
    var = sum((v - mean) ** 2 for v in vals) / (n - 1)
    sd = math.sqrt(var)
    return mean, sd / math.sqrt(n), sd


def _abs_diff(a: float, b: float) -> float:
    if math.isnan(a) and math.isnan(b):
        return 0.0
    if math.isnan(a) or math.isnan(b):
        return float("inf")
    return abs(a - b)


def verify_tm4b_28() -> dict:
    stored = json.loads(COMPARE_JSON.read_text(encoding="utf-8"))
    tm4_truth = json.loads(TM4_JSON.read_text(encoding="utf-8"))["truth"]

    finished_runs: dict[str, dict[int, list[dict]]] = {}
    run_info: dict[str, dict] = {}
    skipped_runs: dict[str, dict] = {}

    raw_files = sorted(READOUT_DIR.glob("infS_*.json"))
    for fp in raw_files:
        stem = fp.stem  # infS_<TARGET>_<t>__s<k>
        base, rep = stem.split("__")
        _, target, t_str = base.split("_")
        t_int = int(t_str)
        raw = json.loads(fp.read_text(encoding="utf-8"))
        entries = [v for v in raw.values() if isinstance(v, dict) and WINDOWS[0] in v]
        assert len(entries) == 1, f"{fp.name}: expected 1 entry, got {len(entries)}"
        ent = entries[0]
        rounds = int(ent["rounds"])
        if rounds != 120:
            skipped_runs[stem] = dict(target=target, time_min=t_int, rep=rep, rounds=rounds)
            continue

        contrasts_run = {}
        for c in BANDS:
            for a in ARMS:
                w_vals = [
                    float(ent[w][f"40|{c}|{a}"]["mean_pp"]) - float(ent[w][f"40|far|{a}"]["mean_pp"])
                    for w in WINDOWS
                ]
                contrasts_run[(c, a)] = 0.5 * (w_vals[0] + w_vals[1])

        levels_run = {}
        for b in ALL_BANDS:
            for a in ARMS:
                levels_run[(b, a)] = 0.5 * (
                    float(ent[WINDOWS[0]][f"40|{b}|{a}"]["mean_pp"])
                    + float(ent[WINDOWS[1]][f"40|{b}|{a}"]["mean_pp"])
                )

        fit_last40 = sum(float(x["fit_near"]) for x in ent["convergence"][-40:]) / 40.0
        run_info[stem] = dict(rounds=rounds, fit_near_last40=fit_last40)
        finished_runs.setdefault(target, {}).setdefault(t_int, []).append(
            dict(rep=rep, contrasts=contrasts_run, levels=levels_run)
        )

    # 1. Parity on run metadata & fit_near_last40
    assert set(run_info.keys()) == set(stored["runs"].keys()), "Finished run key mismatch"
    max_err_fit_near = max(
        _abs_diff(run_info[k]["fit_near_last40"], stored["runs"][k]["fit_near_last40"])
        for k in run_info
    )

    n_replicates = {g: {str(t): len(finished_runs[g][t]) for t in TIMES} for g in TARGETS}
    assert n_replicates == stored["n_replicates"], "Replicate count mismatch"

    # 2. Contrasts (per target, time, band, arm)
    recomp_contrasts = {}
    max_err_contrasts = 0.0
    for g in TARGETS:
        recomp_contrasts[g] = {}
        for t, c, a in KEYS:
            k = f"{t}|{c}|{a}"
            m, se, sd = _stats([r["contrasts"][(c, a)] for r in finished_runs[g][t]])
            recomp_contrasts[g][k] = dict(mean=m, se=se, sd=sd)
            st = stored["contrasts"][g][k]
            max_err_contrasts = max(
                max_err_contrasts,
                _abs_diff(m, st["mean"]),
                _abs_diff(se, st["se"]),
                _abs_diff(sd, st["sd"]),
            )

    # 3. Levels (near, far, behind)
    recomp_levels = {}
    max_err_levels = 0.0
    for g in TARGETS:
        recomp_levels[g] = {}
        for t in TIMES:
            recomp_levels[g][str(t)] = {}
            for a in ARMS:
                for b in ALL_BANDS:
                    k = f"{b}|{a}"
                    val = sum(r["levels"][(b, a)] for r in finished_runs[g][t]) / len(finished_runs[g][t])
                    recomp_levels[g][str(t)][k] = val
                    max_err_levels = max(max_err_levels, _abs_diff(val, stored["levels"][g][str(t)][k]))

    # 4. Arm-averaged contrasts (average R & L within each replicate first)
    recomp_arm_avg = {}
    max_err_arm_avg = 0.0
    for g in TARGETS:
        recomp_arm_avg[g] = {}
        for t in TIMES:
            for c in BANDS:
                k = f"{t}|{c}"
                m, se, sd = _stats(
                    [0.5 * (r["contrasts"][(c, "right")] + r["contrasts"][(c, "left")]) for r in finished_runs[g][t]]
                )
                recomp_arm_avg[g][k] = dict(mean=m, se=se, sd=sd)
                st = stored["arm_avg"][g][k]
                max_err_arm_avg = max(
                    max_err_arm_avg,
                    _abs_diff(m, st["mean"]),
                    _abs_diff(se, st["se"]),
                    _abs_diff(sd, st["sd"]),
                )

    # 5. Effects (target - NOMECH) per arm and arm-averaged
    recomp_effect = {}
    recomp_effect_arm_avg = {}
    max_err_effect = 0.0
    max_err_effect_arm = 0.0
    for g in ("N1", "SCLN", "SCLNPLATGLOB"):
        recomp_effect[g] = {}
        recomp_effect_arm_avg[g] = {}
        tr = tm4_truth[f"infM_TM4{g}"]
        for t, c, a in KEYS:
            k = f"{t}|{c}|{a}"
            x = recomp_contrasts[g][k]
            r0 = recomp_contrasts["NOMECH"][k]
            dm = x["mean"] - r0["mean"]
            dse = math.hypot(x["se"], r0["se"])
            recomp_effect[g][k] = dict(mean=dm, se=dse)
            st = stored["effect"][g][k]
            max_err_effect = max(max_err_effect, _abs_diff(dm, st["mean"]), _abs_diff(dse, st["se"]))
        for t in TIMES:
            for c in BANDS:
                k = f"{t}|{c}"
                x = recomp_arm_avg[g][k]
                r0 = recomp_arm_avg["NOMECH"][k]
                tv = 0.5 * (float(tr[str(t)][f"own|{c}|right"]) + float(tr[str(t)][f"own|{c}|left"]))
                dm = x["mean"] - r0["mean"]
                dse = math.hypot(x["se"], r0["se"])
                z = dm / dse if dse > 0 else float("nan")
                recomp_effect_arm_avg[g][k] = dict(mean=dm, se=dse, truth=tv, z=z)
                st = stored["effect_arm_avg"][g][k]
                max_err_effect_arm = max(
                    max_err_effect_arm,
                    _abs_diff(dm, st["mean"]),
                    _abs_diff(dse, st["se"]),
                    _abs_diff(tv, st["truth"]),
                    _abs_diff(z, st["z"]),
                )

    # 6. Explicit REAL minus NOMECH (with SE in quadrature where n>1)
    real_minus_nomech = {}
    for t, c, a in KEYS:
        k = f"{t}|{c}|{a}"
        xr = recomp_contrasts["REAL"][k]
        xn = recomp_contrasts["NOMECH"][k]
        real_minus_nomech[k] = dict(
            mean=xr["mean"] - xn["mean"],
            se=math.hypot(xr["se"], xn["se"]) if not math.isnan(xr["se"]) else float("nan"),
            real_mean=xr["mean"],
            real_se=xr["se"],
            nomech_mean=xn["mean"],
            nomech_se=xn["se"],
            n_real=n_replicates["REAL"][str(t)],
            n_nomech=n_replicates["NOMECH"][str(t)],
        )

    real_minus_nomech_arm_avg = {}
    for t in TIMES:
        for c in BANDS:
            k = f"{t}|{c}"
            xr = recomp_arm_avg["REAL"][k]
            xn = recomp_arm_avg["NOMECH"][k]
            real_minus_nomech_arm_avg[k] = dict(
                mean=xr["mean"] - xn["mean"],
                se=math.hypot(xr["se"], xn["se"]) if not math.isnan(xr["se"]) else float("nan"),
                real_mean=xr["mean"],
                nomech_mean=xn["mean"],
                n_real=n_replicates["REAL"][str(t)],
            )

    # 7. Decision rules (power on N1, detection on SCLN/SCLNPLATGLOB, match vs REAL)
    power_ok = {}
    for t in TIMES:
        for c in BANDS:
            k = f"{t}|{c}"
            x = recomp_effect_arm_avg["N1"][k]
            sgn = -1.0 if c == "near" else 1.0
            power_ok[k] = bool(sgn * x["mean"] > 0 and abs(x["mean"]) >= 2.0 * x["se"] and sgn * x["mean"] >= abs(HALF_TRUTH[c]))
    power_n_pass = sum(1 for v in power_ok.values() if v)
    assert power_ok == stored["verdict"]["power"]["per_contrast"], "N1 power rule mismatch"
    assert power_n_pass == 0 and (not stored["verdict"]["power"]["recovered"]), "Expected N1 0/4"

    det_parity = {}
    for g in ("SCLN", "SCLNPLATGLOB"):
        ok = {}
        for k, x in recomp_effect_arm_avg[g].items():
            if abs(x["truth"]) < TRUTH_ZERO:
                continue
            ok[k] = bool(np.sign(x["mean"]) == np.sign(x["truth"]) and abs(x["mean"]) >= 2.0 * x["se"])
        assert ok == stored["verdict"][f"detection_{g}"]["per_contrast"], f"Detection mismatch for {g}"
        det_parity[g] = ok

    max_err_match = 0.0
    for g in ("NOMECH", "N1", "SCLN", "SCLNPLATGLOB"):
        diffs = [recomp_contrasts[g][f"{t}|{c}|{a}"]["mean"] - recomp_contrasts["REAL"][f"{t}|{c}|{a}"]["mean"] for t, c, a in KEYS]
        st = stored["verdict"][f"match_{g}"]
        for d1, d2 in zip(diffs, st["diff_pp"]):
            max_err_match = max(max_err_match, _abs_diff(d1, d2))
        max_abs = max(abs(x) for x in diffs)
        rms = math.sqrt(sum(x * x for x in diffs) / len(diffs))
        n_within = sum(1 for x in diffs if abs(x) <= MATCH_TOL)
        max_err_match = max(max_err_match, _abs_diff(max_abs, st["max_abs"]), _abs_diff(rms, st["rms"]))
        assert n_within == st["n_within"], f"n_within mismatch for {g}"
        assert (n_within == 8) == st["reproduces"], f"reproduces mismatch for {g}"

    # 8. Noise metrics (median & max SD across 15*2? Wait: 5 targets * 8 contrasts, NaN ignored -> 36 non-NaN SDs across 9 groups of 3!)
    all_sds = [recomp_contrasts[g][k]["sd"] for g in TARGETS for k in recomp_contrasts[g]]
    non_nan_sds = [s for s in all_sds if not math.isnan(s)]
    med_sd = float(np.nanmedian(all_sds))
    max_sd = float(np.nanmax(all_sds))
    err_noise_med = _abs_diff(med_sd, stored["noise"]["median_sd_pp"])
    err_noise_max = _abs_diff(max_sd, stored["noise"]["max_sd_pp"])

    overall_max_residual = max(
        max_err_fit_near,
        max_err_contrasts,
        max_err_levels,
        max_err_arm_avg,
        max_err_effect,
        max_err_effect_arm,
        max_err_match,
        err_noise_med,
        err_noise_max,
    )

    result = dict(
        n_raw_files_found=len(raw_files),
        n_finished_120_rounds=len(run_info),
        n_skipped_unfinished=len(skipped_runs),
        skipped_runs=skipped_runs,
        n_replicates=n_replicates,
        parity_max_abs_residuals=dict(
            fit_near_last40=max_err_fit_near,
            contrasts_40_entries=max_err_contrasts,
            levels_60_entries=max_err_levels,
            arm_avg_20_entries=max_err_arm_avg,
            effect_24_entries=max_err_effect,
            effect_arm_avg_12_entries=max_err_effect_arm,
            match_verdicts_4_targets=max_err_match,
            noise_median_sd=err_noise_med,
            noise_max_sd=err_noise_max,
            overall_max_abs_residual=overall_max_residual,
        ),
        power_n1_verdict=dict(per_contrast=power_ok, n_pass=power_n_pass, total=4, recovered=False),
        detection_verdicts=det_parity,
        noise_summary=dict(
            n_non_nan_contrast_groups=len(non_nan_sds),
            median_sd_pp=med_sd,
            max_sd_pp=max_sd,
        ),
        contrasts=recomp_contrasts,
        arm_avg=recomp_arm_avg,
        effect_arm_avg=recomp_effect_arm_avg,
        real_minus_nomech=real_minus_nomech,
        real_minus_nomech_arm_avg=real_minus_nomech_arm_avg,
        nomech_minus_real_pp={
            f"{t}|{c}|{a}": recomp_contrasts["NOMECH"][f"{t}|{c}|{a}"]["mean"] - recomp_contrasts["REAL"][f"{t}|{c}|{a}"]["mean"]
            for t, c, a in KEYS
        },
    )
    return result


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    res = verify_tm4b_28()
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(res, indent=2), encoding="utf-8")

    pr = res["parity_max_abs_residuals"]
    print(f"Raw files: {res['n_raw_files_found']} | Finished (120 rounds): {res['n_finished_120_rounds']} | Skipped: {res['n_skipped_unfinished']}")
    for k, v in res["skipped_runs"].items():
        print(f"  Skipped {k}: {v['rounds']} rounds")
    print(f"Replicates: {res['n_replicates']}")
    print("Max abs parity residuals vs tm4b_compare.json:")
    for k, v in pr.items():
        print(f"  {k:28s}: {v:.3e}")
    print(f"N1 positive control power: {res['power_n1_verdict']['n_pass']}/4 ({res['power_n1_verdict']['per_contrast']})")
    print(f"Run-to-run SD (n={res['noise_summary']['n_non_nan_contrast_groups']} groups): median={res['noise_summary']['median_sd_pp']:.4f} pp, max={res['noise_summary']['max_sd_pp']:.4f} pp")
    print("\nREAL minus NOMECH (spread-aware, 40 kb, pp):")
    for k, v in res["real_minus_nomech"].items():
        se_str = f"± {v['se']:.2f}" if not math.isnan(v["se"]) else "(n=1)"
        print(f"  {k:16s}: {v['mean']:+6.2f} {se_str:8s}  [REAL={v['real_mean']:+6.2f}, NOMECH={v['nomech_mean']:+6.2f}]")
    print("\nNOMECH minus REAL (spread-aware, 40 kb, pp; matches match_NOMECH.diff_pp):")
    for k, v in res["nomech_minus_real_pp"].items():
        print(f"  {k:16s}: {v:+6.2f}")
    print(f"\nWrote {OUT_JSON}")


if __name__ == "__main__":
    main()
