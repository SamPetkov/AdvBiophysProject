"""Independent verification suite for Phase 24 Track B (`phase24_L1_trackB_audit.json`).

Recomputes every aggregate metric, invariant, equilibration check, confinement shift,
and ParABS single-sister tension-transfer ratio directly from the 27 raw C++ Monte Carlo
outputs in `results/l1_trackB_raw/`.
"""
from __future__ import annotations

import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results"
RAW = OUT / "l1_trackB_raw"
SUMMARY_PATH = OUT / "phase24_L1_trackB_audit.json"


def _avg_sisters(d: dict, idx: int) -> float:
    return 0.5 * (float(d["mean_R1_nm"][idx]) + float(d["mean_R2_nm"][idx]))


def test_trackB_raw_parity_and_invariants() -> None:
    summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    raw_files = sorted(RAW.glob("*.json"))
    assert len(raw_files) == 27, f"Expected 27 raw files, got {len(raw_files)}"
    assert summary["meta"]["n_jobs"] == 27

    raw = {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in raw_files}

    # 1. Exact physical & topological invariants across all 27 runs
    max_lk = max(float(r["lk_drift"]) for r in raw.values())
    max_bond = max(float(r["max_bond_err_nm"]) for r in raw.values())
    min_ev = min(float(r["dmin_final_nm"]) - 5.0 for r in raw.values())
    conf_runs = [r for r in raw.values() if float(r["R_conf_nm"]) > 0.0]
    assert len(conf_runs) == 15, f"Expected 15 confined runs (6 conf + 9 pull), got {len(conf_runs)}"
    max_wall_viol = max(float(r["max_rxy_nm"]) - (float(r["R_conf_nm"]) - 2.5) for r in conf_runs)

    inv = summary["meta"]["invariants"]
    assert math.isclose(inv["max_lk_drift"], max_lk, rel_tol=1e-12, abs_tol=1e-15)
    assert math.isclose(inv["max_bond_err_nm"], max_bond, rel_tol=1e-12, abs_tol=1e-15)
    assert math.isclose(inv["min_ev_margin_nm"], min_ev, rel_tol=1e-12, abs_tol=1e-15)
    assert math.isclose(inv["max_wall_violation_nm"], max_wall_viol, rel_tol=1e-12, abs_tol=1e-15)

    assert max_lk < 1e-11, f"Lk drift too large: {max_lk}"
    assert max_bond < 1e-8, f"Bond length error too large: {max_bond}"
    assert min_ev > 0.0, f"Excluded volume violation: min_ev={min_ev}"
    assert max_wall_viol < 0.0, f"Cylindrical wall violation: {max_wall_viol}"
    for tag, r in raw.items():
        assert abs(float(r["lk_final"]) - float(r["Ca"])) < 1e-11, f"Lk mismatch in {tag}"

    seps = raw["eq2_Ca00_tight"]["seps_seg"]
    i20 = seps.index(20)
    i30 = seps.index(30)

    # 2. Unconfined 140k-sweep tight == loose equilibration closure (6/6)
    free_ca0_s20 = 0.5 * (_avg_sisters(raw["eq2_Ca00_tight"], i20) + _avg_sisters(raw["eq2_Ca00_loose"], i20))
    free_ca0_s30 = 0.5 * (_avg_sisters(raw["eq2_Ca00_tight"], i30) + _avg_sisters(raw["eq2_Ca00_loose"], i30))
    assert len(summary["equil_free_N120"]) == 6
    for row in summary["equil_free_N120"]:
        Ca = row["Ca"]
        rt = raw[f"eq2_Ca{Ca:02d}_tight"]
        rl = raw[f"eq2_Ca{Ca:02d}_loose"]
        t20, l20 = _avg_sisters(rt, i20), _avg_sisters(rl, i20)
        t30, l30 = _avg_sisters(rt, i30), _avg_sisters(rl, i30)
        assert math.isclose(row["s20_tight_pct"], 100.0 * (t20 / free_ca0_s20 - 1.0), abs_tol=1e-9)
        assert math.isclose(row["s20_loose_pct"], 100.0 * (l20 / free_ca0_s20 - 1.0), abs_tol=1e-9)
        assert math.isclose(row["s20_mean_pct"], 100.0 * (0.5 * (t20 + l20) / free_ca0_s20 - 1.0), abs_tol=1e-9)
        assert math.isclose(row["s30_mean_pct"], 100.0 * (0.5 * (t30 + l30) / free_ca0_s30 - 1.0), abs_tol=1e-9)
        assert row["equil_converged"] is True, f"Ca={Ca} failed equilibration"
        assert row["s20_halfdiff_pp"] < 4.0, f"Ca={Ca} half-diff too large: {row['s20_halfdiff_pp']}"
        if Ca > 0:
            assert row["s20_mean_pct"] < -10.0, f"Expected compaction at Ca={Ca}, got {row['s20_mean_pct']}"

    # 3. Confined D = 630 nm cylinder (R_conf = 315 nm)
    c0_s20 = 0.5 * (_avg_sisters(raw["conf630_Ca00_tight"], i20) + _avg_sisters(raw["conf630_Ca00_loose"], i20))
    c0_s30 = 0.5 * (_avg_sisters(raw["conf630_Ca00_tight"], i30) + _avg_sisters(raw["conf630_Ca00_loose"], i30))
    assert len(summary["confined_D630_N120"]) == 3
    for row in summary["confined_D630_N120"]:
        Ca = row["Ca"]
        rt = raw[f"conf630_Ca{Ca:02d}_tight"]
        rl = raw[f"conf630_Ca{Ca:02d}_loose"]
        t20, l20 = _avg_sisters(rt, i20), _avg_sisters(rl, i20)
        t30, l30 = _avg_sisters(rt, i30), _avg_sisters(rl, i30)
        assert math.isclose(row["s20_mean_pct"], 100.0 * (0.5 * (t20 + l20) / c0_s20 - 1.0), abs_tol=1e-9)
        assert math.isclose(row["s30_mean_pct"], 100.0 * (0.5 * (t30 + l30) / c0_s30 - 1.0), abs_tol=1e-9)
        if Ca > 0:
            assert row["s20_mean_pct"] < -10.0, f"Expected confined compaction at Ca={Ca}"

    # 4. ParABS single-sister pulling on Sister 2 inside D = 630 nm cylinder
    assert len(summary["pull_sister2_D630_N120"]) == 9
    for row in summary["pull_sister2_D630_N120"]:
        F = row["F_pN"]
        Ca = row["Ca"]
        flab = f"F{int(round(F * 100)):03d}"
        r = raw[f"pull_{flab}_Ca{Ca:02d}"]
        r1 = 100.0 * (float(r["mean_R1_nm"][i20]) / c0_s20 - 1.0)
        r2 = 100.0 * (float(r["mean_R2_nm"][i20]) / c0_s20 - 1.0)
        assert math.isclose(row["sister1_unpulled_s20_pct"], r1, abs_tol=1e-9)
        assert math.isclose(row["sister2_pulled_s20_pct"], r2, abs_tol=1e-9)
        assert math.isclose(row["asymmetry_s2_minus_s1_s20_pp"], r2 - r1, abs_tol=1e-9)
        assert math.isclose(row["mean_dz1_nm"], float(r["mean_dz1_nm"]), abs_tol=1e-9)
        assert math.isclose(row["mean_dz2_nm"], float(r["mean_dz2_nm"]), abs_tol=1e-9)
        ratio = float(r["mean_dz1_nm"]) / float(r["mean_dz2_nm"])
        assert math.isclose(row["transfer_ratio_dz1_over_dz2"], ratio, abs_tol=1e-9)

    print("ALL TRACK B VERIFICATION TESTS PASSED (27/27 raw JSON parity, 6/6 eq=True, Lk/bond/EV/wall exact).")


if __name__ == "__main__":
    test_trackB_raw_parity_and_invariants()
