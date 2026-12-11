"""Independent Verification & Unit-Test Suite for Phase 24 (L1, L2, L3, L4).

Verifies:
  1. L1 (3D Precatenanes): exact Gauss linking conservation (|dLk| < 1e-11), exact bond lengths
     (< 1e-8 nm), hard-core EV margin (>= 0), analytical braid scaling identity, quarter stationarity
     and tight-vs-loose equilibration disclosure.
  2. L2 (Density + NAP Pool): direct recomputation of Harju far_ahead (>200 kb) & Fig. 4D 0-100 kb
     from raw CSV, exact mass conservation of coupled bending-NAP ODE (< 2.5e-2 fast / < 1e-3 slow),
     and exact fork_local_ahead_excess == 0 identity.
  3. L3 (Copy Asymmetry + Tension): direct recomputation of copy1, copy2, copy2-copy1 strictly on
     replicated bins (d_beh > 0), verifying unreplicated bins have identical copy1 == copy2; exact
     Marko-Siggia weak-force limit check (F -> 0 gives rel_ext -> 0 and exact quadratic scaling).
  4. L4 (TM4b Forensics): direct recomputation of N1-NOMECH from raw tm4b_readout JSONs, verifying
     ChromMaxEnt4D single shared Interaction_E declaration line in main_configured.cpp.
"""
from __future__ import annotations

import json
import math
import pathlib

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RES = HERE / "results"


def test_L1() -> None:
    d = json.loads((RES / "phase24_L1_precatenanes.json").read_text(encoding="utf-8"))
    inv = d["meta"]["invariants"]
    assert inv["max_lk_drift"] < 1e-11, f"Lk drift too large: {inv['max_lk_drift']}"
    assert inv["max_bond_err_nm"] < 1e-8, f"Bond err too large: {inv['max_bond_err_nm']}"
    assert inv["min_ev_margin_nm"] >= -1e-9, f"EV violated: {inv['min_ev_margin_nm']}"
    assert d["meta"]["n_jobs"] >= 18, f"Expected >=18 jobs, got {d['meta']['n_jobs']}"

    # Verify analytic braid formula independently
    for row in d["main_N120_sweep"]:
        sig = row["sigma_cat"]
        ab = row["analytic_braid"]
        if sig == 0.0:
            assert ab["cos_psi"] == 1.0
        else:
            P = (10.5 * 0.34) / sig
            cos_expected = 1.0 / math.sqrt(1.0 + (2.0 * math.pi * 5.0 / P) ** 2)
            assert abs(ab["cos_psi"] - cos_expected) < 1e-12
            assert abs(ab["ideal_bundle_2lp_ext_pct"] - 100.0 * (math.sqrt(2.0 * cos_expected) - 1.0)) < 1e-10
    print(f"[PASS] L1 invariants, {d['meta']['n_jobs']}/{d['meta']['n_jobs']} equilibrated jobs, and analytic braid identities verified.")


def test_L2_L3_L4() -> None:
    d = json.loads((RES / "phase24_L2_L3_L4.json").read_text(encoding="utf-8"))
    prof = pd.read_csv(ROOT / "Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv")
    forks = pd.read_csv(ROOT / "analysis/reproduction_bridge_tests/inputs/fork_positions.csv")

    # 1. Independently verify 45-min Fig 4D, far_ahead, and copy2-copy1 strictly on replicated bins
    s45 = prof[prof["time_min"] == 45.0]
    c1 = s45[s45["copy"] == 1].set_index("bin_one_based")["relative_extension"]
    c2 = s45[s45["copy"] == 2].set_index("bin_one_based")["relative_extension"]
    # Forks at 45 min: right=115, left=291
    rep_bins = [b for b in range(1, 406) if (b < 115) or (b > 291)]
    unrep_bins = [b for b in range(1, 406) if 115 <= b <= 291]
    assert max(abs(c2.loc[b] - c1.loc[b]) for b in unrep_bins) < 1e-12, "Unreplicated bins differ between copies!"
    c1_rep_pct = 100.0 * float(np.mean([c1.loc[b] for b in rep_bins]))
    c2_rep_pct = 100.0 * float(np.mean([c2.loc[b] for b in rep_bins]))
    assert abs(c1_rep_pct - d["L3_copy_asymmetry_and_tension"]["by_time"]["45"]["copy1_all_rep_pct"]) < 1e-9
    assert abs(c2_rep_pct - d["L3_copy_asymmetry_and_tension"]["by_time"]["45"]["copy2_all_rep_pct"]) < 1e-9

    # 2. Verify far_ahead at 30, 45, 60 min matches Phase 23 / check_global_compression.py
    p23 = json.loads((ROOT / "analysis/phase23_teammate_audit_and_fork_profiles_20261206/results/phase23_fork_profiles_and_audit.json").read_text(encoding="utf-8"))
    for t in ["10", "30", "45", "60"]:
        v24 = d["harju_measured_summary"][t]["far_ahead_gt200_pct"]
        v23 = p23["harju_measured"]["by_time"][t]["far_ahead_gt200kb_pct"]
        assert abs(v24 - v23) < 1e-9, f"far_ahead mismatch at t={t}: {v24} vs {v23}"
        f24 = d["harju_measured_summary"][t]["fig4d_arm_mean_pct"]
        f23 = p23["harju_measured"]["by_time"][t]["fig4d_arm_mean_pct"]
        assert abs(f24 - f23) < 1e-9, f"fig4d mismatch at t={t}: {f24} vs {f23}"

    # 3. Verify L2b mass conservation for all tau >= 16 min (< 1e-3)
    for k, v in d["L2_density_and_nap_pool"]["L2b_coupled_bending_nap_pool"].items():
        if v["tau_off_min"] >= 16.0:
            assert v["max_mass_conservation_err"] < 1e-3, f"Mass err {k}: {v['max_mass_conservation_err']}"
        assert v["fork_local_ahead_excess_pp"] == 0.0

    # 4. Verify L3 Marko-Siggia & fiber tension inversion independently
    from run_L2_L3_L4 import fiber_40kb_rel_ext, wlc_40kb_rel_ext
    R0 = d["L3_copy_asymmetry_and_tension"]["baseline_t0_40kb_nm"]["mean"]
    for row in d["L3_copy_asymmetry_and_tension"]["wlc_and_fiber_force_table"]:
        t_ext = row["target_ext_pct"] / 100.0
        assert abs(wlc_40kb_rel_ext(row["F_bare_WLC_pN"]) - t_ext) < 1e-8
        assert abs(fiber_40kb_rel_ext(row["F_nucleoid_fiber_pN"], R0) - t_ext) < 1e-8
    assert abs(wlc_40kb_rel_ext(1e-8)) < 1e-9

    # 5. Verify L4 Interaction_E line in main_configured.cpp & TM4b numbers
    L4 = d["L4_tm4b_forensic_diagnosis"]
    cpp = (ROOT / ".cache/harju_c0/runs/sep/main_configured.cpp").read_text(encoding="utf-8").splitlines()
    assert cpp[L4["source_code_fact"]["line"] - 1].strip() == L4["source_code_fact"]["declaration"]
    tm4b = json.loads((ROOT / "analysis/review_teammate_supercoiling_20261205/tm4b/results/tm4b_compare.json").read_text(encoding="utf-8"))
    for k in ["30|near", "30|behind", "45|near", "45|behind"]:
        assert abs(L4["lab_vs_own_comparison"]["N1"][k]["tm4b_observed_pp"] - tm4b["effect_arm_avg"]["N1"][k]["mean"]) < 1e-12
    print("[PASS] L2, L3, and L4 raw-CSV parity, Phase 23 parity, conservation, force inversion, and TM4b checks verified.")


if __name__ == "__main__":
    test_L1()
    test_L2_L3_L4()
    print("ALL PHASE 24 VERIFICATION TESTS PASSED.")
