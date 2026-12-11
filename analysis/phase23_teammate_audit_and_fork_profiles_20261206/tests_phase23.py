"""Pytest verification suite for Phase 23 independent audit, dynamic ODEs, and JSON grounding."""
from __future__ import annotations

import json
import math
import pathlib
import sys

import numpy as np
import pytest
from scipy import integrate, optimize, special

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_phase23_audit_and_profiles as P23  # noqa: E402
import verify_tm4b_28_readouts as VTM4B  # noqa: E402

JSON_PATH = HERE / "results" / "phase23_fork_profiles_and_audit.json"
PNG_PATH = HERE / "results" / "fig_phase23_fork_profiles_and_hypotheses.png"
PDF_PATH = HERE / "results" / "fig_phase23_fork_profiles_and_hypotheses.pdf"


@pytest.fixture(scope="module")
def master_json() -> dict:
    assert JSON_PATH.exists(), f"Missing {JSON_PATH}"
    return json.loads(JSON_PATH.read_text(encoding="utf-8"))


def test_eq1_to_eq4_topoisomerase_balance(master_json: dict) -> None:
    # Eq. (3): A(sigma0) = 0
    assert abs(P23.net_topo_activity(P23.SIGMA0)) < 1e-14
    assert math.isclose(P23.A_TOPOI_AMP, 0.888262, abs_tol=1e-5)

    # Eq. (4) vs exact Eq. (2) zero-crossing
    assert abs(P23.sigma_star_eq4(P23.rho_from_sigma_eq4(0.0))) < 1e-14
    assert abs(P23.sigma_star_exact(P23.rho_from_sigma_exact(0.0))) < 1e-12
    assert P23.rho_from_sigma_exact(0.0) < P23.rho_from_sigma_eq4(0.0)

    # Exact -2.1% operating point
    op = master_json["audit_biophysics_pdf"]["operating_point_minus_2p1_pct"]["lp50"]
    assert math.isclose(op["cw0_e1_alpha08_pct"], -2.10, abs_tol=1e-4)
    assert math.isclose(op["rho_eq4"], 0.42125, abs_tol=1e-4)
    assert math.isclose(op["rho_exact"], 0.39534, abs_tol=1e-4)
    assert op["topoi_fraction_of_gyrase"] > 0.05  # Topo I is >5% (6.15%), not negligible!


def test_eq8_to_eq11_free_energy_and_microscopic_breakdown(master_json: dict) -> None:
    kt = P23.k_tilde(50.0)
    for sig in (0.001, 0.002059, 0.01, 0.025, 0.05):
        sb = P23.sbar_eq11(sig, 50.0)
        x = P23.C_WRITHE * sig / P23.B_HELIX * kt
        # Quadratic identity: sbar^2 + x * sbar - x = 0
        assert abs(sb**2 + x * sb - x) < 1e-14
        # Exact inverse
        assert abs(P23.sigma_for_sbar(sb, 50.0) - sig) < 1e-13
        # Exact log equation agrees within a few percent at small sigma
        sb_ex = P23.sbar_eq10_exact_log(sig, 50.0)
        assert abs(sb - sb_ex) < 0.02

    # Microscopic breakdown at teammates' operating point: Ns ~ 1.37 loops, loop length ~ 3371 bp (~23 lp)
    op = master_json["audit_biophysics_pdf"]["operating_point_minus_2p1_pct"]["lp50"]
    assert 1.0 < op["Ns_in_10kb_domain"] < 2.0
    assert op["loop_contour_length_bp"] > 3000.0
    assert op["loop_contour_length_in_lp"] > 20.0


def test_baseline_consistency_and_cancellation_inequality(master_json: dict) -> None:
    bc = master_json["audit_biophysics_pdf"]["baseline_consistency"]
    sb0 = P23.sbar_eq11(P23.SIGMA0, 50.0)
    assert math.isclose(1.0 - sb0, 0.1495, abs_tol=1e-3)
    assert bc["sigma0_eff_needed_for_alpha08"] < 0.0005  # < 2% of |sigma0|

    pdf_exp, sf_exp = P23.make_exp_dist(P23.L0_PDF)
    base_cons = 1.0 - sb0
    # Cancellation inequality: expansion for |sigma| < |sigma0|, zero at |sigma0|, compaction for |sigma| > |sigma0|
    assert P23.cw_eq20(0.0, P23.sbar_eq11(0.00206), pdf_exp, sf_exp, base_unc=base_cons) > 0.20
    assert abs(P23.cw_eq20(0.0, P23.sbar_eq11(abs(P23.SIGMA0)), pdf_exp, sf_exp, base_unc=base_cons)) < 1e-14
    assert P23.cw_eq20(0.0, P23.sbar_eq11(0.05), pdf_exp, sf_exp, base_unc=base_cons) < -0.04


def test_renewal_paradox_and_exact_exponential_decay(master_json: dict) -> None:
    pdf_e1, sf_e1 = P23.make_e1_dist(P23.L0_PDF)
    pdf_exp, sf_exp = P23.make_exp_dist(P23.L0_PDF)

    # Normalization and means by direct quadrature
    norm_e1, _ = integrate.quad(pdf_e1, 0.0, np.inf, limit=200)
    mean_e1, _ = integrate.quad(lambda L: L * pdf_e1(L), 0.0, np.inf, limit=200)
    norm_exp, _ = integrate.quad(pdf_exp, 0.0, np.inf, limit=200)
    mean_exp, _ = integrate.quad(lambda L: L * pdf_exp(L), 0.0, np.inf, limit=200)

    assert abs(norm_e1 - 1.0) < 1e-10
    assert abs(mean_e1 - 0.5 * P23.L0_PDF) < 1e-6
    assert abs(norm_exp - 1.0) < 1e-10
    assert abs(mean_exp - P23.L0_PDF) < 1e-6

    # Survival function parity
    for a in (5000.0, 20000.0, 50000.0):
        tail_e1, _ = integrate.quad(pdf_e1, a, np.inf, limit=200)
        assert abs(sf_e1(a) - tail_e1) < 1e-10
        assert abs(sf_exp(a) - math.exp(-a / P23.L0_PDF)) < 1e-14

    # Monte Carlo confirmation & exact exponential decay identity
    rp = master_json["audit_biophysics_pdf"]["renewal_inspection_paradox"]
    assert abs(rp["mean_L_rem_time_biased_mc_bp"] - 10_000.0) < 50.0
    assert abs(rp["mean_L_rem_domain_index_mc_bp"] - 5_000.0) < 50.0
    assert rp["exp_exact_decay_identity_max_err"] < 1e-14


def test_straddling_window_continuity_and_bounds() -> None:
    pdf_exp, sf_exp = P23.make_exp_dist(P23.L0_PDF)
    sb = P23.sbar_eq11(0.00206, 50.0)
    # Exact match with Eq. (20) at d = 20 kb (x = 0) and d = 50 kb (x = 30 kb)
    assert abs(P23.cw_exact_straddle(20_000.0, sb, pdf_exp, sf_exp) - P23.cw_eq20(0.0, sb, pdf_exp, sf_exp)) < 1e-14
    assert abs(P23.cw_exact_straddle(50_000.0, sb, pdf_exp, sf_exp) - P23.cw_eq20(30_000.0, sb, pdf_exp, sf_exp)) < 1e-14
    # Straddling at d = 0 (only half window ahead) has strictly smaller |compaction| than full window at d = 20
    c_d0 = P23.cw_exact_straddle(0.0, sb, pdf_exp, sf_exp)
    c_d20 = P23.cw_exact_straddle(20_000.0, sb, pdf_exp, sf_exp)
    assert c_d20 < c_d0 < 0.0


def test_h1b_dynamic_ode_convergence_and_physics(master_json: dict) -> None:
    h1b = master_json["H1b_dynamic_shrinking_ode"]
    m1 = h1b["model1_const_gyrase_per_domain"]["rho_exact_ecoli"]
    assert m1["ode_method_max_diff"] < 1e-8
    assert abs(m1["quadrature_norm_check"] - 1.0) < 1e-12
    assert 0.0 < m1["u_zero"] < m1["u_95"] < 0.25  # reaches 95% SS well before domain exit
    assert m1["summaries"]["consistent_baseline_straddle"]["fig4d_0_100_11bin_pct"] > 5.0  # expands!

    conv = h1b["quadrature_convergence_m2_n80_vs_n120"]
    assert conv["max_abs_diff_posonly_straddle"] < 2e-4
    assert conv["max_abs_diff_consistent_straddle"] < 5e-4

    m2_all = h1b["model2_const_gyrase_density"]
    assert abs(m2_all["L10_cap006"]["quadrature_norm_check"] - 1.0) < 1e-12
    assert abs(m2_all["LogNorm_mean10_s2_fixed_kg"]["quadrature_norm_check"] - 1.0) < 1e-5
    # Key physical discovery: fixed k_g kills TM3 L100 & LogNorm rescue
    assert abs(m2_all["L100_fixed_kg"]["summaries"]["posonly_alpha08_straddle"]["fig4d_0_100_11bin_pct"]) < 0.3
    assert abs(m2_all["LogNorm_mean10_s2_fixed_kg"]["summaries"]["posonly_alpha08_straddle"]["fig4d_0_100_11bin_pct"]) < 0.5
    # Consistent baseline expands in EVERY Model 2 variant (even uncapped & rho=0.65!)
    for k in ("L10_cap006", "L10_cap012", "L10_uncapped", "L100_fixed_kg", "LogNorm_mean10_s2_fixed_kg", "L10_rho065_cap006"):
        assert m2_all[k]["summaries"]["consistent_baseline_straddle"]["fig4d_0_100_11bin_pct"] > 1.0


def test_harju_reproduction_and_h2_to_h6_grounding(master_json: dict) -> None:
    hm = master_json["harju_measured"]
    for t_str, row in hm["by_time"].items():
        assert row["export_repro_max_abs_err"] < 1e-14
    assert math.isclose(hm["fig4d_plateau_t_gt_10_pct"], -5.384, abs_tol=1e-2)
    assert math.isclose(hm["fig4d_mean_t_ge_10_pct"], -3.883, abs_tol=1e-2)

    # H2 parity with stored final_regimes.json (< 0.1 pp)
    h2 = master_json["H2_signed_sigma_1d"]
    stored_B = h2["stored_final_regimes"]["B closed domains at cap"]["near_contrast"]["45"]
    recomp_B = h2["profiles_45min"]["regime_B_closed_200kb_domains"]["summary"]["near_minus_far_pp"]
    assert abs(recomp_B - stored_B) < 0.1

    # H4 additive test fails by >4 pp at 45 and 60 min
    h4 = master_json["H4_nap_and_global_additive"]["additive_test"]
    assert h4["45"]["variants"]["Exp_corrected_straddle"]["fig4d_gap_pp"] > 4.0
    assert h4["60"]["variants"]["Exp_corrected_straddle"]["fig4d_gap_pp"] > 4.0

    # H6 dilution check (matches Claude's -0.25% / -0.15% peak & sign flip of Eq. 5 springs)
    dil220 = master_json["H6_fork_spread_artefact"]["gaussian_dilution"]["SD_220kb"]
    assert math.isclose(dil220["sc10_clipped"]["peak_spread_pct"], -0.249, abs_tol=0.01)
    assert dil220["harju_eq5_springs"]["near_minus_far_single_pp"] < -4.0
    assert dil220["harju_eq5_springs"]["near_minus_far_spread_pp"] > 1.0  # sign flip!

    # Figures exist and are non-empty
    assert PNG_PATH.exists() and PNG_PATH.stat().st_size > 100_000
    assert PDF_PATH.exists() and PDF_PATH.stat().st_size > 20_000


def test_independent_first_principles_biophysics_equations(master_json: dict) -> None:
    """Recompute Biophysics.pdf Eqs. (1)-(20), Stirling error, and baseline checks
    purely from raw physical constants without calling run_phase23_audit_and_profiles helpers."""
    sigma0 = -0.025
    b_bp = 10.5
    c_wr = 0.7
    alpha = 0.8
    L0 = 10_000.0
    sig_tg, eps_g = 0.010, 0.025
    sig_tI, eps_I = -0.040, 0.012
    lp_nm, b0_nm, w_bp = 50.0, 0.34, 40_000.0

    # Eq. (2)-(3): topoisomerase activity balance A(sigma0) = 0
    gyr = lambda s: 1.0 / (1.0 + math.exp(-(s - sig_tg) / eps_g))
    tpi = lambda s: 1.0 / (1.0 + math.exp((s - sig_tI) / eps_I))
    a_amp = gyr(sigma0) / tpi(sigma0)
    A = lambda s: gyr(s) - a_amp * tpi(s)
    assert math.isclose(a_amp, 0.888262, abs_tol=1e-5)
    assert abs(A(sigma0)) < 1e-14

    # Eq. (11): equilibrium loop fraction sbar(|sigma|)
    K_tilde = 2.0 * math.pi**2 * lp_nm / b0_nm
    def sbar_fp(sig: float) -> float:
        x = (c_wr * abs(sig) / b_bp) * K_tilde
        return 0.5 * x * (math.sqrt(1.0 + 4.0 / x) - 1.0) if x > 0 else 0.0

    # Eq. (20) directly integrated at x = 0 for E1 and Exp remaining-length densities
    def cw0_e1(sb: float, base_u: float) -> float:
        r = (1.0 - sb) / base_u
        sf_w = math.exp(-w_bp / L0) - (w_bp / L0) * float(special.exp1(w_bp / L0))
        part, _ = integrate.quad(
            lambda L: (math.sqrt((r - 1.0) * (L / w_bp) + 1.0) - 1.0) * float(special.exp1(L / L0)) / L0,
            0.0, w_bp, epsabs=1e-12, epsrel=1e-12, limit=300,
        )
        return sf_w * (math.sqrt(r) - 1.0) + part

    def cw0_exp(sb: float, base_u: float) -> float:
        r = (1.0 - sb) / base_u
        sf_w = math.exp(-w_bp / L0)
        part, _ = integrate.quad(
            lambda L: (math.sqrt((r - 1.0) * (L / w_bp) + 1.0) - 1.0) * math.exp(-L / L0) / L0,
            0.0, w_bp, epsabs=1e-12, epsrel=1e-12, limit=300,
        )
        return sf_w * (math.sqrt(r) - 1.0) + part

    # Solve independently for sigma* reproducing teammates' -2.10%
    sig_star = optimize.brentq(lambda s: cw0_e1(sbar_fp(s), alpha) + 0.021, 1e-6, 0.1, xtol=1e-13)
    sb_star = sbar_fp(sig_star)
    rho_eq4 = gyr(sig_star)
    rho_exact = A(sig_star)
    topoi_frac = (a_amp * tpi(sig_star)) / gyr(sig_star)

    assert math.isclose(sig_star, 0.002059, abs_tol=2e-6)
    assert math.isclose(rho_eq4, 0.42125, abs_tol=1e-4)
    assert math.isclose(rho_exact, 0.39534, abs_tol=1e-4)
    assert math.isclose(topoi_frac, 0.06151, abs_tol=2e-4)
    assert math.isclose(100.0 * cw0_exp(sb_star, alpha), -4.20, abs_tol=0.02)

    # Conditional unconstrained resting-baseline check (sigma0 = -0.025)
    base_cons = 1.0 - sbar_fp(sigma0)
    assert math.isclose(base_cons, 0.1495, abs_tol=5e-4)
    assert math.isclose(100.0 * cw0_e1(sb_star, base_cons), 13.92, abs_tol=0.05)
    assert math.isclose(100.0 * cw0_exp(sb_star, base_cons), 26.08, abs_tol=0.05)

    # Finite-Ns Stirling approximation error (~10-12%) and flexible-coil regime (22.9 lp)
    ns = c_wr * sig_star / b_bp
    Ns = ns * L0
    loop_bp = sb_star / ns
    loop_in_lp = (loop_bp * b0_nm) / lp_nm
    S = sb_star * L0
    exact_lnC = float(special.gammaln(L0 - S + 1.0) - special.gammaln(Ns + 1.0) - special.gammaln(L0 - S - Ns + 1.0))
    stirling_lnC = (L0 - S) * math.log(L0 - S) - Ns * math.log(Ns) - (L0 - S - Ns) * math.log(L0 - S - Ns)
    stirling_rel_err = (stirling_lnC - exact_lnC) / exact_lnC
    assert 0.09 < stirling_rel_err < 0.13
    assert math.isclose(loop_in_lp, 22.92, abs_tol=0.1)

    # Cross-check against stored master JSON
    op = master_json["audit_biophysics_pdf"]["operating_point_minus_2p1_pct"]["lp50"]
    assert abs(sig_star - op["sigma_star"]) < 1e-11
    assert abs(100.0 * cw0_e1(sb_star, base_cons) - op["cw0_e1_consistent_pct"]) < 1e-9
    assert abs(100.0 * cw0_exp(sb_star, base_cons) - op["cw0_exp_consistent_pct"]) < 1e-9


def test_independent_first_principles_h1b_gyrase_scaling(master_json: dict) -> None:
    """Independently integrate the scale-invariant H1b Model 1 ODE and verify the exact
    gyrase-scaling condition controlling survival vs collapse of the 100-kb domain rescue."""
    sigma0, sig_tg, eps_g, sig_tI, eps_I = -0.025, 0.010, 0.025, -0.040, 0.012
    gyr = lambda s: 1.0 / (1.0 + math.exp(-(s - sig_tg) / eps_g))
    tpi = lambda s: 1.0 / (1.0 + math.exp((s - sig_tI) / eps_I))
    a_amp = gyr(sigma0) / tpi(sigma0)
    A = lambda s: gyr(s) - a_amp * tpi(s)

    op = master_json["audit_biophysics_pdf"]["operating_point_minus_2p1_pct"]["lp50"]
    rho0 = op["rho_exact"]
    sig_star = op["sigma_star"]

    sol = integrate.solve_ivp(
        lambda tau, y: [1.0 - A(float(y[0])) / rho0],
        (0.0, 6.0), [sigma0], method="DOP853", dense_output=True, rtol=1e-12, atol=1e-14,
    )
    tau_zero = optimize.brentq(lambda t: float(sol.sol(t)[0]), 0.0, 2.0, xtol=1e-12)
    tau_95 = optimize.brentq(lambda t: float(sol.sol(t)[0]) - (sigma0 + 0.95 * (sig_star - sigma0)), 0.0, 2.0, xtol=1e-12)
    u_zero = 1.0 - math.exp(-tau_zero)
    u_95 = 1.0 - math.exp(-tau_95)

    m1_10 = master_json["H1b_dynamic_shrinking_ode"]["model1_const_gyrase_per_domain"]["rho_exact_ecoli"]
    assert abs(u_zero - m1_10["u_zero"]) < 1e-7
    assert abs(u_95 - m1_10["u_95"]) < 1e-7

    # Exact gyrase-scaling condition on long-domain rescue (positive-only alpha=0.8 Fig. 4D):
    # Survives under fixed gyrases/domain (Model 1: -8.59%) or recalibrated 100-kb kg (-9.63%);
    # Collapses under fixed 10-kb gyrase density (-0.11% for 100-kb, -0.29% for LogNorm).
    m1_100_fig4d = master_json["H1b_dynamic_shrinking_ode"]["model1_const_gyrase_per_domain"]["rho_exact_L100"]["summaries"]["posonly_alpha08_straddle"]["fig4d_0_100_11bin_pct"]
    m2 = master_json["H1b_dynamic_shrinking_ode"]["model2_const_gyrase_density"]
    m2_100_resc_fig4d = m2["L100_rescaled_kg"]["summaries"]["posonly_alpha08_straddle"]["fig4d_0_100_11bin_pct"]
    m2_100_fixed_fig4d = m2["L100_fixed_kg"]["summaries"]["posonly_alpha08_straddle"]["fig4d_0_100_11bin_pct"]
    m2_ln_fixed_fig4d = m2["LogNorm_mean10_s2_fixed_kg"]["summaries"]["posonly_alpha08_straddle"]["fig4d_0_100_11bin_pct"]

    assert math.isclose(m1_100_fig4d, -8.59, abs_tol=0.05)
    assert math.isclose(m2_100_resc_fig4d, -9.63, abs_tol=0.05)
    assert math.isclose(m2_100_fixed_fig4d, -0.11, abs_tol=0.05)
    assert math.isclose(m2_ln_fixed_fig4d, -0.29, abs_tol=0.05)


def test_independent_tm4b_28_raw_readout_parity() -> None:
    """Recompute all 28/30 finished TM4b runs directly from raw tm4b_readout/*.json files
    and verify machine-precision parity with tm4b_compare.json and key oral-script claims."""
    res = VTM4B.verify_tm4b_28()
    assert res["n_raw_files_found"] == 30
    assert res["n_finished_120_rounds"] == 28
    assert res["n_skipped_unfinished"] == 2
    assert res["skipped_runs"]["infS_REAL_45__s2"]["rounds"] == 66
    assert res["skipped_runs"]["infS_REAL_45__s3"]["rounds"] == 62
    assert res["n_replicates"]["REAL"] == {"30": 3, "45": 1}
    assert res["parity_max_abs_residuals"]["overall_max_abs_residual"] < 1e-14

    # N1 positive control power rule: 0/4
    assert res["power_n1_verdict"]["n_pass"] == 0
    assert res["power_n1_verdict"]["recovered"] is False

    # REAL minus NOMECH: ahead within +-0.5 pp (null), behind +4.0 to +4.75 pp (survives)
    rmn = res["real_minus_nomech"]
    for k in ("30|near|right", "30|near|left", "45|near|right", "45|near|left"):
        assert abs(rmn[k]["mean"]) < 0.55
    for k in ("30|behind|right", "30|behind|left", "45|behind|right", "45|behind|left"):
        assert 3.9 < rmn[k]["mean"] < 4.9

    # Run-to-run SD across 36 non-NaN contrast groups
    assert res["noise_summary"]["n_non_nan_contrast_groups"] == 36
    assert math.isclose(res["noise_summary"]["median_sd_pp"], 0.7816, abs_tol=1e-3)
    assert math.isclose(res["noise_summary"]["max_sd_pp"], 1.9684, abs_tol=1e-3)

