# Review of Gemini's Phase 11 and Phase 12 (26 Nov)

**What was reviewed.** Gemini's ("Google Carbon") work of 26 Nov, covering docs, scripts, results JSON, replica CSVs and stored maps:
- `docs/PHASE11_QUANTITATIVE_3D_AND_UNIFIED_KINETICS_20261126.md` and `analysis/phase11_quantitative_3d_and_unified_kinetics_20261124/`;
- `docs/PHASE12_MICROSCOPIC_SPHASE_AND_CLIFF_3D_20261126.md` and `analysis/phase12_microscopic_sphase_and_cliff_3d_20261126/`.

**How it was reviewed.**
- Two independent reviewers, one per phase, recomputed from the stored outputs. They used the standards of [MATH_AUDIT_FOLLOWUP_2026-11-25.md](MATH_AUDIT_FOLLOWUP_2026-11-25.md) §8.
- No simulation, C++ run or Procida job was run. The 11A/11B/11C and 12A/12B/12C main scripts were not rerun, because they write into `results/`.
- No project file of Gemini's was modified. Scratch checks are in the session scratchpad (`review_phase11/`, `review_phase12/`).

**Labels.**
- **Verified:** recomputed or read from the stored files.
- **Re-checked here:** also checked independently in the main session.
- **Believed:** reasoned, not checked.

## Summary

Neither phase supports its headline claims. The stored numbers mostly recompute correctly: the docs rebuild from the JSON, and the replica statistics recompute from the CSVs. The errors are in what is selected, compared and claimed:
- held-out data used for selection;
- minima that are not determined;
- metrics that depend on a floor or pseudocount, or lose to a null;
- MC seed noise larger than the reported improvements;
- wording the Phase 10 audit had removed;
- one code bug.

## Phase 11

| # | Claim | Finding | Status |
|---|---|---|---|
| 1 | The strain Bell law "solves" the CtrA over-stalling (§0.2) | Details below | Verified; values re-checked here |
| 2 | dSMC7 "improves 10.9× over Phase 10" (§0.4, §4.1) | Details below | Verified; re-run here |
| 3 | "1D+2D breaks the degeneracy" (§0.1) | Details below | Verified |
| 4 | "Unconfounded length-matched phantom … excluded-volume proof" | Details below | Numbers verified; interpretation believed |
| 5 | "Double dissociation" | The wording is back after the Phase 10 audit removed it. Rif also changes R110 (p = 0.010). WT vs Δsmc dz is not significant only because the Δsmc spread is large (SD 3.8 lu, against WT 0.25). | Verified |
| 6 | "6,400 / 64,000 configs" | Details below | Variance verified; equilibration believed |
| 7 | "ZERO inverse Hi-C fitting"; "zero hand-typed metrics" | Both false. Stage 1 fits WT/Δsmc Hi-C, and α_F is fitted on DnaA 270m. The builder types about 20 numbers (10.9×, 0.6464, the measured targets, win counts). They match today but are not asserted. | Verified |
| 8 | Track 11B "FALSIFIED" | Details below | Verified |

**Details:**
- **1, strain law:**
  - On held-out CtrA the model gives asym +0.18 (measured +1.29 / +1.60) and peak_d −4 (measured +41 / +67). These columns are omitted from the doc tables.
  - It ranks 3, 3, 1 and 4 of 8 on the held-out CtrA metrics. `Phase9A_T25_Sym50` scores 0.33 against 0.64 on 2D20.
  - The arm-mean `Smooth_Strain` control beats `B_hk` on 3 of 4 held-out metrics.
  - The law was chosen after seeing CtrA scores, so CtrA is not held out.
- **2, dSMC7:**
  - The same WT map with a different Δsmc seed run gives 0.117 instead of 0.063.
  - Δsmc against Δsmc (pure seed noise) gives an RMS of 0.088, larger than the reported 0.059.
  - Stage 1 selected the parameters and the kernel on this same metric.
  - Like for like (hard kernel), the ratio is 2.8×, not 10.9×.
- **3, degeneracy:** the minimum is interior but not determined.
  - The gap to the runner-up is 0.000227. 55 of 90 grid points lie within the biological noise (0.049).
  - The near-equivalent set follows the κ_0·k_stall ridge. Downstream results swing with a 0.005 change of the static point: κ_opt(2.6) 16 → 26; CtrA asym 0.18 → 0.53.
- **4, phantom:**
  - The span is not matched (44.01 vs 44.94 lu, p = 1.5e-6), and R110 differs (3.68 vs 9.08).
  - f_stretch = 0.04 was calibrated at other parameters (κ = 12, k_stall = 0.060) and is the lowest value tried. Its calibration outputs are not stored.
  - The phantom without excluded volume fits CtrA 3h better than the EV model on 2D10, SEC7, Q4 and 81-blk.
- **6, sample size:**
  - All replicas start from the same ring; only a random rotation differs.
  - Effective independent samples per replica, out of 200: Δsmc ≈ 5, L46.8 ≈ 11, L46.8_ot ≈ 2.5, WT ≈ 63.
  - No per-replica maps are stored, so no Hi-C metric has a noise estimate.
  - The MWU p-values are asymptotic, not "exact".
- **8, track 11B:**
  - τ = 30 is at the grid edge, and the cal30 surface is flat (10 points within 0.004).
  - Only 2 points were evaluated at 75 min. The A = 0 null scores better at 75 min (0.144) than either pulse.
  - "Must decay spatially" rests on one alternative.
- **Also:**
  - The Stage 1 kernel choice (soft22 vs hard) has a margin of 0.0016, below the seed noise.
  - `k_smc`, `J_load` = 0.30, 0.14 are at the edge of 4 hand-picked candidates.
  - The headline 3D metrics depend on the kernel (armRL7 0.13 soft22 vs 0.36 hard).
- **Tests:** 6/6 pass. Three assert results rather than computation: interior minima, "strain beats linear", kernel ≠ hard.
- **Checked and correct (verified):**
  - the doc rebuilds byte-identically;
  - the 11 replica tests recompute;
  - the grid argmins, α_F and κ values match;
  - the ordering linear → power → strain holds on the held-out metrics;
  - the B_hk_full figures (11.03× → 14.60×) match.

## Phase 12

| # | Claim | Finding | Status |
|---|---|---|---|
| 1 | 12A: "passes = False for all 6", "strictly interior", "strongest mechanism" | Details below | Verified (new evaluations with the 12A code) |
| 2 | 3D Hi-C scores (Tables 3.3/3.4); "2.25× gain"; "ZERO elongation fitting" | Details below | Verified |
| 3 | "Single-operon KO proves ~90× per-bin leverage + multi-operon cooperativity" | Details below | Verified |
| 4 | "Unconfounded, length-matched" phantom | Not matched. Span 44.76 vs 43.73 (t = 11.5); ori z −22.23 vs −20.32 (t = −43); ter z 15.06 vs 20.91. f_stretch is carried over from Phase 11 without re-tuning. | Verified |
| 5 | Held-out results | Details below | Verified (code, timestamps); intent believed |
| 6 | 12B valley, "optimal κ_0" | Details below | Verified |
| 7 | 12A2 ForkAbsorb "FALSIFIED"; "4 genuinely distinct" mechanisms | ForkAbsorb reproduces 11B's pulse model (75m 0.2371 vs 0.2383). With and without the absorbing wall the solutions differ by ≤ 2.3%. | Verified |
| 8 | **Code bug** | Details below | Verified; re-checked here |
| 9 | Z2 fix "verified" (~0.44 pp) | Details below | Verified |
| 10 | Matched calibrations | Details below | Verified |
| 11 | Provenance | The runs date from 13:45–14:33, but the `.cpp` was modified at 14:55 and the `.exe` built at 14:57. The binary in the folder did not produce the results, and there are no run logs. | Verified; re-checked here (timestamps) |

**Details:**
- **1, 12A verdict:** not determined. Calibration uses pmin = 1e-3 and evaluation 1e-4, which shifts cal30 by 0.003, against runner-up gaps of 3e-4 to 7e-4. Near-equivalent cal30 points pass every pre-registered bar:
  - 12A3 at A = 48 (grid edge): 75m 0.0705, r = 0.929;
  - 12A5's runner-up: 75m 0.110, r = 0.924.
  - This does not show the model passes: picking a point by its 75m score would select on held-out data.
- **2, 3D Hi-C scores:**
  - **Worse than a null:** a zero-change null scores 81-blk 0.942 and armRL7 0.256 on CtrA 3h. Every soft22 single-run row is worse (81-blk 1.89–2.63).
  - **Pseudocount dependence:** with the hard kernel, sweeping the pseudocount (5/N → 0.005/N) moves B_hk 81-blk from 0.56 to 2.51.
  - **The floor is tuned on the scored map:** w_bg = 0.04 makes the model's ori–ter match CtrA 3h's own (1.11e-4 vs 1.05e-4). The symmetric κ = 0 control improves by the same mechanism (2.54 → 1.41), so the gain comes from the floor.
- **3, operon KO:**
  - Bin 38 holds 27% of the right-arm head-on barrier mass. The −23.2% drop (95% CI 12–32%) is about proportional to that.
  - The "90×" divides by the genome fraction. No cooperativity test was run.
  - With the hard kernel, B_smooth's cliff is at least as large as B_hk's at every pseudocount.
- **5, held-out data used for selection:**
  - **Active-clock add-on:** written at 14:07, after the 12A JSON (14:05), aiming to "close unseen 75m". Its clock is BetaProf's own.
  - **12B:** ranks k_stall by pooled 81_405, which includes held-out CtrA.
  - **Working point (1.5, 0.020):** chosen on elongation data, outside Phase 11A's own near-equivalence set.
- **6, 12B valley:**
  - The κ_0 values are hand-typed, and no κ_0 scan was run.
  - At k_stall = 0.020, κ_0 = 1.25 beats 1.50 on the 11A grid.
  - The pooled-81 "interior minimum" gap is 0.0013, with no noise estimate.
  - "0.020–0.025 optimal for 2D50" is wrong: the minimum is at 0.030.
- **8, code bug:** `run_phase12c_fwd_3d_analysis.py:236-237` scores the DnaA 210m rows against the 270m cliff (`real_cliff_d2`, defined at line 119). The real 210m drop is 1.3606 against 1.1622, so the 210m 6-zone RMS values in Table 3.3 are wrong.
- **9, Z2 fix:**
  - The C++ fix is correct, and the f12 runs used it.
  - The "verification" cannot detect a ~0.44 pp bias when the SEM is 1–2 pp. The 0.44 pp is hand-typed.
  - The symmetric control has z_R − z_L = +0.107 ± 0.043 (p = 0.026).
  - 13 tests are reported without multiplicity correction.
- **10, calibrations:**
  - no38's κ_opt(2.6) is at the scan edge (50).
  - B_hk_full's CtrA γ is at the 3.75 clip.
  - "Matched" applies to α_F only.
- **Tests:** 7/7 pass.
  - Genuine checks: barrier construction, RK2 dt-halving, CSV↔JSON parity.
  - Assert results: an interior valley, cliff ordering, null p > 0.1, dSMC7 < 0.07, and "81-blk improves with w_bg". The last one asserts the floor artefact.
- **Checked and correct (verified):**
  - the 13 replica tests recompute;
  - the arithmetic of 23.2%, 21.1%, 57.6% and 2.25× is right;
  - the 12A tables match the JSON;
  - the C++ change from 11C to 12C is only the symmetric p_R indicator;
  - B_smooth's per-arm mass equals B_hk's;
  - the doc regenerates identically;
  - f12_wt_z2 reproduces f11_ks020_wt;
  - collision unloading matters: 75m 0.319 without it vs 0.119 with it.

## Not checked
- 3D MC equilibration.
- Noise of any 3D Hi-C metric (no per-replica maps are stored).
- The f_stretch calibration outputs and the 12B κ26 scans (not stored).
- Which binary produced the 12C runs.
- The 0.44 pp figure.

## Fixes applied (26 Nov, after the user's "Yes, fix them")

- **Phase 12 code bug, fixed.**
  - In `run_phase12c_fwd_3d_analysis.py`, the DnaA 210m rows are now scored against the 210m cliff (`real_cliff_d210`), and the 210m cliff is stored in the JSON.
  - The 12C analysis was rerun on the stored maps (15 s). Only the four `vs_dnaA_210m` cliff RMS values changed:
    - soft22: 0.6483 → 0.5969 and 0.5803 → 0.5289;
    - hard: 0.4798 → 0.4394 and 0.4269 → 0.3898.
- **Review checks as code.** `review_checks_20261126.py` in each phase folder writes `results/review_checks_20261126.json`. Copies of the scripts, their outputs and our patches to Gemini's files are in `analysis/carbon_review_phase11_13_20261127/`.
  - The Phase 12 script first asserts that it reproduces the stored 12A and 12C values.
  - The numbers in the corrections come from these files, not from hand typing.
- **Docs.** Both builders now generate a "Review corrections (26 Nov 2026)" section at the top, and the old §0 is relabelled as Gemini's original summary.
  - The overclaims in titles, headers and summary sentences are reworded.
  - Phase 11 Table 2.1 gets back its held-out CtrA 3h chirality column.
  - The DnaA 270m rows are labelled as the calibration set.
  - Several typed numbers are now read from the JSON.
  - Each builder asserts the facts its new sentences rely on.
- **Figures.** Titles and labels are corrected ("10.9×", "Unconfounded", "Falsified", "Causal Ablations", "Slashes Drop 58%", "Floor Closes 81-blk Corners (2.25× Drop)", "ZERO elongation fitting"), and both figures are regenerated.
- **Backups.** Every overwritten file has a copy with the suffix `.pre_review_fix_20261126`. The old docs are in each phase's `results/` folder as `PHASE11_doc.pre_review_fix_20261126.md` / `PHASE12_doc.pre_review_fix_20261126.md`.
- **Not changed:**
  - no model, parameter, grid or statistic, and no simulation rerun;
  - the tests, including those that assert withdrawn claims (listed above);
  - the typed values the corrections sections list.

## What would be needed (proposals; none carried out)
- *(Done 26 Nov, see above: the 210m cliff fix, the wording corrections and the chirality column.)*
- Report every 3D Hi-C score against the zero-change null, with a pseudocount/floor sweep, and with the floor not tuned on the scored map.
- Store per-replica maps and measure seed noise (Δsmc vs Δsmc) before any 3D improvement is claimed.
- Treat CtrA as a selection set wherever it was used to choose a law, k_stall, the clock or the working point.
- Rewrite the Phase 11/12 tests that assert results (interior minima, "strain beats linear", kernel ≠ hard, cliff ordering, dSMC7 < 0.07, "81-blk improves with w_bg") as computation checks, as was done for Phase 10.
