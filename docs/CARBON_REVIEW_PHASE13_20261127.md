# Review of Gemini's Phase 13 (26 Nov 2026), with a re-check of the Phase 11/12 corrections

Written 27 Nov 2026 by our review, not by Gemini. Scope:
- [PHASE13_MICROSCOPIC_CLOSURE_AND_AUDIT_20261126.md](PHASE13_MICROSCOPIC_CLOSURE_AND_AUDIT_20261126.md);
- `analysis/phase13_microscopic_closure_and_audit_20261126/`: scripts, JSON and the four new 3D runs.

Gemini wrote Phase 13 after our [Phase 11/12 review](CARBON_REVIEW_PHASE11_12_20261126.md). It says the work meets that review's standards. We did not edit any Phase 13 file during the review. After the user approved it, we corrected the Phase 13 doc on 27 Nov (§6).

**Check script.**
- Script: `analysis/phase13_microscopic_closure_and_audit_20261126/review_checks_20261127.py`. Output: `results/review_checks_20261127.json`.
- Copies of both are in `analysis/carbon_review_phase11_13_20261127/`.
- Before computing anything new, the script reproduces 210 stored 13C scores exactly (asserted). It does this with its own copy of Gemini's scoring code, applied to the stored contact maps.
- It runs in a few seconds and reruns no simulation.

## 1. Re-check of the Phase 11/12 corrections (27 Nov)

| Item | Result |
|---|---|
| `review_checks_20261126.py` rerun, Phase 11 and Phase 12 | Yes. JSON byte-identical to 26 Nov (MD5 `59b8fdc8…`, `06f182d2…`). |
| `build_phase11_doc.py`, `build_phase12_doc.py` rerun | Yes. Both docs byte-identical to 26 Nov (MD5 `7ea91af6…`, `f1e13694…`). |
| Gemini's tests | Phase 11: 6/6 pass. Phase 12: 7/7 pass. Phase 13: 6/6 pass, including its byte-identical doc-rebuild test. |
| Did Phase 13 change any Phase 11/12 file? | No. No file in those folders is newer than the 26 Nov review. |

## 2. What holds in Phase 13

- **Holm-Bonferroni adjustment.** It is computed correctly. We checked all 12 Welch values by hand.
- **Stored 13C scores.** They reproduce exactly (210 values; seven regularisers, five models, six metrics).
- **Barrier fields.** The `B_hk^p` fields conserve total barrier mass and peak at bin 38; this is Gemini's test, and it passes.
- **Barrier inputs.** `B_hk.txt` in Phase 10, Phase 12 and Phase 13 is numerically identical.
- **Upfront caveats.** The doc now states:
  - the `A = 80` grid edge;
  - the free-γ ceiling;
  - `RL35` worse than the zero-change null;
  - `81-blk` worse than the null at `w_bg = 0`;
  - `B_hk^2` vs `B_hk p=1` not significant.
- **Localisation in 3D.** A localised `B_hk` barrier gives a larger mid-arm axial lead than a smooth barrier with the same total mass. Gemini compared against `B_smooth` at κ = 32.
  - We added the same-κ control, `B_smooth` at κ = 26 (`f12_L46p8_smooth`).
  - `B_hk p=1` vs `B_smooth κ=26`: `z_R − z_L` +2.05 lu (Welch p = 1.6e-4).
  - `B_hk^2` vs `B_smooth κ=26`: +2.71 lu (p = 7.0e-5).
  - `B_smooth` κ = 26 vs κ = 32: −0.38 lu (p = 0.59).
  - These three p-values are unadjusted and outside Gemini's test family. The result holds at equal κ, and for `p = 1` as well.
  - See finding 8 for the run-to-run caveat.

## 3. Findings

Status: **verified** = recomputed or read from stored outputs; **believed** = reasoned, not computed.

| # | Gemini's claim | Finding | Status |
|---|---|---|---|
| 1 | 13A1 headline: "`75m = 0.0666` (31.8% below BetaProf)". | At the declared calibration `pmin = 1e-3`, the three best calibration points are within 0.00009 of each other (0.09689, 0.09694, 0.09698). They predict `75m` = 0.0666, 0.1138 and 0.1213, against a bar of 0.110. The selected `A = 80` sits on the upper grid edge again: the grid was extended from 32 to 80 and the optimum moved to the new edge. Calibration does not determine the 75m prediction. Gemini's caveat (ii) gives the range, but the headline still bolds the best value. | Verified |
| 2 | 13A2: the "exact `pmin = 1e-4` argmin shifts to strictly interior `(A = 96, c_col = 0.020)`". | The 13A script declares calibration at `pmin = 1e-3`, which selects `A = 160`, the upper edge. The interior point appears only after re-ranking at `1e-4`, where `A` = 56, 96 and 160 differ by at most 0.0002 (0.0958, 0.0956, 0.0957). `A` is not identified. Every 13A2 point fails the bars either way. | Verified |
| 3 | 13B: raising `p` "improves held-out CtrA 81-blk `0.5964 → 0.5747 → 0.5695`". | The control with bin 38's barrier removed (`B_hk_p2p0_no38`) scores 0.5713, better than `p = 2`. So the gain is not evidence that concentrating barrier at bin 38 helps. That control's κ values sit at both scan edges, so its score is not located either. A `k_stall` change from 0.020 to 0.025 at `p = 2` moves the score by +0.025, more than the `p = 1 → 2` gain (−0.022). | Verified (Table 2.1 values) |
| 4 | 13B: raising `p` raises the fixed-γ cliff drop from +0.3309 to +0.4182. | Across the same scan the bin-38 share of barrier mass rises from 23.5% to 79.8%. A larger drop at the bin 38/39 boundary follows from moving barrier mass there, so it is not separate evidence for cooperativity. The drop is 31–32% of the real CtrA 3h drop (+1.2893). | Numbers verified; the argument is believed |
| 5 | 13B: `p` "pushes pooled `81_405` below `0.70`". | 0.70 is not a bar declared anywhere we searched (13B scripts, Phase 11/12 docs). Only `p = 3.0` crosses it (0.6961; `p = 2.5` gives 0.7003). It is a threshold chosen after the fact. | Verified (grep) |
| 6 | 13C: the "16-replica seed noise" table, labelled "identical physics". | This is the right pair: the parameters are identical, and the 11C and 12C C++ sources differ only in the `p_right` tie-break indicator and labels. Not verified: the copy of `B_hk.txt` that `f11` used on Procida, which is not available locally. The table gives map-against-map differences, and the doc never applies them to the model rankings; see finding 7. | Verified, except the Procida barrier file |
| 7 | 13C: the 3D model comparisons in Table 3.4. | We rescored the reseeded `B_hk p=1` run (`f11_ks020_L46p8`) against CtrA 3h with the same static denominator. One reseed changes the scores as follows. 81-blk: −0.09 to −0.56, depending on regulariser. SEC7: −0.16 to −0.61. Cliff drop: −0.12 (soft22) to −0.27 (hard). In all seven regularisers the reseeded `B_hk p=1` run scores better on 81-blk than every Phase 13 model; at `w_bg = 0.04`: 0.7185, against 0.8277 for `B_hk^2` and 0.8020 for `B_smooth κ32`. Most 81-blk, 2D10 and armRL7 differences between models are smaller than one reseed. Only one reseed pair exists, so this is a scale, not an interval. | Verified |
| 8 | 13C: "Localization decoupled from total barrier mass" (Holm p = 0.020). | Reproduced, and it holds at equal κ (§2). Two qualifications. (a) κ enters as `k = v0 / (1 + κ·B)` (C++ lines 501–504), so equal `sum(B)` at κ = 26 and κ = 32 is not equal effective barrier; the κ = 26 control removes this objection. (b) The one same-model reseed pair differs by 1.24 lu in `z_R − z_L` (Welch p = 0.052) and by 5.4 pp in `p_R` (p = 0.047). Run-to-run differences of that size arise from the seed alone; `B_hk^2` vs `B_hk p=1` (0.67 lu) is below that. | Verified |
| 9 | 13C: "Regularizer-invariant 50-kb cliff … 2.18×–2.34× sharper than B_smooth (κ = 32) across EVERY tested kernel and regularizer". | The ratio reproduces, and the drop difference from `B_smooth` exceeds one reseed in all seven regularisers. However: (a) against `B_hk p=1`, the `B_hk^2` gain (+0.16 to +0.18) exceeds one reseed under soft22 only; under the three hard pseudocounts the reseed shift is 0.24–0.27. (b) The six-zone cliff profile fit (`cliff6` RMS against the real profile) is best for `B_hk^2` under soft22, but best for `B_smooth κ=26` under all three hard settings (e.g. 0.3825 against 0.4357 at 5/N). (c) The drop is 46–67% of the real CtrA 3h drop. | Verified |
| 10 | Table 3.4 and the summary. | The JSON also contains soft22 `w_bg` = 0.02 and 0.08, and `B_smooth κ=26` for every regulariser; the doc omits all of them. Best model on 81-blk: `B_smooth κ32` or `κ26` in six of seven regularisers, and `B_hk^2` only at `w_bg = 0.08`. Under the hard kernels, `B_hk_no38` or `B_smooth κ26` is best on most metrics. `B_hk^2` is worse than `B_smooth κ32` on SEC7 in all seven regularisers, by more than one reseed. The summary mentions none of this. | Verified |
| 11 | 13C: static denominators. | `B_hk^2` is divided by its own static run; every other model is divided by static `B_hk p=1`. With the common denominator, the `B_hk^2` cliff drop is about 0.03 lower (0.6137 → 0.5848 at `w_bg = 0.04`), and the ratio to `B_smooth κ32` there falls to 2.09×. The doc states the convention but not its effect. The effect is small. | Verified |
| 12 | "Exact-Z2 binary compiled before all 4 Track 13C runs". | True for the `f13` runs. The `f12` runs (13:45–14:33) predate the current `.cpp` and `.exe` (14:55, 14:57; see Phase 11/12 review item 11). Six of the 12 Holm tests and every static denominator except `B_hk^2`'s use `f12` runs. The 11C→12C change affects only how `p_right` counts two of 405 bins, not contact maps, `z_R − z_L` or `R_arm`. | Source diff verified; the effect size (≈0.25 pp on `p_R`) is believed |
| 13 | "Static WT `B_hk^2` preserves `dSMC7 = 0.0670`". | This is within the dSMC7 seed noise in our Phase 11 check (0.059–0.113 for one model). It is neither better nor worse than `p = 1`. | Verified |
| 14 | "Zero unchecked typed numbers"; "Audit-Proof Standard". | The builder types numbers itself: 0.28198, 0.28294, 0.6014, 3.75, "~35%", 0.70, "5, 4, 4, 3", 10, "240 min", "13× J_0", and the scan edges. The ones we checked are correct (10 capped points, 0.28198, 5/4/4/3); for "~35%", the `p = 2` drop is 31–34% and the `p = 3` drop 32–36% of the real drops, depending on the reference (DnaA 270m or CtrA 3h). Findings 1, 2, 7 and 10 break the standards the doc says it meets. | Verified |
| 15 | Execution provenance. | It records "Procida port 22022 timed out during banner exchange". Gemini tried the Procida tunnel, then ran the four 3D runs locally. | Verified (string in the script) |

## 4. Not checked

- The 13A PDE solver, convergence and mass bookkeeping, beyond Gemini's own tests (which pass).
- The 13B 1D/2D numbers. They were read from the JSON, not recomputed.
- Whether the BetaProf reference row uses the same `pmin` as the 13A rows.
- The barrier file `f11` used on Procida.
- No 3D simulation was rerun. The noise scale in findings 7–9 comes from the single existing reseed pair.

## 5. Proposals

1. **Run reseeds** (done 28 Nov after the user's yes; results in §7, which supersedes the one-reseed noise scale used in findings 7–9). Two or three reseeds each of `B_hk p=1`, `B_hk^2` and `B_smooth` at `L = 46.8` would give a score-level noise SD instead of one draw. Each run is 16 replicas × 200 configs, 5–9 minutes locally going by the 13C file times; Procida is also possible.
2. **Correct the Phase 13 doc** (done 27 Nov after the user's yes; §6) as was done for Phase 11/12, with a generated corrections section and these items:
   - 13A1 75m: undetermined (0.065–0.121);
   - 13A2: report at the declared `pmin`;
   - add the omitted regularisers and `B_smooth κ=26`;
   - state the SEC7 loss and the reseed scale;
   - drop "audit-proof" and "zero typed numbers".

## 6. Correction of the Phase 13 doc (27 Nov, after the user's yes)

**What changed.**
- `build_phase13_doc.py` now writes a generated "Review corrections (27 Nov 2026)" section (items 1–13) at the top of the doc. Its numbers are read from the Phase 13 JSON files, `results/review_checks_20261127.json` and the Phase 11 `review_checks_20261126.json`. The builder asserts the facts the sentences rely on.
- The original summary is kept as "Original Summary (Gemini, 26 Nov; superseded where the Review corrections above say so)". Its overstated claims are reworded, with pointers to the corrections:
  - "audit-proof" and "zero unchecked typed numbers";
  - the 75m headline and "31.8% below BetaProf";
  - 13A2 "strictly interior";
  - "improves", "below 0.70" and the 1D/2D cliff;
  - "regularizer-invariant … across EVERY";
  - "preserves dSMC7";
  - "~35%";
  - the binary provenance.
- Table 3.4 now lists all seven regularisers and `B_smooth κ26`.
- `plot_phase13_figures.py`: corrected titles.
  - Suptitle: "Audit-Proof" removed.
  - B2: "~35%" replaced by the computed 32–36%.
  - C1: "Matched Mass" replaced by "kappa 26 vs 32".
  - C2: "Beats B_smooth 2.2-2.3x Everywhere" replaced by the reseed scale, read from the review JSON.
- Unchanged: Gemini's JSON, run scripts and tests.

**Backups.**
- Builder and plot script: `*.py.pre_review_fix_20261127`.
- Doc: `results/PHASE13_doc.pre_review_fix_20261127.md`.
- Figure: `results/phase13_microscopic_closure_and_audit.{png,pdf}.pre_review_fix_20261127`.
- Diffs are in `analysis/carbon_review_phase11_13_20261127/patches/`.

**Checks.**
- Phase 13 tests: 6/6 pass, including the byte-identical doc-rebuild test against the corrected doc.
- Phase 11 tests: 6/6 pass. Phase 12 tests: 7/7 pass.

**Side effect.**
- `plot_phase13_figures.py` also copies its PNG into Gemini's session folder (`~/.gemini/antigravity/brain/…`). Our first rerun overwrote that copy.
- We restored it from our backup of Gemini's 26 Nov figure, which is the file the script had copied there. We then reran the plot with that copy step disabled.
- The Phase 11/12 plot scripts have the same copy step. The Phase 11/12 PNGs in that folder have been our corrected figures since the 26 Nov reruns; we left them as they are.

## 7. Reseeds of the 13C 3D runs (27–28 Nov, after the user's yes)

**What was run.** Three new seeds for each of the five `L = 46.8` models (`B_hk p=1`, `B_hk^2`, `B_smooth κ32`, `B_smooth κ26`, `B_hk_no38`) and for the two static `L = 18` denominators (`B_hk p=1` κ1.5, `B_hk^2` κ0.75): 21 runs. Gemini's exact settings; only `--seed` differs (701–763). With Gemini's original run, each model has four independent runs. Elongated seed *i* is paired with static seed *i*, keeping Gemini's denominator convention (finding 11). Scoring is CtrA 3h vs 0h, as in `review_checks_20261127.py`, in all seven regularisers. Scripts and JSON: `analysis/review_phase13_reseeds_20261127/`.

**Build and reproduction check.**
- **Procida build fails the check.** The 21 reseeds plus a rerun of Gemini's seed 601 first ran on Procida (job 69661; g++ 8.3, glibc 2.28, Gemini's flags). The seed-601 rerun did not reproduce Gemini's run: scores differ by up to 0.198 and `p_R` by 3.9 pp. That triggered the brief's stop rule.
- **Cause: the math library.** A bit-level test (10⁶ inputs) shows the random-number stream is identical on both machines. `exp`, `log`, `sin` and `cos` return different bits under glibc than under the Windows UCRT that Gemini's binary uses, and the chaotic dynamics amplify these last-bit differences. Neither build is wrong. Procida has no other compiler and no Wine, so it cannot reproduce Gemini's runs without changing the simulator.
- **Local build passes.** The primary reseeds were therefore rerun locally with Gemini's own binary, `track12c_fwd_3d_lef.exe`. Its seed-601 rerun reproduces Gemini's stored maps, replica table and metrics byte for byte (score difference 0.0). All 210 stored 13C values reproduce from Gemini's original runs.
- **Cross-build check** (`crossbuild_check_20261128.py`):
  - **Comparison:** for each regulariser × model × key (245 cells), the 3 Procida reseeds against the 3 local ones.
  - **Rule:** a cell is flagged if |Δmean| > 2 SE, with SE = pooled SD · √(2/3).
  - **Result:** 10/245 cells are flagged (4.1%), against about 6.4% expected by chance (|t| > 2 with 15 dof; first given as 5%, corrected 30 Nov). The largest |z| is 2.3, and the mean signed z per key lies between −0.11 and +0.43. The two builds are consistent with sampling the same score distribution; this is a rough check, since the cells are correlated.

**Noise.**
- **Pooled SD** (four seeds per model, 15 dof), for example at `w_bg = 0.04`:
  - 81-blk 0.038; 2D10 0.026; Quad4 0.022; SEC7 0.071; armRL7 0.043; cliff6 0.042; cliff drop 0.051.
  - Under the hard pseudocounts the SDs are mostly larger: 1.0–3.7× on 81-blk, 1.5–6.8× on 2D10, 1.5–3.6× on Quad4, 1.6–2.4× on SEC7, 1.1–1.5× on cliff6 and 2.2–2.4× on the cliff drop. armRL7 is 0.6× at `hard_eps5` and 2.4–4.3× at the other two. (Corrected 30 Nov; first given as 1–4×.)
- **The SDs differ between models.** The max/min SD ratio is 1.8–8 under soft22, and up to 19 for cliff6 and Quad4 under the hard pseudocounts. So the pooled-SD rule below is rough, especially for the hard settings.
- **Resolution rule:** "resolved" means |Δmean| > 2 SE, with SE = pooled SD · √(2/4). With four seeds this is a threshold, not an exact test.

**Re-test of the review's claims.**

| Claim (finding) | Result with four seeds per model | Status |
|---|---|---|
| Most `B_hk^2` 81-blk, 2D10 and armRL7 differences are smaller than one reseed (7) | Resolved by mean in 9/28 cells (81-blk), 11/28 (2D10) and 16/28 (armRL7); the one-reseed rule gave 1, 6 and 12. The single `f11` reseed overstated the noise on 81-blk: `f11` lies 2.0–3.4 pooled SD below the mean of the four exact-Z2 `p=1` seeds in all seven regularisers. The claim holds for 81-blk and 2D10 (a majority of cells unresolved), but not for armRL7. | Verified; corrects finding 7 |
| Reseeded `B_hk p=1` beats every Phase 13 model on 81-blk (7) | Withdrawn. It came from the `f11` draw, which was low. By mean, no model is resolved best on 81-blk in any regulariser: best minus second has z between −0.02 and −0.86. The model best by mean changes with the regulariser (`B_smooth κ26` ×5, `κ32` at `w_bg = 0.04`, `B_hk^2` at `w_bg = 0.08`; corrected 30 Nov from ×4). | Verified; withdraws part of finding 7 |
| `B_hk^2` has the larger cliff drop than `B_smooth κ32` (9) | Resolved in 7/7 regularisers (z 4.2–6.7). The ratio of means is 1.75–1.76× (soft22) and 1.88–1.94× (hard), not Gemini's 2.18–2.34×. | Verified |
| `B_hk^2` cliff gain over `B_hk p=1` beyond noise under soft22 only (9a) | By the pooled-SD rule: beyond 2 SE in 7/7 regularisers, +0.156 to +0.168 (z 4.5) under soft22, +0.235 to +0.261 (z 3.0) under hard. Corrected 3 Dec 2026 (independent audit): under hard the per-model SDs (p=1 0.165–0.182, `B_hk^2` 0.124–0.146) exceed the pooled SD (0.111–0.123), and with the run as the unit (Welch on the four run means, as for localization) the gain is resolved in 4/7: soft22 p = 0.014–0.015, hard p = 0.067–0.069 (not resolved). Values from `reseed_scores_local_20261128.json` (`stats.*.cliff_drop.per_model`). The original finding 9a (beyond noise under soft22 only) stands. Each model keeps its own static denominator (finding 11), which lowers the `B_hk^2` drop by about 0.03 with a common denominator. | Verified; finding 9a stands (corrected 3 Dec) |
| cliff6 best is `B_hk^2` (soft22) or `B_smooth κ26` (hard) (9b) | Same models best by mean. Neither is resolved from the second-best model (|z| 0.5–1.1). Best fraction over the 1024 seed combinations: `B_hk^2` 0.62–0.72 under soft22; `B_smooth κ26` 0.47–0.66 under hard. No model is resolved best on cliff6. | Verified |
| `B_hk^2` worse than `B_smooth κ32` on SEC7 in all regularisers (10) | Resolved in 7/7 (+0.24 to +0.48, z 3.9–6.3), and also worse than `B_smooth κ26` in 7/7 (+0.14 to +0.59, z 3.5–4.9). | Verified |
| `B_hk^2` vs `B_hk p=1` localization (0.67 lu) below the run-to-run spread (8b) | With the run as the unit (Welch on the four run means): `z_R − z_L` 11.41 vs 10.41 lu, t = 2.16, p = 0.084; `p_R` 95.0% vs 93.6%, p = 0.29. The SD of the four run means (0.09–0.80 lu) exceeds the within-run SEM (0.34–0.48 lu) for `B_hk^2` (0.80 vs 0.43, 1.8×), so the pooled 64-replica Welch test (p = 0.0009) treats correlated replicas as independent and understates the noise. Neither difference is resolved. (Corrected 30 Nov; first stated as resolved from the pooled test.) | Verified; finding 8b stands | **Superseded 6 Dec (§10): with 16 runs per model the difference is resolved at run level (+1.04 lu, Holm p = 6e-6).**
| Localization decoupled from barrier mass (§2, 8) | Holds with reseeds. Pooled replicas: `B_hk^2` vs `B_smooth κ32`: `z_R − z_L` 11.41 vs 9.92 lu (p = 2e-5); vs `B_smooth κ26`: 11.41 vs 9.17 (p = 5e-11). `B_smooth κ26` vs `κ32`: 9.17 vs 9.92 (p = 0.02). Run-level Welch on the four run means (added 30 Nov): p = 0.025, 0.009 and 0.027; `B_hk p=1` vs `B_smooth κ26` p = 0.008. | Verified (unadjusted) |

**Effect on Gemini's Phase 13 claims.**
- **Localization.** `B_hk^2` and `B_hk p=1` both localize more than `B_smooth` at equal κ (run-level p ≤ 0.009), but `B_hk^2` vs `B_hk p=1` is not resolved between runs (§9). **Superseded 6 Dec (§10): with 16 runs per model the difference is resolved at run level (+1.04 lu, Holm p = 6e-6).**
- **The cliff drop holds against `B_smooth κ32`.** `B_hk^2` gives a larger 50-kb cliff drop than `B_smooth κ32` beyond seed noise in all seven regularisers (run-level Welch p = 0.0015–0.0081, recomputed 3 Dec 2026 from the same JSON). Against `B_hk p=1` the gain is resolved between runs under soft22 only (run-level Welch p = 0.014–0.015; hard p = 0.067–0.069; corrected 3 Dec 2026, first stated as all seven). Gemini's ratio (2.18–2.34×) is high; the reseed means give 1.75–1.94×. The drop is still below the real CtrA 3h drop (+1.29).
- **The overall ranking does not hold.** No model is resolved best on 81-blk or cliff6 in any regulariser. `B_hk^2` is resolved worse than both `B_smooth` models on SEC7 everywhere. Gemini's Table 3.4 ranking claims are not supported beyond the cliff drop.
- **The generated corrections need updating.** The "Review corrections (27 Nov 2026)" section in Gemini's Phase 13 doc reads `review_checks_20261127.json`, which uses the one-reseed scale. Items there that rely on it (the 81-blk claim for reseeded `p=1`, the hard-regulariser cliff gain) are superseded by this section. Regenerated on 29 Nov after the user's yes; see §8.

**Not done.**
- No new models, parameters or regularisers.
- No sym or DnaA reseeds.
- No change to Gemini's files.
- The contact maps (139 MB local, 62 MB Procida) stay in the project folder and are not committed.

## 8. Regeneration of the Phase 13 corrections with four seeds (29 Nov, after the user's yes)

**What changed.**
- `build_phase13_doc.py` now also reads `analysis/review_phase13_reseeds_20261127/results/reseed_scores_local_20261128.json` and `crossbuild_check_20261128.json`.
- Items 6–9 of the generated "Review corrections" section now use the four-seed results instead of the one-reseed scale:
  - **Item 6:** pooled SDs; no model resolved best on 81-blk; resolved counts 9/28, 11/28 and 16/28; the `f11` reseed was a low draw, and the "reseeded `p=1` beats every model" statement is withdrawn; the cross-build check.
  - **Item 7:** first stated that the `B_hk^2` vs `p=1` localization difference is resolved (+1.00 lu, pooled-replica p = 0.0009); corrected on 30 Nov (§9): not resolved with the run as the unit (p = 0.084). `p_R` is not resolved either.
  - **Item 8:** the cliff drop holds against `B_smooth κ32` in 7/7 regularisers (ratio of means 1.75–1.94×); no model is resolved best on cliff6. (Corrected 3 Dec 2026: against `B_hk p=1` it is resolved between runs in 4/7, soft22 only; item 8 of the generated section was regenerated.)
  - **Item 9:** the SEC7 loss is resolved against both `B_smooth` models.
- Two parentheticals in the original summary that pointed at the one-reseed scale now point at the four-seed results.
- New assertions check the facts these sentences rely on (for example the byte-identical seed-601 rerun, and that no model is resolved best on 81-blk or cliff6).

**Unchanged.**
- Items 1–5 and 10–13.
- Gemini's JSON, run scripts and tests.
- The C2 figure title was updated the same day (below).

**Backups.**
- Builder: `build_phase13_doc.py.pre_review_fix_20261129`.
- Doc: `results/PHASE13_doc.pre_review_fix_20261129.md`.
- Diffs:
  - `patches/phase13_build_phase13_doc_reseeds_20261129.diff` (incremental);
  - `patches/phase13_build_phase13_doc.diff` (cumulative from Gemini's original).

**Checks.** Phase 13 tests: 6/6 pass, including the byte-identical doc rebuild.

**C2 figure title (29 Nov, follow-up).**
- `plot_phase13_figures.py` C2 title now reads "seed SD, 4 seeds: 0.05–0.12": the pooled cliff-drop SD over the five plotted regularisers, read from `reseed_scores_local_20261128.json`. It replaces "one reseed: …".
- The figure was regenerated with the copy into Gemini's session folder disabled.
- Backups: `plot_phase13_figures.py.pre_review_fix_20261129` and `results/phase13_microscopic_closure_and_audit.{png,pdf}.pre_review_fix_20261129`.
- Diffs: `patches/phase13_plot_phase13_figures_reseeds_20261129.diff`; `phase13_plot_phase13_figures.diff` is now cumulative.
- Phase 13 tests: 6/6 pass.
- Unchanged: the C2 "2.18x / 2.28x smooth" labels (single-run ratios; the four-seed ratio of means is 1.75–1.94×, item 8) and the D1/D2 "16-rep seed noise" bands (Gemini's map-against-map values).

**CI.** Every GitHub Actions job since PR 20 fails before starting. GitHub's annotation: "The job was not started because recent account payments have failed or your spending limit needs to be increased." This is account billing, not code. The Python steps of `ci.yml`, `structural-benchmark.yml` and `fork-speed-feedback.yml` were run locally on `main` on 29 Nov and all pass (9, 26, 6, 8, 30 and 32 tests; both audit scripts exit 0). The `npm` deck build was not run.

## 9. Fixes from the code review of PRs 21–23 (30 Nov, after the user's yes)

A Claude code review of PRs 21–23 checked every §7 number against the result JSON and found three wrong statements and three minor issues. All fixed; backups `*.pre_review_fix_20261130`.

**Wrong statements (corrected in §7 and §8).**
- **`B_hk^2` vs `B_hk p=1` localization.** §7 and generated item 7 called the +1.00 lu difference resolved, from a Welch test on the 64 pooled replicas. That test treats replicas from the same run as independent. For `B_hk^2` the SD of the four run means is 1.8× the within-run SEM (0.80 vs 0.43 lu), so the pooled test understates the noise. A Welch test on the four run means gives t = 2.16, p = 0.084: **not resolved**. Finding 8b stands. The equal-κ contrasts against `B_smooth` hold at run level (p = 0.008–0.027). **Superseded 6 Dec (§10): with 16 runs per model the difference is resolved at run level (+1.04 lu, Holm p = 6e-6).**
- **Hard-pseudocount SDs.** "1–4× larger" was wrong: 2D10 is up to 6.8×, and armRL7 at `hard_eps5` is 0.6×. §7 now gives the range per metric.
- **81-blk best by mean.** `B_smooth κ26` is best in 5 regularisers, not 4.

**Minor.**
- `crossbuild_check_20261128.py`: the chance flag rate is 6.4% (|t| > 2, 15 dof), not 4.6%. 10/245 = 4.1% is below either.
- `score_reseeds_20261127.py`: docstring and a comment named the wrong output file and build; fixed. Ties in the best-model count are now split equally (27 tied combinations, all at `hard_eps5` 81-blk; `B_smooth κ26` fraction 0.517 → 0.503, `B_hk_no38` 0.108 → 0.122). New output field `run_level_welch_4runs_unadjusted`.

**Regenerated.** Both scoring JSONs and the cross-build JSON (no other values changed); the Phase 13 doc from `build_phase13_doc.py` (item 7 rewritten with new assertions: run-level p > 0.05 for `B_hk^2` vs `p=1`, < 0.05 for the three equal-κ contrasts). Phase 13 tests: 6/6 pass.

## 10. Hypothesis campaign with 16 runs per model (5–6 Dec, after the user's yes)

Our work. Brief, rules and code: [`analysis/review_phase13_campaign_20261205/`](../analysis/review_phase13_campaign_20261205/) (`BRIEF.md` §8 fixed the rules before any new run was scored). Results: `results/campaign_scores_20261205.json`; figures in `results/figures/`.

**Runs.** 117 new runs of Gemini's unchanged simulator, all exit 0: 12 new seeds for each of the 7 existing run types (Tier A, 84), 8 seeds for each of 4 new barrier profiles (Tier B, 32: `B_hk^p` with p = 1.5, 2.5, 3, and p = 2 with bin 38 removed), and one rerun of seed 601. With the 28 earlier runs, every Tier A model has 16 runs.

**Checks (verified).** The seed-601 rerun is byte-identical and scores identically; the 210 stored 13C values and the 980 reseed scores of 28 Nov are reproduced.

| | Hypothesis | Verdict | Key numbers |
|---|---|---|---|
| H1 | `B_hk^2` localizes more than `B_hk p=1` at equal κ | **Supported** | `z_R − z_L` +1.04 lu (95% CI 0.68 to 1.41, Holm p = 6e-6); `R_arm` +1.27 lu (0.86 to 1.69); `p_R` +2.4 pp (1.1 to 3.7). On the 12 new runs alone: +1.06 lu (0.65 to 1.46, Holm p = 5e-5) |
| H2 | Runs add no variance beyond the replicas | **Not falsified** | New runs, pooled over 11 sets: F(105, 1740) = 1.04 (`z_R − z_L`), 1.09 (`p_R`), 0.96 (`R_arm`); Holm p = 0.76 |
| H3 | The cliff drop is set by barrier mass at bin 38 | **Falsified as worded**; the within-family parts hold | (a) Drop rises with p in 7/7 regularisers (Spearman ρ ≈ 0.74), no reversal; it saturates above p = 2 (soft22 `w=0.04`: 0.37, 0.50, 0.55, 0.58, 0.55 for p = 1, 1.5, 2, 2.5, 3). (b) Removing bin 38 from `B_hk^2` removes all of its excess over `B_hk_no38`: fraction 1.07 (CI 1.02 to 1.12) under soft22, 1.01 (0.94 to 1.09) under hard. (c) `B_smooth κ26` has almost no mass at bin 38 yet drops 0.27 against 0.12 for `B_hk_no38`, resolved in 7/7 |
| H4 | Per-run RMS is biased upward by sampling noise | **Not supported** | The 1/n term is resolved positive in 0 of 210 cells (42 per model). Example: 81-blk RMS of `B_hk p=1` (soft22 `w=0`) is 2.165 per run and 2.136 with 16 runs pooled. One best-model change in 42 metric × regulariser cells |
| H5 | No model is best on 81-blk | **Supported** | Best minus second unresolved in 7/7 (p = 0.15–0.87); minimum detectable difference 0.03–0.13. The leader changes with the regulariser (`B_hk p=1` in 3, `B_hk_no38` in 4) |
| H6 | `B_hk^2` is worse than both `B_smooth` models on SEC7 | **Holds** | 14/14 cells resolved; differences +0.16 to +0.47 |

**What changes in this review.**

- **Localization (§7 row 8b, §9, generated item 7).** The 30 Nov correction said that `B_hk^2` vs `B_hk p=1` is not resolved (run-level p = 0.084 with four runs) and that the pooled-replica test understates the noise. With 16 runs the difference **is resolved** at run level, and it is the same size as first reported (+1.0 lu). The reason given on 30 Nov does not hold up either: runs add no measurable variance beyond the replicas (H2; nested ANOVA run effect for this pair F(30, 480) = 1.39, p = 0.084, σ²_run = 0.07 against σ²_rep = 2.9). The four-run test was simply underpowered. Finding 8b is withdrawn; the caution of using the run as the unit was reasonable but turned out not to matter.
- **Cliff drop.** Within the `B_hk` family the drop is controlled by bin 38: it grows with the exponent and vanishes when bin 38 is removed. Across families the bin-38 share does not predict it: a smooth barrier with almost no mass at bin 38 still produces a drop. "Set by barrier mass at bin 38" is therefore too strong; "bin 38 accounts for the extra drop of `B_hk^2` over the same profile without it" is what the runs show. This wording correction was recorded in the brief before scoring (BRIEF §8.3).
- **Ranking.** Unchanged: no model is best on 81-blk; `B_hk^2` is worse on SEC7.

**Limits.** H3(a) changes the whole profile with p, not only bin 38 (Tier C, which separates the two, was not run). H4's confidence intervals are approximate because the pooled subsets share runs. Hard regularisers have unequal SDs between models; Welch tests are used throughout. Gemini's generated Phase 13 item 7 was regenerated on 6 Dec after a yes: it now reports the 16-run result from `campaign_scores_20261205.json` with new assertions, and keeps the four-run numbers as history (builder backup `build_phase13_doc.py.pre_campaign_20261206`; patch `analysis/carbon_review_phase11_13_20261127/patches/phase13_build_phase13_doc_campaign_20261206.diff`; Phase 13 tests 6/6 pass).
