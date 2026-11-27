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

1. **Run reseeds** (not done; needs the user's yes). Two or three reseeds each of `B_hk p=1`, `B_hk^2` and `B_smooth` at `L = 46.8` would give a score-level noise SD instead of one draw. Each run is 16 replicas × 200 configs, 5–9 minutes locally going by the 13C file times; Procida is also possible.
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
