# Verification scripts and patches for the review of Gemini's Phases 11–13

This folder supports two review docs:
- `docs/CARBON_REVIEW_PHASE11_12_20261126.md`;
- `docs/CARBON_REVIEW_PHASE13_20261127.md`.

It was written and run on 26–27 Nov 2026 by our review, not by Gemini.

Gemini's Phase 11–13 code, data, 3D runs and docs are **not included**. They live untracked in the local project folders:
- `analysis/phase11_quantitative_3d_and_unified_kinetics_20261124/`;
- `analysis/phase12_microscopic_sphase_and_cliff_3d_20261126/`;
- `analysis/phase13_microscopic_closure_and_audit_20261126/`.

The scripts here were run from inside those folders. They import Gemini's modules and read Gemini's stored outputs, so they do not run from this repository alone. The JSON files are the outputs they produced.

## Check scripts

- **`phase11/review_checks_20261126.py`** writes `review_checks_20261126.json`. It computes:
  - dSMC7 seed noise (one model, two Δsmc runs);
  - n_eff per replica, from the between-replica variance of `p_right`.

  The other Phase 11 corrections (strain-law chirality, the near-degenerate Stage 1 points, the phantom span, the 11B grid edge) are computed in Gemini's doc builder from Gemini's stored JSON; see `patches/phase11_build_phase11_doc.diff`.
- **`phase12/review_checks_20261126.py`** writes `review_checks_20261126.json`. It first asserts that it reproduces Gemini's stored 12A and 12C values, then computes:
  - the zero-change null;
  - the hard-pseudocount and `w_bg` sweeps;
  - EV vs phantom tests;
  - ForkAbsorb vs pulse;
  - the 12A near-equivalent points.
- **`phase13/review_checks_20261127.py`** writes `review_checks_20261127.json`. It first asserts that it reproduces 210 stored 13C scores, then computes:
  - the score-level reseed scale at L = 46.8;
  - the denominator effect for `B_hk^2`;
  - per-regulariser rankings;
  - the same-κ `B_smooth` control;
  - the 13A calibration ties.

All three run in seconds to a few minutes. None reruns a simulation.

## Patches (`patches/`)

These are our edits to Gemini's files, made on 26 Nov after the user approved the fixes. Each is a unified diff from the backup `*.pre_review_fix_20261126` to the edited file.

- `phase12_run_phase12c_fwd_3d_analysis_210m_fix.diff`: the code bug fix. The DnaA 210m rows were scored against the 270m cliff. It changed four stored 12C values.
- `phase11_build_phase11_doc.diff` and `phase12_build_phase12_doc.diff`: generated "Review corrections" sections and reworded claims in the doc builders.
- `phase11_plot_phase11_figures.diff` and `phase12_plot_phase12_figures.diff`: corrected figure titles.

Made on 27 Nov after the user approved correcting the Phase 13 doc (backups `*.pre_review_fix_20261127`; see §6 of `docs/CARBON_REVIEW_PHASE13_20261127.md`):
- `phase13_build_phase13_doc.diff`: a generated "Review corrections (27 Nov 2026)" section that reads `review_checks_20261127.json`, reworded claims, and Table 3.4 extended to all seven regularisers and `B_smooth κ26`.
- `phase13_plot_phase13_figures.diff`: corrected figure titles; the C2 title reads the reseed scale from `review_checks_20261127.json`.

Made on 29 Nov after the user approved regenerating the Phase 13 corrections with the four-seed reseeds (backup `*.pre_review_fix_20261129`; see §8 of `docs/CARBON_REVIEW_PHASE13_20261127.md`):
- `phase13_build_phase13_doc_reseeds_20261129.diff`: items 6–9 of the generated corrections read `analysis/review_phase13_reseeds_20261127/results/`. `phase13_build_phase13_doc.diff` is now cumulative from Gemini's original.
- `phase13_plot_phase13_figures_reseeds_20261129.diff`: C2 title reads the four-seed cliff-drop SD. `phase13_plot_phase13_figures.diff` is now cumulative.

Made on 30 Nov after the user approved the fixes from the code review of PRs 21–23 (backup `*.pre_review_fix_20261130`; see §9 of `docs/CARBON_REVIEW_PHASE13_20261127.md`):
- `phase13_build_phase13_doc_localization_20261130.diff`: item 7 tests the `B_hk^2` vs `B_hk p=1` localization with the run as the unit (Welch on four run means, not resolved) and adds run-level p-values for the equal-`κ` contrasts. `phase13_build_phase13_doc.diff` is now cumulative from Gemini's original.
