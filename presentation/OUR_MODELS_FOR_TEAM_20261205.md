---
title: "Our models in one place, and how they meet yours"
subtitle: "For the call on 6 December 2026 · Harju et al., bioRxiv 10.1101/2025.04.03.647011"
geometry: margin=1.7cm
fontsize: 10pt
---

## Three results to take away

1. **The fork-local pattern may be largely an inference artefact.**
   - We ran the authors' own inference code (`ChromMaxEnt4D`, on the Procida cluster, Nov 2026).
   - **No mechanics:** Hi-C simulated *without any fork mechanics*, but with forks spread across cells as measured, still comes out of their single-fork inference with compaction ahead (−4 to −7 pp) and extension behind (+2 to +5 pp).
   - **Real data:** when the inference is told about the fork spread, the 45-min compaction ahead drops from −7.0 / −3.9 to between −1.9 and +0.8 pp.
   - **Caveats:** single runs, 2–4 pp noise between windows. At 30 min the result depends on where the forks are placed, which the data do not settle.
   - **Material:** video **V2**, and in `docs/`:
     - `HARJU_CODE_C1_RESULTS_20261118.md`
     - `HARJU_CODE_C2_RESULTS_20261119.md`
2. **Supercoiling ahead of the fork acts over too short a range unless domains are about 100 kb or more.** The measured dip ahead of the fork extends over about 85–165 kb.
   - **Your steady-state model:** its range is the domain size, 10 kb.
   - **Gemini's diffusion model, as we corrected it:** about 2 kb.
   - **Our signed-σ 1D model:** reached the band 25–105 kb ahead only with closed barriers every 200 kb, and its declared calibration protocol failed.
   - **Material:** `analysis/review_teammate_supercoiling_20261205/TEAM_NOTE_supercoiling_model.pdf`.
3. **No single molecular mechanism we tried reproduces the amplitude, sign and range together.** The table below gives each attempt and its verdict.

## Your slides, mechanism by mechanism

| Your slide | What we tested | What came out |
|---|---|---|
| 4. Springs: −10 % ahead (100 kb), +10 % behind (600 kb) | The authors' inference with the measured fork spread (C1/C2) | Ahead: the artefact is as large as the signal. Behind: 21–67 % is artefact (one run 131 %), and 30 min depends on fork placement |
| 5. Plectonemes (positive σ ahead) | Your model (checked); our signed-σ 1D model; exact sign symmetry | Range about 10 kb, not about 100 kb. With a consistent baseline, positive supercoils first *extend* the DNA, until σ passes \|σ₀\|. Extension depends on \|ΔLk\|, not its sign (our derivation) |
| 6. Precatenanes (twist behind) | M1: relaxed behind the fork, restored by gyrase | Indistinguishable from fork spread alone |
| 7. NAP eviction (GapR and others) | Recruitment kinetics; collective capture; explicit loops; 1D GapR/SMC model; M2 eviction with slow reloading | Occupancy changes 0.70–0.84 pp (occupancy, not geometry). Capture gives −1.5 pp, explicit loops −0.3 pp; observed −5.5 / −2.7 pp. 1D GapR model failed. M2 equals no mechanics on held-out data (3.16 vs 3.17 pp) |
| 8. Topoisomerase | Gyrase set point inside the models above | No separate test that resolves it |
| 3. Loop extrusion (MD) | Gemini's loop-extrusion barrier models (Phases 10–13), reviewed by us; a 116-run retest is running tonight | The ranking did not hold up. One effect holds: a sharper drop at the 50-kb barrier. Final numbers after tonight's runs |

## All model families (status as recorded)

- **Strongest:**
  - *The authors' code with the fork spread (C1/C2):* the pattern is removed by the spread, and created from no mechanics.
- **Failed:**
  - collective capture;
  - explicit loop readout;
  - 1D GapR/SMC supercoiling;
  - the signed-σ 1D calibration.
- **Inconclusive:**
  - recruitment kinetics (occupancy, not extension);
  - closed-domain 3D rod sampling (sampling did not converge);
  - fork mechanisms M1–M3 (not distinguishable from no mechanics).
- **Proven, conditional on the model:**
  - mean distance is symmetric in the sign of supercoiling;
  - the cancellation inequality (adding positive ΔLk to a negative domain first extends it).
- **Gemini's phases 1–22**, reviewed by us: headline claims mostly not supported. The details are in the review docs in `docs/CARBON_REVIEW_*.md`.

## Proposed theory + simulation slides (2–3 of the 6)

1. **"What does the data say near the fork?"** (keep your slide 4)
   - Show the 40-kb distance vs t = 0, the −5 % ahead and +10 % behind, and the MD springs.
2. **"Can supercoiling explain the compaction ahead?"**
   - Your model, with video **V1**: right order of magnitude, but only for a narrow gyrase/fork ratio.
   - Its range is the domain size (~10 kb), while the measured dip ahead spans ~100 kb.
3. **"Is the signal mechanical at all?"**
   - Video **V2**: forks spread across cells create the pattern in the authors' own inference.
   - Conclusion: mechanisms must be judged on what remains.

**Videos** (all in `presentation/videos_20261205/`; mp4, 1440×810, 24 fps):

- **V2** `V2_fork_spread_artefact.mp4` (21 s).
- **V1** `V1_supercoiling_domains.mp4` (21 s): their mechanism with corrected sampling, against the measured 45-min profile.
