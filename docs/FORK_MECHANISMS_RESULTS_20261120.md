# Fork-region mechanisms: results (Stage 1 and Stage 2)

20 November 2026. Executes the approved [brief](FORK_MECHANISMS_BRIEF_20261120.md).

> **Correction, 23 Nov 2026** ([round-4 review](CARBON_REVIEW_ROUND4_20261123.md)).
>
> **The gain *a* = 0.44 is not a non-replicating cell fraction.** Two independent pieces of evidence rule out that reading:
> - Matched genomic-DNA sequencing in GSE45966: at 45 min the ori/ter ratio is 1.99, so at least about 93 % of cells have replicated oriC.
> - The 45-min Hi-C column sums themselves: ori/ter is 1.60, above the 1 + *a* = 1.44 that a 56 % non-replicating fraction allows.
>
> **What *a* < 1 does do.** In the synthetic truths it is implemented as a cell mixture. That makes the truth's copy-number marginals match the Hi-C column sums.
> - Read "T1 + gain" below as **no mechanics with Hi-C-matched coverage**, not as a population fraction.
> - The Hi-C-vs-gDNA difference is a smooth ori-to-ter gradient of about 15 % between the t = 0 Hi-C sample and all later samples.
>
> **Stage 1 rests on the same column sums.** If every synthetic map is balanced to the real marginals, the T1 variants score alike (held out 0.164 / 0.162 / 0.161). So Stage 1 cannot separate coverage from mechanics by itself.
>
> **Unchanged:** the Stage 2 verdict, "not distinguishable from no mechanics".
>
> Wording below that calls *a* a non-replicating fraction is kept for the record and marked [superseded]. Code: `analysis/fork_mechanisms_20261120/`, `analysis/physical_model_20261117/physics.py` (`lam_M1`, `lam_M2`).

## Verdict

- **Pre-declared outcome: "not distinguishable from no mechanics with these data".**
  - Every candidate fails at least one acceptance criterion.
  - Best mechanism: M2 (NAP/GapR eviction with slow reloading, κ = −0.4). At 45 min, the time not used for calibration, it scores the same as the no-mechanics baseline (held-out RMS 3.16 vs 3.17 pp).
  - Against plain fork spread (T1), M2 improves the held-out RMS by 1.7 pp. That is below the 2.2-pp noise between windows.
- **No-mechanics baseline that fits best:** fork spread plus the coverage-measured gain *a* = 0.44. In the model, 44 % of cells replicate with the measured fork spread and 56 % do not [superseded: *a* acts as a Hi-C coverage match, not a cell fraction; see correction above]. *a* comes from the Hi-C column sums (copy number), not from contacts. Results:
  - Stage 1: best held-out score.
  - Stage 2: under the authors' inference, it reproduces the real 45-min extension behind the fork within about 3 pp.
- **What is left unexplained:** at 30 min the real extension behind the fork exceeds every no-mechanics truth:
  - by about 2.5–4.5 pp at 40 kb and 6.5–7 pp at 80 kb (T1 + gain, two-window means);
  - this is above the 2–3 pp window noise on most of these contrasts (left arm at 40 kb: 2.6 pp, on the edge).
  - M2 closes most of it, but 30 min is the time its κ was chosen on.
- **GapR:** M2 with GapR as the evicted protein is one reading of this 30-min residual. These data cannot separate it from the coverage effect. See "What would separate them".

## Stage 1: contact-space screen (local)

**Method**
- **Synthetic maps:** population Hi-C from the Gaussian layer, with the measured fork spread, sister cohesion τ = (2, 25) min and one candidate λ behind the fork, passed through the authors' SI §2.1 normalisation.
- **Score:** RMS over contrasts of (L_real − L_syn).
  - L = log contact ratio at window pairs (i ± d).
  - Contrasts: near/behind/behind_near minus far, both arms, d = 20/40/80 kb.
- **Calibration:** 30 min, 40 kb. **Held out:** 45 min, and the 20/80-kb scales.
- **Noise floor:** right-minus-left arm differences of the real contrasts, **0.153**.

**Results**, as log-ratio RMS; lower is better. The best held-out score is in bold.

| Candidate | Free parameters | Calibration | Held out |
|---|---|---|---|
| T1, no mechanics, *a* = 1 | 0 | 0.366 | 0.311 |
| **T1 + coverage gain *a* = 0.44** | 0 (*a* from coverage) | 0.152 | **0.193** |
| N1, Harju Eq. 5 | 0 | 0.322 | 0.281 |
| M1, gyrase τ_g = 1–100 min | 1 | 0.336–0.366 | 0.290–0.310 |
| M2, κ = −0.4 / −0.6 / −0.8 | 1 | 0.153 / 0.055 / 0.091 | 0.227 / 0.252 / 0.311 |
| M3, cohesion × 0.1 / × 0.03 | 1 | 0.235 / 0.236 | 0.222 / 0.223 |
| M2 + gain, κ = −0.1 / −0.2 / −0.4 | 1 (+ *a*) | 0.117 / 0.083 / 0.044 | 0.197 / 0.208 / 0.242 |

**Reading**
- **M1** (supercoiling relaxed behind the fork, restored by gyrase) is indistinguishable from T1. The Joyeux compaction map gives λ changes too small to matter.
- **M2 and M3 at *a* = 1** can match the 30-min calibration set. They do not generalise: held-out stays at ≥ 0.22.
- **Adding M2 on top of the gain** improves calibration and worsens held-out as κ grows. That is overfitting.
- The M2/M3 and M2-κ grids were extended once, in a declared second round. Round 1 left their best values at the grid edges.

## Stage 2: the authors' inference (Procida)

**Setup**
- Synthetic Hi-C from two truths:
  - `infM_T1gain` (T1 + gain *a* = 0.438);
  - `infM_M2k04` (M2 κ = −0.4, *a* = 1).
- Both were converted to the authors' input format (`stage2_prepare.py`) and analysed with the validated C2-B pipeline:
  - unmodified `ChromMaxEnt4D` with their single fork;
  - cold start from t = 0 energies, learning rate 0.05, 120 × 2e7 moves.
- References from C2:
  - `infB_spread` (T1, *a* = 1);
  - `infB_single` (single-fork null);
  - `inf_real` (real maps, same protocol).
- Jobs 68933–68936, 120 rounds each, all converged (|ΔE| last round ≤ 4e-4).

**40-kb contrasts, pp: last window (previous window), right / left**

| Run | Near − far, 30 min | Behind − far, 30 min | Near − far, 45 min | Behind − far, 45 min |
|---|---|---|---|---|
| Real map (`inf_real`) | −0.2 (−1.7) / −5.2 (−1.8) | **+11.1 (+11.9) / +8.8 (+9.7)** | −4.8 (−7.1) / −2.4 (−2.3) | **+5.3 (+1.8) / +7.8 (+7.3)** |
| Null (B, single fork) | −2.2 (+0.7) / −3.5 (−3.6) | +2.0 (+1.4) / +1.2 (−0.3) | −0.3 (−1.1) / −3.2 (−3.1) | −1.5 (−1.5) / −1.3 (−2.4) |
| T1, *a* = 1 (C2-B) | −6.3 (−3.1) / −7.9 (−7.8) | +4.2 (+7.8) / +4.5 (+2.4) | −5.2 (−4.9) / −9.7 (−6.7) | +3.6 (+2.7) / +0.3 (+2.5) |
| T1 + gain *a* = 0.44 | −5.2 (−4.2) / −5.4 (−5.2) | +6.6 (+7.8) / +6.3 (+7.1) | −1.1 (−2.7) / −4.4 (−3.7) | +6.9 (+5.4) / +6.0 (+3.8) |
| M2, κ = −0.4 | −3.4 (−2.9) / −3.8 (−4.2) | +8.5 (+9.5) / +7.3 (+8.3) | −1.7 (−2.4) / −6.5 (−5.8) | +5.5 (+7.2) / +5.9 (+3.4) |

80 kb, 30 min, behind − far:
- real: +15.3 (+15.6) / +13.2 (+14.6);
- M2: +10.0 (+10.7) / +9.3 (+10.9);
- T1 + gain: +8.2 (+8.4) / +7.3 (+7.5);
- T1: +3.9 (+9.2) / +4.7 (+4.8).

**Scores against the real-map run**
- The score is RMS over contrasts of (real − candidate), pp.
- Each contrast is the mean of its two windows.
- Contrasts: near/behind/behind_near minus far, 20/40/80 kb, both arms.

| Truth | Calibration (30 min, 40 kb; n = 6) | Held out, all (n = 30) | Held out, behind only (n = 20) | 45 min only (n = 18) | 30 min, 20 + 80 kb (n = 12) |
|---|---|---|---|---|---|
| Null (single fork) | 8.32 | 7.82 | 9.28 | 6.93 | 9.00 |
| T1, *a* = 1 | 4.98 | 4.66 | 5.01 | 4.07 | 5.42 |
| T1 + gain *a* = 0.44 | 2.96 | 3.44 | 3.37 | 3.17 | 3.81 |
| M2, κ = −0.4 | 1.63 | 2.96 | 2.69 | 3.16 | 2.63 |
| C2-A (their model without sister–sister energy, fork spread) | 5.37 | 4.80 | 5.33 | 2.73 | 6.81 |

**Noise** (real-map run, held-out set)
- Window-to-window RMS difference: 2.16 pp.
- Right-minus-left RMS difference: 3.07 pp.
- Each condition is a single run, so run-to-run spread is not measured. The window difference is a lower bound on it.

**Fit to own target** (near-diagonal RMS log error, last 40 rounds; 30 / 45 min):
- real 0.122 / 0.144;
- T1 0.169 / 0.179;
- T1 + gain 0.140 / 0.161;
- M2 0.124 / 0.168.

## Acceptance (as pre-declared in the brief)

| Criterion | M2, κ = −0.4 | T1 + gain |
|---|---|---|
| Reproduces the real extension behind at held-out times, within 2–3 pp | **Borderline yes.** 45 min, 40 kb, two-window means: −2.8 / +2.9 pp. Held-out behind-only RMS 2.69 | **Borderline yes.** −2.6 / +2.7 pp. Held-out behind-only RMS 3.37 |
| Near band stays at the artefact level | Yes | Yes |
| At most 2 free parameters | Yes: 1 (κ). τ_off = 110 min is fixed from FRAP | Yes: 0 fitted to contacts |
| Beats T1 on held-out data by more than the noise | **No.** Against T1 (*a* = 1): 4.66 → 2.96 (Δ 1.7 pp; behind only Δ 2.3 pp), against 2.2 pp window noise. Against T1 + gain: 3.44 → 2.96 (Δ 0.5 pp). At 45 min: 3.16 vs 3.17 | — (it is the baseline) |

## What this does and does not show

**Shown (verified by the runs above)**
- Under the authors' own inference, a no-mechanics truth with:
  - the measured fork spread, and
  - the coverage-measured non-replicating fraction [superseded: read as the Hi-C-matched coverage]

  produces an extension behind the fork of +6–8 pp at 30 min and +4–7 pp at 45 min (40 kb, single windows). It also produces compaction ahead.
- The real 45-min values are reproduced within about 3 pp. The gain adds about 1–3.5 pp of extension behind compared with C2-B (*a* = 1).
- None of the behind-fork mechanisms tested beats this baseline at a time not used for calibration.

**Not shown**
- That mechanics are absent: the 30-min residual (2.5–4.5 pp at 40 kb, 6.5–7 pp at 80 kb) is real at the window-noise level and is not explained by any no-mechanics truth.
- That M2 is the cause of that residual. Its κ was chosen on 30-min data, and the 30-min 20/80-kb contrasts come from the same maps. They are not independent of the calibration.

**Caveats**
- **Interpretation of *a* < 1.** [Resolved 23 Nov: not a non-replicating fraction; see correction above.] The truths model it as a non-replicating cell fraction (`population.py`). It could instead reflect a lower read gain from replicated DNA. These were not separated. Independent check, not done here: the fraction of cells with two ori foci at 30/45 min in the authors' imaging. Their SI shows 15–50 % at 10 min.
- **Truth shape.** The Gaussian truths mostly fit the authors' model less well than the real maps do (0.14–0.18, one run 0.12, vs 0.12–0.14), so part of the residual may come from that construction.
- **Not run in Stage 2:**
  - M2 + gain (Stage 1 flagged it as overfitting);
  - 60 min (needs a validation run first);
  - 10 min (outside the brief's scope).

## What would separate them

- **Non-replicating fraction vs read gain:** count the ori foci per cell at 30/45 min (imaging), or measure DNA content by flow cytometry, in the same synchrony.
- **M2 (NAP/GapR eviction) vs coverage:** Hi-C time courses in ΔgapR or HU-depleted cells. M2 predicts that the 30-min residual extension behind the fork changes; the coverage effect does not. No such data were found in our literature ledger. This is a proposal for experimentalists.
- **GapR position relative to forks:** the GapR ChIP-seq (Guo 2018, GEO GSE100657) could show it. Downloading it needs a yes.
