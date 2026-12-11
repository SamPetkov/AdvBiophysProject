# C2 results: the authors' inference creates the fork-local pattern from no-mechanics data

**Update, 19 Nov evening.** Options A and B below were both run (section "C2-A and C2-B"). Both give an answer. The first attempt (t = 0 energies on a replicating chromosome) remains documented as a failed truth.

19 November 2026. Code is in [`analysis/harju_code_c2_20261119/`](../analysis/harju_code_c2_20261119/). Runs: Procida `~/harju_c2/runs/` (not copied). Readout: `results/c2_readout.json`.

## Design (declared before running; `c2_prepare.py`)

**Truth runs.** The authors' `ChromMaxEnt4D` with Hi-C learning off:
- Hi-C energies = their **t = 0** converged energies, meant to be "no fork-local mechanics";
- forks: the measured spread (30 threads; 30 min centred on their fork; 45 min fit median), or one sharp fork (null);
- sister-ori separation learned to the microscopy target.

The contacts of rounds 30–59 form the synthetic Hi-C.

**Inference runs.** Their procedure (Hi-C learning 0.05, their cap), single fork at their published position, **cold start from the same t = 0 energies**, 1e9 burn-in + 120 × 2e7 moves, separation learned.
- Targets: synthetic spread (the test), synthetic single fork (null), and the **real** maps (protocol validation).

## Results (40 kb; last window | previous window)

| Run | Fit (RMS log, last 40 rounds) | Near − far R | Near − far L | Behind − far R | Behind − far L |
|---|---|---|---|---|---|
| Published 30 min | — | −0.9 | −3.1 | +12.3 | +10.4 |
| **`inf_real_30`** (validation) | **0.122 ± 0.035** | −0.2 \| −1.7 | −5.2 \| −1.8 | +11.1 \| +11.9 | +8.8 \| +9.7 |
| Published 45 min | — | −7.0 | −3.9 | +3.3 | +8.3 |
| **`inf_real_45`** (validation) | **0.144 ± 0.041** | −4.8 \| −7.1 | −2.4 \| −2.3 | +5.3 \| +1.8 | +7.8 \| +7.3 |
| `fwd_single_30` (truth, vs real map) | 2.43 | −54.3 | −44.7 | −78.6 | −84.1 |
| `fwd_spread_30` (truth) | 2.15 | −26.6 | −11.9 | −82.2 | −78.7 |
| `fwd_spread_45` (truth) | 1.95 | −33.8 | −25.0 | −85.4 | −87.7 |
| `inf_single_30` (null) | 1.21 ± 0.13, still falling | −16.7 | −13.8 | −26.2 | −26.8 |
| `inf_spread_30` (test) | 1.05 ± 0.10, still falling | −12.3 | −16.8 | −2.9 | −8.3 |
| `inf_spread_45` (test) | 0.93 ± 0.06, still falling | −3.6 | +8.9 | −10.5 | −2.4 |

## What this shows

1. **The cold-start protocol is validated.**
   - From the t = 0 energies, with no knowledge of the real pattern, the authors' inference on the real 30- and 45-min maps reproduces the published contrasts within about 2 pp (one 45-min window: 3.5 pp).
   - It fits well (0.12–0.14) and settles (slope ≤ 0.0007 per round).
   - This contrasts with Gemini's C2, whose protocol failed this check.
2. **"t = 0 energies on a replicating chromosome" is not a neutral, no-mechanics truth. It collapses the replicated DNA.**
   - The truth runs give extension behind the fork of −79 to −88 % relative to t = 0, against +8 to +12 % in the data. Their contact maps are far from real Hi-C (RMS log error 1.9–2.4, about 7–10× in contacts).
   - Cause (believed, from the code): the interaction energy applies to any two monomers on the same lattice site, **including across sister copies** (`delta_E_other` sums over `locations` and `locations_lin`). Energies fitted to one copy at t = 0 are net attractive, so doubling the DNA over-attracts the replicated arc.
   - Gemini's notes describe the same collapse ("droplet trap", ori separation 0.57).
3. **So C2 as designed gives no answer about the fork-spread artefact.**
   - The inference cannot fit the unrealistic synthetic maps: errors 0.9–1.2, still changing after 120 rounds.
   - Their bands reflect that failure, not the artefact.

## What a valid C2 needs (decision required)

The truth must be a realistic no-mechanics replicating chromosome. Options:

- **A.** The authors' model as truth, with sister–sister (trans) interaction energies switched off, so each copy keeps the t = 0 organisation. This changes their energy function for the truth only.
- **B.** An independent no-mechanics polymer as truth: our Gaussian population layer (fork spread, copy number, cohesion), with a single-fork synthetic map as the null, analysed by the authors' inference.
  - This is cheap; the Layer B maps already exist.
  - Its contact-vs-distance shape differs from real Hi-C, but the spread-minus-null difference isolates the artefact.
- **C.** Skip a synthetic truth. C1 already tests fork spread inside the authors' inference on the real data.


## C2-A and C2-B (run 19 Nov, after "explore both directions")

**Truths.**
- **A.** The authors' model with t = 0 energies and **no sister–sister interaction energy**, applied in the truth runs only (`c1_make.py`, `C1_NO_TRANS=1`).
  - Contacts are still counted, and parent DNA keeps its energies with both sisters.
  - Ori separation is learned to the microscopy target. Rounds 30–59 form the target.
- **B.** Our Gaussian population layer, with no mechanics, all cells replicating and cohesion τ = (2, 25) min, converted to the authors' input format.

**Fork models.**
- *spread*: the measured spread, centred on the authors' fork at 30 min, at the fit median (= their fork) at 45 min.
- *single*: one sharp fork at their position. This is the null.

**Inference.** The authors' unmodified model with their single fork, as in the validated `inf_real` runs: cold start from t = 0 energies, Hi-C learning 0.05, 120 × 2e7 moves.

**Realism and fit (near-diagonal RMS log error, mean of the last 40 rounds).**

| | Truth vs real map | Inference vs its target |
|---|---|---|
| A | 0.31–0.41 (first attempt: 1.9–2.4) | 0.04–0.10 |
| B | — | 0.17–0.19 |
| Real-map validation | — | 0.12–0.14 |

**40-kb contrasts, pp: last window (previous window), right / left.**

| Run | Near − far | Behind − far |
|---|---|---|
| Truth A, spread 30 (no inference) | +0.7 (+1.5) / +1.7 (+2.6) | +2.9 (+2.4) / +1.7 (+3.0) |
| **A, spread 30** | **−5.2 (−3.6) / −5.6 (−5.9)** | **+4.1 (+4.6) / +4.6 (+2.9)** |
| A, single 30 (null) | −0.1 (+3.5) / +0.6 (−0.3) | +0.4 (+3.3) / +1.9 (+2.0) |
| **B, spread 30** | **−6.3 (−3.1) / −7.9 (−7.8)** | **+4.2 (+7.8) / +4.5 (+2.4)** |
| B, single 30 (null) | −2.2 (+0.8) / −3.5 (−3.6) | +2.0 (+1.5) / +1.2 (−0.3) |
| Real map, same protocol (`inf_real_30`) | −0.2 (−1.7) / −5.2 (−1.8) | +11.1 (+11.9) / +8.8 (+9.7) |
| Published 30 min | −0.9 / −3.1 | +12.3 / +10.4 |
| Truth A, spread 45 (no inference) | +3.0 (+5.1) / +1.9 (+4.2) | +0.6 (−0.3) / +1.2 (+1.4) |
| **A, spread 45** | **−1.9 (−0.2) / −2.4 (−4.0)** | **+4.0 (+5.2) / +3.8 (+4.4)** |
| A, single 45 (null) | +4.7 (+3.2) / +4.0 (+3.8) | +1.4 (+1.0) / +1.7 (+1.8) |
| **B, spread 45** | **−5.2 (−4.9) / −9.7 (−6.7)** | **+3.6 (+2.7) / +0.3 (+2.5)** |
| B, single 45 (null) | −0.3 (−1.1) / −3.2 (−3.1) | −1.5 (−1.5) / −1.3 (−2.4) |
| Real map, same protocol (`inf_real_45`) | −4.8 (−7.1) / −2.4 (−2.3) | +5.3 (+1.8) / +7.8 (+7.3) |
| Published 45 min | −7.0 / −3.9 | +3.3 / +8.3 |

### What this shows

1. **The pattern appears from no-mechanics data.**
   - The authors' single-fork inference, applied to no-mechanics Hi-C with the measured fork spread, **produces compaction ahead of the fork and extension behind it**.
   - The truth itself has neither: truth A shows near − far +0.7 to +3.0 pp.
   - This holds with two independent truths (their own model and a Gaussian polymer) and at both times.
2. **Size, relative to the single-fork null.**
   - Near − far: A −5.1 / −6.2 (30 min) and −6.6 / −6.4 (45 min); B −4.1 / −4.4 and −4.9 / −6.5 pp.
   - Behind − far: A +3.7 / +2.7 and +2.6 / +2.1; B +2.2 / +3.3 and +5.1 / +1.6 pp.
3. **Compared with the real data analysed the same way.**
   - **Compaction ahead:** the artefact is as large as the real signal or larger. Real minus null: −0.1 / −5.8 at 30 min, −9.5 / −6.4 at 45 min. This is about 70–100 % at 45 min, and more than the real signal on the 30-min right arm.
   - **Extension behind:** the artefact accounts for **34–67 % (truth A)** and **21–48 % (truth B)**, with one B value at 131 % (45 min, right arm). Real minus null: +10.7 / +6.9 at 30 min, +3.9 / +6.1 at 45 min.
4. **This agrees with C1 from the other direction.** Adding the spread to the inference removes the pattern from real data. Adding the spread to no-mechanics data creates it.

### Caveats

- **What "no mechanics" means here:**
  - In A it is "t = 0 energies, no sister–sister energy". This is a declared change to the truth model only, and its maps differ from the real ones (RMS log error 0.31–0.41).
  - In B it is a Gaussian polymer, which the authors' model fits less well (0.17–0.19).
- **The nulls are not zero:** e.g. A single 45 gives near − far +4.7 / +4.0. The artefact is therefore stated relative to the null.
- **Noise:** single contrasts differ by 2–4 pp between windows, and each condition is a single run.
- **Coverage:** only 30 and 45 min, with all cells replicating.
