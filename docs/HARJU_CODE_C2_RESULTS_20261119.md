# C2 results: protocol validated; "no mechanics" truth from t = 0 energies fails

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
