---
title: "Supercoiling-compaction model: reproduction and checks"
subtitle: "Review of *Biophysics.pdf* (Eqs. 1–20), 5 December 2026"
geometry: margin=1.8cm
fontsize: 10pt
---

This note checks the supercoiling model in *Biophysics.pdf*. It uses only the PDF's own equations and parameter table. The measured profile comes from the authors' deposited model means.

- **Code:** `analysis/review_teammate_supercoiling_20261205/` (`check_model.py`, `audit_t1_t2.py`).
- **Numbers:** `results/teammate_model_audit.json`.
- **Figure:** `results/fig_teammate_supercoiling_audit.pdf`.

## What reproduces

- **The 2.1 % reproduces.** It is the 40-kb window that starts at the fork, with σ\* = 0.0021. That needs ρ = k_z/k_g ≈ 0.41.
- **ρ is the open input.** The PDF does not give k_z or k_g, so please state ρ and its source.
- **The equations hold.** The loop free energy, its minimum (Eq. 11) and the window formula (Eq. 20) check out.

## Four problems

1. **ρ decides everything** (Fig. a).
   - Eq. 4 gives σ\* ≤ 0 for ρ ≤ 0.40. Its own premise (positive σ, Topo I off) then fails.
   - Above that, the window at the fork ranges from −1 % to −6 % for ρ = 0.41–0.95.
2. **The remaining-domain distribution (Eqs. 17–18) should be exponential, not E₁.**
   - Take domain boundaries as a Poisson process (exponential sizes). The length left ahead of the fork is then exponential with mean L₀ (memoryless). This holds for a fork at a fixed position and for one sampled at a random time.
   - Sampling at a random time *is* length-biased, because the fork spends longer in long domains.
   - Monte Carlo: mean remaining length 9,976 bp (exponential predicts 10,000; E₁ predicts 5,000).
   - The correction doubles the effect: **−2.1 % → −4.2 %** at the same σ\*.
3. **The baseline α = 0.8 is not the model's own.**
   - Eq. 11 at the resting σ₀ = −0.025 gives an uncoiled fraction of 0.15, not 0.8.
   - With a self-consistent baseline, the region ahead **expands** unless σ\* > |σ₀| = 0.025 (ρ > 0.65): +33 % at ρ = 0.41.
   - The reason is that positive supercoils first cancel the resting negative supercoiling. Our earlier exact result says the same: extension depends on |ΔLk|, not its sign.
   - If α = 0.8 stands for "most resting supercoiling is constrained by proteins", the model has to say so and use the *unconstrained* σ for both states.
4. **The range is about 10 kb; the data's is about 100 kb** (Fig. b).
   - With exponential sampling the profile is exactly C(d) = C(20 kb)·exp[−(d − 20 kb)/L₀]. It decays over **L₀ = 10 kb** (verified numerically to 6·10⁻⁹).
   - In the band 25–105 kb ahead, which our Hi-C reruns used for "ahead of the fork", the model gives **−0.11 %** as written and **−0.38 %** corrected.
   - The measured 40-kb profile ahead of the fork, fitted as c₀ + A·exp(−(d − 20)/λ) over 20–300 kb (λ ± fit SE):

     | time | right arm λ | left arm λ |
     |---|---|---|
     | 30 min | 28 ± 17 kb | not determined |
     | 45 min | 136 ± 59 kb | 165 ± 228 kb |
     | 60 min | 85 ± 26 kb | 163 ± 137 kb |

     Measured near − far contrasts are −1.0 to −7.4 pp.
   - **To match the range, the model needs L₀ ≈ 100 kb.** With that, a small σ\* (0.0006–0.0016) already gives the measured amplitude.
   - So the open question is what sets a ~100-kb scale: larger domains, or supercoils diffusing through barriers.

## Two things to know before claiming "a good part of the 5 %"

- **Fork spread across cells dilutes a short-range effect** (Fig. c; a linear proxy, not the authors' inference).
  - Average the corrected single-cell profile over a Gaussian fork spread with SD 220 kb, our fit to the Hi-C coverage.
  - Its peak falls from −4.2 % to −0.25 %. The near − far contrast falls from −0.38 to −0.10 pp.
  - With SD 355 kb, from the gDNA fit, it falls to −0.15 % and −0.03 pp.
- **The 5 % itself may largely be an inference artefact.** We ran the authors' own code (`ChromMaxEnt4D`) in Nov 2026:
  - With the measured fork spread, the 45-min compaction ahead goes from −7.0 / −3.9 pp to between −1.9 and +0.8 pp.
  - Hi-C simulated **without** any fork mechanics, analysed with their single-fork inference, gives −4 to −7 pp compaction ahead.
  - These are single runs with 2–4 pp window noise. The 30-min result depends on where the forks are placed.

## Suggested wording for the slide

> A steady-state supercoiling model gives compaction of the right order **only** for a narrow range of the gyrase-to-fork ratio.
> Its range is set by the topological domain size (~10 kb), not the ~100 kb seen ahead of the fork.
> Whether the measured ~5 % is mechanical at all is open: forks spread across cells produce a similar pattern in the authors' own inference.
