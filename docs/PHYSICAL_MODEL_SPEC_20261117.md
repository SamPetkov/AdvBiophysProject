# Physical model of the fork pattern: specification (Stop 1, for review)

17 November 2026. **Nothing in this specification has been implemented or run.**

Inputs:
- [literature ledger](../literature/physical_model_20261117/README.md);
- [Harju audit](HARJU_OMISSIONS_AUDIT_20261117.md);
- [fork-dispersion analysis](../analysis/fork_dispersion_20261117/).

## 1. What the evidence changed

| Earlier assumption | Now | Basis |
|---|---|---|
| The fork-registered profile is a per-cell fork-local profile | It is a **population inference with one model fork per arm**. Real fork positions have SD ≈ 230 kb, and the input maps keep copy number | Our dispersion fit of the authors' raw maps; SI §2.1 |
| Fork speed 27.6 kb/min, forks as in Harju | ≈ 35 kb/min. Harju's 60/75-min forks are biased toward ori by the 350-kb smoothing | Re-implementation plus synthetic test; Guo 2018 32–34 kb/min |
| Sealed ~200-kb domains (our regime B) | Unsupported. Caulobacter supercoil barriers are probably tens of kb, and Hi-C domains ≠ supercoiling domains | Le & Laub 2016; Postow 2004; Stein 2005 (proxies) |
| Fork works near stall | Unsupported. Forks run at full speed, and rotation keeps torque low | Retzer 2026; Guo 2018; Jia 2025 |
| σ0 ≈ −0.03 to −0.06 | Use the free (torsionally active) fraction: −0.035, sensitivity −0.025 to −0.045 | Rovinskiy 2012/2019 (proxies) |
| Compaction linear and even in σ | Saturating (Joyeux 2020). Possibly stronger for σ > 0 (Fu 2024, correlational) | Agent 1 records |
| GapR rebinds within 10–20 min | GapR is evicted at the fork and turns over slowly (FRAP τ ≥ 110 min). It concentrates just ahead of the replisome | Arias-Cartin 2017 (checked) |

**Consequence.** The first question is now **how much of the pattern the
inference produces with no mechanics at all**. Physical mechanisms are judged
on what remains.

## 2. Architecture: three layers

```
A. per-cell physics (fork frame)  →  B. population average over measured   →  C. inference surrogate
   local compaction field λ_i(t)        fork dispersion, sister contacts          (one model fork, as Harju)
                                                                                   → Ê(x,t), Harju's statistic
```

### Layer B: population and contacts

**Cells.**
- Initiation times follow t_i ~ N(m, sd²).
- The baseline uses our fit: m = 12.2 min, sd = 6.4 min, v = 35 kb/min.
- Sensitivity: sd ∈ {3, 6.4, 9} min, and Harju's own kinematics.
- Forks are X(t) = v·(t − t_i)₊ per arm, merging at ter.
- Integration is by quadrature over t_i (≈ 41 nodes).

**Chain geometry.**
- Each cell is a Gaussian chain on 10-kb bins.
- The squared distance between bins i < j is R²ᵢⱼ = b²·Σₖ λₖ² over the bins
  between them.
- Replicated bins carry two copies, each with its own λ.

**Contacts.**
- Contact probability is pᵢⱼ = 1 − exp(−3r_c²/(2R²ᵢⱼ)) or a similar
  Gaussian form, with r_c fixed by calibrating to t = 0.
- **Population contacts:** Cᵢⱼ(t) = average over cells of the sum over
  copies, cis plus w_trans·(sister trans).
- w_trans is the weight of sister-sister contacts. It is set by time since
  replication through a cohesion time τ_coh(x), interpolated between:
  - < 2 min near ori;
  - 20–30 min near ter.
  Source: Jensen 2006, checked.
- The same w_trans enters the surrogate model (Layer C), which treats
  sister contacts the same way.

### Layer C: inference surrogate (new)

This is a Gaussian stand-in for Harju's 4D-MaxEnt.

**What it does.**
- The model has **one fork pair per time point**, as Harju. The baseline uses
  Harju's model forks; the variant uses the dispersion-fit medians.
- Its copy number is a sharp step at the fork.
- Unknowns: one λ̂ᵢ per bin.
- These are fitted so that its near-diagonal contacts (|i − j| ≤ 8 bins) match
  the target Cᵢⱼ(t) after Harju's normalisation. The normalisation is SI §2.1:
  t = 0 bias correction, then rescaling to copy-number-preserving column sums.
- Output: Ê_n(x,t) = ⟨|R|⟩_t / ⟨|R|⟩₀ − 1 at n = 20/40/80 kb, as in Harju
  Eq. 3–4, registered to the model forks and banded exactly as in our earlier
  analysis.

**Validation, before any physics** (both required):

1. **Recovery.** Synchronous population, surrogate forks equal to true forks.
   It must recover a known imposed λ profile to < 0.5 percentage points.
2. **Agreement with Harju.** Apply the surrogate to the authors' **real**
   input maps (on disk, `.cache/4D_MaxEnt_analysis/.../Data_Le_2013`) with
   Harju's forks. Compare its Ê with Harju's 4D-MaxEnt Ê from the deposited
   ensembles.
   - If the bands agree within ~2 points in sign and size, the surrogate is a
     credible stand-in.
   - If not, report the disagreement and stop. In that case only the
     authors' own MaxEnt code can settle the artefact question; see §6.

## 3. Tests and candidate physics (Layer A)

Each candidate supplies λᵢ per cell as a function of fork distance and time
since replication. All go through the same Layers B and C.

| ID | Hypothesis | Per-cell λ | Fixed from literature | Free (≤ 3) |
|---|---|---|---|---|
| **T1** | **Inference artefact only (R9):** no mechanics | λ ≡ 1 | Dispersion; τ_coh | none (w_trans sensitivity only) |
| N1 | Harju Eq. 5 imposed springs | As published | Eq. 5 | none |
| P1 | Signed supercoiling, native baseline (R1/R4) | λ = [g(σ)/g(σ0)]^(−1) or similar. Ahead: σ in the fork's domain of length ℓ_d; the barrier is removed at the fork; swivel above σ_rot. Behind: daughters born at σ = 0, restored to σ0 by gyrase with time τ_g. g from Joyeux 2020 | σ0 = −0.035; g(σ); ℓ_d ∈ {10, 25, 50} kb (sensitivity) | σ_rot ∈ [0.01, 0.05]; τ_g |
| P1+G | P1 with GapR | GapR moves σ_H to +0.013 and raises removal ahead ×(2–4) | Wei 2026; Guo 2018 | as P1 |
| P2 | NAP eviction / slow turnover (R3/R5; Arias-Cartin RE model) | Occupancy θ from eviction at the fork, rebinding anywhere, τ_off ≥ 110 min. λ = 1 + κ(θ/θ0 − 1) | τ_off; pool conserved | κ (sign free) |
| P3 | Global density (R6) | Uniform λ_g(t) = 1 − β·f_rep(t) | Nucleoid size tracks cell size (Gray 2019) | β |
| P4 | Sister cohesion (R7) | No λ change; τ_coh scaled ×{0.5, 1, 2} | Jensen 2006 | none |

Combinations are allowed only as declared sums: T1 + P1, T1 + P2, T1 + P3,
and T1 + P1 + P3. Each must stay within 3 free parameters.

## 4. Scoring

**Comparison.** Compare each candidate's Ê with the surrogate applied to the
real data, so both sides use the same inference. Also report it against
Harju's deposited Ê.

**Fitting.** For the 1–3 free parameters:

- calibrate on near, far and behind bands at 30 and 45 min, 40 kb, both arms;
- held out: 10, 60 and 75 min; 20 and 80 kb.

**Reported for each model:**

- held-out RMS against nulls N0 and N1;
- sign pattern per band;
- fraction of the observed band amplitudes reproduced by **T1 alone**. This is
  the headline number for the report.

**Ablation and sensitivity.**

- Every ingredient is removed in turn.
- Sensitivities: sd, ℓ_d, σ0, w_trans, and the fork set (Harju vs median).

**Independent check.** For P1+G, the GapR-off prediction is compared with the
direction of Guo 2018's fork slowdown. It is not used for fitting.

## 5. Numerical checks

- Surrogate recovery test (§2, validation 1).
- Quadrature convergence in the number of initiation-time nodes.
- Invariance to bin aggregation (10 vs 20 kb).
- P1 turn ledger closes. The existing 1D solver is reused, with its 9 tests,
  plus a new domain-reset test.
- All randomness has fixed seeds. The pipeline itself is deterministic.

## 6. Not included / later decisions

- **Harju's own 4D-MaxEnt run on synthetic, dispersed-fork Hi-C** is the
  decisive test of R9. It needs their Julia pipeline and is much costlier.
  Proposed only if the surrogate validation passes and T1 is large. Separate
  confirmation required.
- **3D polymer embedding (O2).** Not included.
- **Downloads** (GEO gDNA-seq, paywalled full texts). Not needed for this
  stage: the raw input maps are already on disk.

## 7. Cost

| Item | Estimate |
|---|---|
| Code | Surrogate and population layer ≈ 300–400 lines; P1/P2 adapters ≈ 150 lines; tests |
| Compute | Each surrogate inference is a Gauss–Newton fit of ~400 λ's on 405×405 matrices: seconds to a minute. Full scans ≈ 20–40 min CPU on 4 workers |
| Stop 2 | Results note and figure, then a decision on the Harju-pipeline test |

## 8. Failure modes declared now

- **The surrogate fails validation 2.** Then the artefact size cannot be
  estimated without Harju's pipeline. Report that and stop.
- **T1 is small.** Then the pattern is not mainly an inference artefact, and
  the physics candidates carry the explanation.
- **T1 is large.** Then a large part of Harju's fork-local pattern is not
  evidence for NAP or supercoiling mechanics. This would be the main finding
  to report.
- **No candidate beats N1 on held-out data after T1.** Report it as such.
