# Zero-mechanics test in contact space (A) and recalibrated stand-in (B)

17 November 2026. These follow the
[stop at validation 2](PHYSICAL_MODEL_STOP_V2_20261117.md). The user
approved both options ("we can do both"). Code and results are in
[analysis/physical_model_20261117](../analysis/physical_model_20261117/); the
figure is `results/options_AB.png`.

## Outcome

| Item | Result |
|---|---|
| A: contact-space zero-mechanics test | **Done.** At 30–60 min, fork spread alone (no mechanics) reproduces about 0.9–1.0 of the real fork-local contact anomaly in the baseline |
| A: conversion to the authors' extension units by their model's local response | Rough only. RMS 10.8 pp (absolute) and 12.2 pp (contrast) against their values, sign agreement 96 %. Not used for conclusions |
| B: stand-in with the authors' measured contact–distance response | **Failed** its declared check: held-out contrast RMS 19.8 pp (cohesion rule) and 21.3 pp (topology only), against ≤ 2 pp |
| T1 in the authors' extension units | **Not done.** It needs a stand-in that passes, or their own inference |
| Physics candidates N1, P1–P4 | **Not run** |

## A. Zero-mechanics test in contact space

### Method (`run_contact_T1.py`, `analyze_contact_T1.py`)

There is no polymer inference here.

- **Contact change.** For each 40-kb window (also 20 and 80 kb), compute
  L = log(normalised contact at t) − log(normalised contact at t = 0),
  after the authors' SI §2.1 normalisation.
- **Reference.** The same quantity for a one-fork model with the authors'
  model forks and no mechanics (synchronous, all cells replicating, same
  contact counting, same cohesion rule): **L_sharp**.
- **Anomaly.** A = L − L_sharp, the contact signal that the authors'
  one-fork inference must explain as compaction (A > 0) or extension
  (A < 0). Scores use **contrasts against the far band**, which remove the
  global offset from normalisation.
- **Synthetic maps.**
  - Measured fork spread (initiation 12.2 ± 6.4 min, 35 kb/min).
  - A fraction 1 − a = 0.56 of cells never replicates, which reproduces the
    fitted read-count gain a = 0.44.
  - Sister cohesion: τ = 2 min near ori, 25 min near ter.
  - λ = 1 everywhere, i.e. no mechanics.
- **Fraction** = A_syn / A_real, computed as a ratio of sums over both arms
  and over 30, 45 and 60 min.

### Results (40 kb)

**Fractions produced with no mechanics, 30–60 min:**

| Variant | near − far | behind − far | behind-near − far |
|---|---|---|---|
| Baseline | **0.91** | **0.93** | **0.98** |
| Baseline, reference without cohesion | 0.91 | 0.88 | 0.98 |
| Read gain a = 1 (all cells replicate) | 1.59 | 0.64 | 0.76 |
| Initiation spread sd = 3 / 9 min | 1.27 / 0.66 | 0.70 / 1.05 | 0.80 / 1.08 |
| Cohesion time ×0.5 / ×2 | 0.81 / 0.98 | 1.00 / 0.87 | 1.03 / 0.95 |
| No cohesion in the synthetic cells | 0.56 | 1.08 | 1.10 |

**Residual** (real − synthetic, which does not depend on the reference):

- Within ±0.2 log contacts at 30–60 min, except the 45-min right arm (+0.33
  near − far, +0.22 behind − far).
- Converted with the authors' own model response at 40 kb (g = 8.5, from
  `kernel_calibration.json`), this is ≤ ~2.3 pp, at most 3.8 pp.
- The right/left arm differences in the real data are of the same size
  (0.03–0.44 log contacts).

**10 min:**

- The real near − far contrast is **negative** (−0.07, −0.21): fewer
  contacts near the fork than far, i.e. "extension ahead".
- The no-mechanics maps give **+0.06** in every variant. **Fork spread does
  not produce the 10-min extension ahead** (audit item 1).
- Behind-fork contrasts at 10 min are reproduced at 0.83–0.97.

**Absolute bands.** The near band at 30–60 min is reproduced at 0.96, but
the absolute anomaly is dominated by a whole-genome offset from
normalisation: the far band has nearly the same anomaly. It is not used as
evidence.

### What this supports (believed, not proven)

At 30–60 min, most of the fork-local contact pattern that the authors'
one-fork inference turns into "compaction ahead, extension behind" is
already present in Hi-C with **no change in chromosome mechanics**. This
follows from three things in their own input maps: the spread of fork
positions, the copy-number signal, and sister cohesion. What is left for
mechanics is at most a few percent in their units, comparable to the
differences between the two chromosome arms.

**Caveats:**

- These are contact-space fractions. They equal fractions of the authors'
  extension values only if their inference responds locally and linearly
  to contact changes. B indicates this roughly holds at 30–45 min and fails
  at 10 min.
- The synthetic contacts come from a Gaussian chain (r_c = 2.21 bins),
  whose contact-vs-separation curve differs from the data. I believe this
  largely cancels in log ratios relative to t = 0 at fixed separation; this
  is not checked.
- The cause of the read gain a = 0.44 is unknown. I modelled it as
  non-replicating cells. With a = 1 the fractions move to 0.64–1.59.

## B. Stand-in with the authors' own contact–distance response

**Response measured on their deposited ensembles** (`calib_kernel.py`).

- Over pairs 10–80 kb apart, comparing each time with t = 0:
  g_s = −d log C / d log⟨|R|⟩ is:
  - 5.5–9.3 at the calibration times (30, 60 min; correlation 0.78–0.92);
  - 3.9–7.7 at the held-out times (10, 45, 75 min).
- **This explains the first failure.** The Gaussian stand-in's response at
  10–20 kb was 0.03–0.4, so it inflated extension values 2–6 fold.
- Their distances are close to Gaussian in shape: ⟨|R|⟩²/⟨R²⟩ is
  0.95–0.98 of the Gaussian value.

**Stand-in.**

- Contact kernel: p = exp(a_s)(R²/s)^(−g_s/2), with g_s from 30 and 60 min
  only, and a_s from the real t = 0 map.
- Gauge: mean log λ = 0 at every time.
- V1-B (recovery): **pass**, 0.0 pp.

**V2-B against the authors' extension values (declared rule: held-out contrasts RMS ≤ 2 pp and ≥ 90 % sign agreement). Fail:**

| Variant | 10 min | 30 min | 45 min (held out) | 60 min | Held-out contrast RMS |
|---|---|---|---|---|---|
| Cohesion rule | 27.7 pp | 3.8 | 4.3 | 9.3 | 19.8 pp (signs 100 %) |
| Topology only | 30.0 pp | 4.8 | **2.4** | 4.5 | 21.3 pp (signs 94 %) |

**Main failure.** The authors infer +30 to +34 pp extension in the ori region
behind the fork at 10 min. The stand-in gives +6 to +12, and the
local-response conversion +13–14. So at 10 min their inference moves well
beyond small, local changes. This could come from:

- confinement;
- the ori-separation constraint;
- large contact deficits: the real anomaly behind is −0.6 to −0.85 log
  contacts.

## Not done

- **T1 in the authors' extension units.** Neither stand-in passed. The
  decisive test remains option C: their own MaxEnt inference on the
  synthetic maps. The maps were not saved, but `population.py` regenerates
  them in about 4 min. Their inference code has not been located.
- **Physics candidates.** Code is written (`physics.py`,
  `run_candidates.py`) but not run. The spec scores them in extension units
  through a validated stand-in, which does not exist. Scoring them in
  contact space instead would change the spec.
- **Downloads:** none. **Messages to the authors:** none. **Commits:** none
  (not a git repository).
