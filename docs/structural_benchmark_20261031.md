# Testing recruitment against chromosome structure

31 October 2026. Baseline: `83862f7e45a379eb699fda57f3c4198e2d21f912`.

## Result and scope

A fixed topology-recognition pilot with one fitted observation gain improves the 60-minute local-profile comparison relative to a uniform background. The tested removal-feedback variants do not improve it further. A baseline-matching control shows why a better-looking fit can be physically misleading. These are conditional model comparisons, not biological identification.

All source statistics retain **40-kb endpoint separation**. Neither a changed averaging window nor the working-directory name implies acquisition of multiscale data. The original HDF5 was retried but remains unavailable; the calculation uses retained, checksum-verified exports. No fresh Hi-C inference, configuration ensemble or biological covariance was acquired.

## 1. Structural statistic and observation hypothesis

Harju defines mean Euclidean segment distance, not protein occupancy:

$$E_n(i,t)=\frac{\mathbb E|r_{i+n}-r_{i-n}|_t}{\mathbb E|r_{i+n}-r_{i-n}|_0}-1.$$

The local target is $Y_t(d)=E_t(d)-\overline E_t^{far}$, with near centres 30–150 kb and far centres 200–300 kb ahead of each fork. Full 40-kb segments must remain inside the assigned unreplicated half-interval. A target distant mean is used, so this is a conditional local-shape test, not an absolute forecast.

Let theta(s,t) be the retained kinetic model's per-copy effective-site occupancy. The proposed local compressive readout is

$$Q_h(s,t)=\frac1{2h}\int_{s-h}^{s+h}[\theta(u,t)-\theta(u,0)]du,\qquad h=20\ {\rm kb},$$

$$\widehat Y_t(d)=-g[Q_h(f_{model}(t)+d,t)-\overline Q_h^{far}(t)],\qquad g\ge0.$$

The integral is exact for the piecewise-linear interpolant. It is not a 3D polymer calculation or an experimentally established GapR constitutive law. The baseline is the model's inherited state after G1. Its fork speed remains 25 kb/min; alignment to its own fork does not calibrate that speed to the source trajectory.

For each of four fixed kinetic cases, a single gain is calibrated using both arms at 45 minutes:

$$g_* = \max(0,x^Ty/(x^Tx)).$$

The zero-predictor convention is g=0. Implementation scales x before computing dot products. No 60-minute local values or separate per-arm gains enter calibration. Thirty-minute comparisons are retained as earlier diagnostics.

## 2. Executed structural comparison

| Fixed kinetic case | Gain at 45 min | Right 60-min RMSE | Left 60-min RMSE | Pooled RMSE |
|---|---:|---:|---:|---:|
| Recognition disabled | 0.000 | 5.803 | 3.194 | 4.684 |
| Recognition only | 3.086 | 4.297 | 2.796 | 3.625 |
| Association plus removal feedback | 4.477 | 5.343 | 3.388 | 4.474 |
| Retention plus removal feedback | 6.883 | 5.771 | 3.736 | 4.861 |

Errors are percentage points. Recognition-only reduces pooled error by about 22.6%. The spatial mismatch remains substantial. This result does not reject topoisomerase feedback in vivo: all rates and the readout remain illustrative. The complete runner retains all controls, baseline modes and diagnostic times.

### Baseline audit

If absolute occupancy is substituted for the initial-state change, the no-recognition model appears to work well: gain approximately 185.9, pooled error approximately 2.00 pp. The matched-baseline model instead chooses g=0 and error 4.68 pp. The inherited occupancy gradient can otherwise be mistaken for a replication-induced geometric change.

This is an audit of **our proposed readout**, not an alleged error in Harju. A different signed, nonlinear or nonlocal law may give different results. A fitted gain is not a measured stiffness, protein count or site density.

## 3. A moving pattern needs a fixed-genome comparator

We transfer the 45-minute profile in two ways: at equal distance from the later fork, or at the same genomic coordinates. Neither fits a new local shape. Raw transfers and target-background-adjusted transfers are both retained.

| Arm, 45 to 60 min | Moving, raw | Fixed genome, raw | Moving, adjusted | Fixed genome, adjusted |
|---|---:|---:|---:|---:|
| Right | 2.375 | 2.800 | 1.443 | 4.405 |
| Left | 2.834 | 3.160 | 2.666 | 2.390 |

The right-arm late-time comparison favours a moving-frame profile after background adjustment. On the left, the ranking reverses with background treatment. Four time pairs (10→30, 30→45, 30→60, 45→60), two arms and twelve band choices give 96 correlated descriptive comparisons. Earlier times do not uniformly support a stationary travelling profile. No significance level is assigned to overlapping model means.

## 4. Numerical checks

Twelve kinetic runs compare four cases at 320 cells, dt=0.025 min; 640 cells at the same time step; and 320 cells with dt=0.0125 min. The recognition-only, association-feedback and retention-feedback pooled errors change from 3.625/4.474/4.861 to 3.596/4.417/4.792 under spatial refinement and 3.639/4.490/4.882 under time refinement. The ranking survives these checks; they are not certified continuum error bounds.

Thirty new tests and 113 retained profile/kinetic tests pass with runtime warnings treated as errors. Independent controls cover piecewise integration versus quadrature, moving/fixed synthetic profiles, uniform-offset invariance, initial-state subtraction, gain rescaling, source hashes and domain rejection. Executed kinetic dependencies match the three live source blobs recorded in PROVENANCE.json. No full-repository or hosted CI success is claimed.

Maximum normalised protein accounting error: 7.69e-14. Maximum effective-load ledger discrepancy: 4.66e-12. Parent load transferred to daughters remains a recorded quantity, not explicit daughter twist/writhe dynamics.

## 5. Presentation and next decision

Keep the existing eight-minute argument. The new test is suitable as backup or as a replacement for a redundant control, not another mandatory main slide. A defensible statement is: “We calibrate one shared observation gain at 45 minutes and evaluate the later local shape. Recognition helps in this pilot; adding the chosen removal feedback does not solve the mismatch.” State the target-background conditioning and hypothetical readout at the same time.

The next extension should explain a specific failure, for example a constrained nonlocal mechanical response or explicit daughter-load dynamics. Avoid unrestricted rate fitting that merely absorbs the observation-law error. Independent occupancy/mechanics are needed to constrain the gain and physical coverage mapping.

The linked revised source version remains unreconciled with the supplied April 2025 main paper. No novelty certification or biological mechanism identification is claimed.

## Reproduce and inspect

See [module README](../analysis/structural_benchmark/README.md), [compact executed results](../analysis/structural_benchmark/results/key_results.json), [execution record](../analysis/structural_benchmark/EXECUTION.json) and [provenance](../analysis/structural_benchmark/PROVENANCE.json). The matching Drive release retains the four-page note, complete CSVs, logs and four figures as PNG/SVG/PDF. Running the committed scripts regenerates the full tables and figures.

## Primary source basis

1. Harju et al., DOI **10.1101/2025.04.03.647011**, supplied main Eqs. (3)–(4), Fig. 4 and SI §7. Defines the structural observable and inferred profiles.
2. Arias-Cartin et al., DOI **10.15252/embj.201695513**, Fig. 8 and model Methods. Motivates eviction, synthesis and inheritance; not the structural gain.
3. Guo et al., DOI **10.1016/j.cell.2018.08.029**, topology recognition and topoisomerase stimulation. Motivates coupling, not our numerical rates.
4. Wei et al., DOI **10.1093/nar/gkag729**, Fig. 3, kinetic Methods and Discussion. Demonstrates why occupancy and geometric response need separate specification.
