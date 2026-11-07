# Executed arm-error audit — 7 November 2026

Baseline repository commit: `a62c0d882148c19bc37b22e3bc9f0b6e403eb77b`.

These are retrospective descriptive calculations on retained inferred-model means. Endpoint separation: 40 kb. Near centres: 30–150 kb; background reference: 200–300 kb ahead of each fork. Equal locus and equal arm weighting. No biological covariance, confidence interval or significance level is estimated.

| Time (min) | Flat RMSE (pp) | Best possible symmetric RMSE (pp) | Asymmetry fraction of flat squared error |
|---:|---:|---:|---:|
| 30 | 2.205724929 | 1.247264806 | 31.9753% |
| 45 | 5.095786208 | 2.218881858 | 18.9603% |
| 60 | 4.683718867 | 1.746671243 | 13.9072% |

The best shared curve is the target midpoint; it is NOT a forecast. At 60 min the retained explicit-contact prediction has pooled RMSE 4.340620599 pp. Its squared error is 16.1927% arm-asymmetry floor and 83.8073% common-profile mismatch. Therefore the tested model's failure is not mainly explained by its symmetry. This does not rule out heterogeneity coupled to a different common mechanical response.

The source-arm mean contrasts at 60 min are -5.546246368 and -2.702262032 pp. The explicit-contact profiles were retained, not resampled. No new kinetic integration or parameter fit was performed.

All 13 new tests passed with RuntimeWarnings as errors. Independent checks include numerical least-squares minimization, exchange symmetry, unit scaling, common shifts, invalid inputs and weighted identities. The 26 retained explicit-contact and eight Figure 4C tests also passed in separate runs: 47 scoped checks, not complete repository or hosted CI. Full logs, CSVs, Python/environment versions and SHA256 manifest are in the Drive release.

Run `python analysis/discussion_synthesis_20261107/arm_audit.py` to regenerate the full CSV and JSON table, including every checked time and predictor.
