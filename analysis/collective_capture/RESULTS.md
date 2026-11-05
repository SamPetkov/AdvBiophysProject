# Executed results, 5 November 2026

Retained source 60-min near-minus-far contrasts: right -5.5462463683 pp; left -2.7022620321 pp. Forty-kb endpoint separation, centers 30-150 kb versus200-300 kb ahead.

Recognition-only fixed-action results: c=0.01,0.4,1.7,5.3 kb per expected complex produce contrasts -0.0005818782,-0.0243391921,-0.1219646206,-0.7415434616 pp respectively.

Fitting at45 min with the declared 5% residual floor gives:

| Kinetics | c kb | Maximum training sequestration | 60-min contrast pp | Right/left RMSE pp |
|---|---:|---:|---:|---:|
| No recognition | 0 | 0 | 0 | 5.8031 / 3.1935 |
| Recognition only | 6.77411145 | 0.78791416 | -1.51305841 | 4.1703 / 2.6302 |
| Recognition + feedback | 7.54713667 | 0.85920837 | -0.82308594 | 4.8458 / 2.9930 |
| Retention + feedback | 8.08811108 | 0.90903683 | -0.84684666 | 4.8007 / 2.9321 |

All 16 fixed-action cases and12 fits are in the Drive release. No kinetic simulation was rerun. This Gaussian effective-medium hypothesis ignores integer count fluctuations, loop overlap, confinement and topology; c is not an inferred physical GapR loop size. The values are calculated from retained inferred-model means, without biological confidence intervals.

Verification:16 new readout tests,3 new stable-limit tests and17 retained shrinking-parent tests all passed with RuntimeWarnings as errors. The two plots were rendered and inspected; a legend overlap was repaired. The release ZIP records local source SHA256 and complete logs. No other historical test suite or hosted CI is represented as rerun.
