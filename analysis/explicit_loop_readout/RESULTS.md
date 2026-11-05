# Executed result summary — 5 November 2026

Baseline commit: b1da0829f9d0e561a1894b38026007ffc7ddb348. This module tests a conditional Gaussian DNA-contact model, not explicit topology or a biological mechanism.

Recognition-only, 60 minutes, Poisson counts, contact compliance 0.05 kb, 40-kb segments. Near band 30–150 kb versus far band 200–300 kb. No new parameter fit:

| Loop span kb | Contrast pp | MC standard error pp |
|---:|---:|---:|
|0.4|-0.020452|0.000010|
|1.7|-0.091674|0.000118|
|5.3|-0.255751|0.000593|
|6.77411145|-0.303774|0.000796|
|10|-0.362670|0.001017|
|15|-0.364055|0.000926|
|20|-0.327628|0.001258|
|30|-0.182471|0.000385|

Retained source contrasts: right -5.546246 pp, left -2.702262 pp. The earlier fitted mean-count law gives -1.513058 pp. The same numerical action value and actual contact span are NOT equivalent mechanical parameters; this is an interpretation check, not refitting a new model.

At span 6.77411145 kb: hard contacts give -0.307101 pp; compliance 0.5 gives -0.278892 pp; compliance 2 gives -0.226211 pp. Default binomial counts give -0.304059 pp rather than the primary Poisson -0.303774 pp.

The naive stochastic substitution in the earlier variance law, V=40-6.77411145*N, is nonpositive at N>=6. Hypothetical Poisson probability across retained recognition-only counts is 0.1747277–0.3233181. This limits a stochastic interpretation, NOT the algebraic validity of the old effective-mean model.

14 span/compliance settings; 224 model/time/count-law comparisons; 16 seed batches x 1,024 positions per count; counts 0–28. Omitted-count contrast bound <1.4e-11 pp. No kinetic integrations rerun. 26 new and 24 retained checks passed; four CSVs repeated identically. Full tables, batch moments, source bytes, SHA256 manifest, logs and rendered figures are in the linked Drive release. Not a certified continuum bound, biological confidence interval, universal no-go theorem, or hosted CI result.
