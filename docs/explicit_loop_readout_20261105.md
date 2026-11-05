# From effective compaction to explicit DNA contacts

5 November 2026. Additive study on baseline `b1da0829f9d0e561a1894b38026007ffc7ddb348`.

[Code and results](../analysis/explicit_loop_readout/README.md) · [Complete release: mathematical note, inputs, tables, figures and logs](https://drive.google.com/file/d/11x5XTAFI6R79RrRcCwXbZW-Pik_eAzG8/view)

## Result and scientific scope

The earlier collective readout used variance proportional to `L - c*mu`, where L is 40 kb and mu is the expected protein count. This is a valid stipulated mean-field law, not automatically a model of individual DNA loops. An explicit Gaussian-contact model, including overlap and integer counts, now produces substantially less local deformation at the same numerical action scale.

This addresses the agreed count-to-geometry question. It is not a new effective-load ODE, an identification of GapR as a crosslinker, or a rejection of all architectural/catalytic NAP mechanisms. Existing kinetic equations and their outputs are unchanged.

## 1. A mean-field action is not automatically a microscopic loop size

The retained recognition-only fit is c = 6.77411145 kb. Substituting an integer Poisson count N into the earlier variance would make `L - c*N` nonpositive at N >= 6. Across the retained recognition-only means at 45 and 60 minutes, this event has probability **17.47–32.33%**.

The count law is assumed, not measured. This tests a proposed cell-by-cell interpretation; it does **not** make the original deterministic mean-count evaluation numerically invalid.

## 2. Exact mean-distance readout for a specified Gaussian contact graph

The free backbone has independent isotropic increments with per-coordinate variance b times genomic interval length. Contacts span intervals [a_i,b_i]. Write l_i = b_i-a_i and let C_ij be the length of the intersection of intervals i and j. A zero-rest-length contact with compliance d contributes the harmonic penalty `|r(b_i)-r(a_i)|^2/(2*b*d)`.

Gaussian conditioning gives

`R_eff = L - l^T (C + d I)^(-1) l`.

The endpoint covariance is `b R_eff I_3`, so

`E[|R| | graph] = 2 sqrt(2*b/pi) sqrt(R_eff)`.

A pseudoinverse handles redundant hard contacts at d = 0. A single contact gives `R_eff = L - l^2/(l+d)`. Disjoint hard loops subtract their lengths, but two identical hard contacts give L-l, **not L-2l**. Overlap is accounted for through covariance rather than independent contour subtraction.

For random counts and placements, the structural observable is

`D(mu) = 2 sqrt(2*b/pi) sum_n P_mu(n) E_positions[sqrt(R_eff) | n]`,

followed by `E = D(mu_t)/D(mu_0) - 1`. The mean norm is averaged before the ratio. This is not RMS distance or a norm evaluated at the mean count. The common backbone scale b cancels.

This Gaussian-network construction is prior work: Solf and Vilgis, *Size and scaling in ideal polymer networks*, arXiv:cond-mat/9608001, Sections II–III. Their primary parsed text was inspected; PDF screenshot requests failed. The new contribution is the interval implementation and its application to the retained count profiles, not new polymer theory.

## 3. Declared assumptions

Expected counts and the earlier 500-complex snapshot conversion remain fixed. Conditional on count, contacts have a common specified genomic span and independent uniform start positions wholly inside each 40-kb window. This is a prescribed mixture of quenched graphs, not an equilibrium distribution of protein-mediated loop formation.

The primary count law is Poisson. A local Binomial(500,mu/500) law tests finite support; it does not simulate joint allocation throughout a growing cell. Each profile entry is a marginal local-window calculation, not one globally consistent chromosome configuration. Contacts extending beyond the measured window are omitted. One loop per counted complex is a hypothetical action, not a known GapR law.

There is no confinement, excluded volume, force, explicit twist/writhe or topoisomerase catalysis. Crosslink compliances and spans are controls, not experimentally calibrated parameters. No new parameter was fitted.

## 4. Executed comparison

Recognition-only kinetics at 60 minutes, Poisson counts, compliance d = 0.05 kb. Endpoint separation is 40 kb; centre bands are 30–150 versus 200–300 kb ahead.

| Specified loop span (kb) | Local contrast (percentage points) | Sampling standard error |
|---:|---:|---:|
| 1.7 | -0.09167 | 0.00012 |
| 5.3 | -0.25575 | 0.00059 |
| 6.7741 | -0.30377 | 0.00080 |
| 10 | -0.36267 | 0.00102 |
| 15 | -0.36406 | 0.00093 |
| 30 | -0.18247 | 0.00039 |

The earlier effective law at c = 6.7741 gives **-1.51306** percentage points. Retained inferred source means give **-5.54625** on the right and **-2.70226** on the left. An effective action and an actual contact span are different parameters; using the same number is an interpretation check, not a refit.

At span 6.7741 kb, hard contacts give -0.30710 points. The binomial control changes the default prediction to -0.30406 points. These tested alternatives do not repair the discrepancy. Longer loops are not monotonically more effective because overlapping contacts do not each remove independent contour.

This is a finite conditional scan, **not a universal upper bound**. Different placement, cross-boundary contacts, cooperative rearrangement, confinement/non-Gaussian mechanics or catalytic topology changes remain outside its scope.

## 5. Verification

Fourteen span/compliance settings yield 224 comparisons across four retained kinetic cases, two times and two count laws. Every setting uses 16 independent seed batches with 1,024 placements per count, for counts 0–28. Gaussian coordinate fluctuations are integrated analytically; the random sampling concerns contact locations.

Leave-one-batch jackknife errors describe numerical topology sampling, not biological uncertainty. Count tails are bounded without renormalization; the largest propagated contrast bound is below 1.4e-11 percentage points.

**26 new tests and 24 retained tests pass locally.** New checks include an independent grounded graph Laplacian, single/nested/disjoint/duplicate contacts, scaling, monotonicity, count-tail enclosures, reproducibility, and 200,000 independent three-dimensional Gaussian samples for a norm check. The 26 new tests also pass in a clean standalone directory. Four output CSVs reproduced byte-for-byte in a repeated execution.

This is 50 scoped checks, not full-repository or hosted CI. Input SHA256: `1fe00738694856b186a2adccd019f49994c25e92620c5331b42e8667b8c64616`. It checks retained project bytes, not the authors' HDF5. Original-data/version retrieval was retried but remained inaccessible. No new empirical input or kinetic integration is claimed. Full logs and hashes are in the release.

## 6. Decision for the project and presentation

An effective gain must be supported by microscopic structure and initial geometry. The next high-value constraint is an absolute baseline-distance distribution or a topology-to-distance response—not another adjustable gain. The catalytic/topological GapR route remains a leading proposal; this calculation neither implements nor validates it.

For the eight-minute talk, replace the old effective-contour illustration rather than append another branch: “We replaced fitted contour loss with explicit overlapping DNA contacts and integer counts. The response became much smaller, exposing the microscopic assumption hidden in the fitted amplification.” State immediately that this is a conditional architectural comparator, not the identity of the biological mechanism.

Sources: Harju et al., DOI 10.1101/2025.04.03.647011, supplied April 2025 Eqs. 3–4 and Fig. 4; Arias-Cartin et al., DOI 10.15252/embj.201695513; Guo et al., DOI 10.1016/j.cell.2018.08.029, Fig. 7/S7; Solf and Vilgis, arXiv:cond-mat/9608001. Biological sources motivate mechanisms and the structural observable, not the contact parameters. Earlier dated project records are preserved.
