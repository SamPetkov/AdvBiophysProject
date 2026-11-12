# Adjacent-domain correlations: the saved-data test

12 November 2026. Completed under the
[confirmed brief](ENDPOINT_CORRELATION_BRIEF_20261112.md), following the user's
instruction to go on and research improvements. Implementation was committed
at `1aa8ad0` before execution. **No new stochastic production was run.**

The isotropic-direction counterfactual overpredicts the mean half-contour
distance by **23.64% in the coarse baseline** and approximately **21% in
both stiffness-only controls**. Seven of eight groups pass every tracked
parent/new scalar diagnostic. The fine baseline remains descriptive because
its original size gates and the new half-chord gate fail.

This identifies an error in one declared independence approximation. It
does not show that every scalar potential fails: a model that regenerates
the required correlations through connectivity or constraints is a different
construction. Closure, sterics and elastic/topological constraints all
remain potential sources of the measured correlations. None is isolated as
a biological GapR mechanism by this calculation.

## Observable and exact orientation integral

For each cyclic origin `i` of an `n`-vertex polygon, let `q=n/4`,
`R1=r_(i+q)-r_i`, `R2=r_(i+2q)-r_(i+q)`, `a=||R1||`, `b=||R2||`.
The actual combined chord is `d=||R1+R2||`. A relative cosine `c` gives
`d=sqrt(a^2+b^2+2*a*b*c)`.

Independently isotropic relative directions in three dimensions give the
normalized measure `dc/2`. Therefore, for `a*b>0`,

```text
G(a,b) = (1/2) integral_-1^1 sqrt(a^2+b^2+2*a*b*c) dc
       = [(a+b)^3-|a-b|^3]/(6*a*b)
       = M + m*(m/M)/3,  M=max(a,b), m=min(a,b).
```

The zero-length extension is `G(a,0)=a`, `G(0,b)=b`. The last evaluation
avoids cancellation and unnecessary squaring of extreme lengths. The
triangle bounds hold, and `G(a,a)=4a/3`. This is an elementary conditional
integral, not a new polymer-theory result.

For each saved polygon compute **one** row:

```text
H = mean_i ||R1_i+R2_i||           [actual half chord]
J = mean_i G(a_i,b_i)             [orientation-randomized counterfactual]
D = H-J                          [paired absolute difference]
Q = mean_i R1_i dot R2_i          [adjacent-vector correlation]
```

Retain the mean quarter chord for comparison with the original archive.
`H,J,D` have length units; `Q` has length-squared units. All reported
lengths below use the frozen `L=1` contour unit. The counterfactual keeps
the **joint lengths**, including their correlations, while randomizing
only their relative direction. It is not necessarily realizable as a closed
ring. Different origins are averaged within a polygon, never counted as
independent draws. The ring's quarter/half chords are not Harju's 40-kb
chromosome statistic.

## Model, data and execution

Use all 32 independent chains from the declared five native input folders,
with 48/96 vertices and four prescribed material controls. The inherited
model has fixed bonds, hard nonadjacent clearance, the same noncrossing
component, `N=2` actual linking, tangent-difference bending and minimized
homogeneous twist energy. Reference measure and parameters are unchanged.
The fine baseline has 500k retained proposals/chain, all other groups 400k.

The primary grid contains every saved polygon at 1000-proposal intervals:
400 per chain, or 500 in the fine baseline, **13,200 polygons total**.
The newer short exchange/plain histories are excluded. No missing frames,
extra independent chains, physical time or molecular units are invented.

[Execution receipt](../Supercoiling/results/endpoint_correlation_study_20261112/receipt.json) ·
[all diagnostics/input hashes](../Supercoiling/results/endpoint_correlation_study_20261112/analysis/summary.json) ·
[summary CSV](../Supercoiling/results/endpoint_correlation_study_20261112/analysis/group_summary.csv) ·
[independent verification](../Supercoiling/results/endpoint_correlation_study_20261112/verification.json).

Eight focused tests passed. The complete analysis process took **5.87 s**
(2.94 s inside the analysis routine), on one CPU worker, within its 120-s
cap. Runtime: Python 3.12.13, NumPy 2.3.5, SciPy 1.17.0; the existing
pinned sampling environment was used. Test/analysis logs and source
snapshots are retained with the data.

## Primary estimates and diagnostic decisions

Relative error is `100*(J-H)/H`: positive means the null overpredicts the
actual distance. It is descriptive where gates fail. Each group has four
chains. The original rank/folded Rhat `<=1.01`, bulk/tail ESS `>=400` and
no-stuck-half rules apply to every old and new tracked scalar.

| n | Control | H/L | J/L | Null error | D Rhat | D bulk ESS | All group gates |
|---:|---|---:|---:|---:|---:|---:|---|
| 48 | Baseline | 0.155325 | 0.192046 | +23.64% | 1.00086 | 1015 | Pass |
| 48 | Preferred twist | 0.206085 | 0.220160 | +6.83% | 1.00015 | 1106 | Pass |
| 48 | Stiffness | 0.182763 | 0.221797 | +21.36% | 1.00449 | 801 | Pass |
| 48 | Combined | 0.252834 | 0.254108 | +0.50% | 1.00068 | 1078 | Pass |
| 96 | Baseline | 0.156668 | 0.194465 | +24.13% | 1.00700 | 966 | **Fail** |
| 96 | Preferred twist | 0.212188 | 0.224576 | +5.84% | 1.00165 | 845 | Pass |
| 96 | Stiffness | 0.183429 | 0.222858 | +21.50% | 1.00349 | 618 | Pass |
| 96 | Combined | 0.254910 | 0.255157 | +0.10% | 1.00089 | 742 | Pass |

The fine-baseline paired difference itself passes, but **half-chord Rhat
is 1.01151** and the old size gates still fail. Its group therefore receives
no inferential interval. Passing a convenient difference statistic does
not resolve the original failure.

For the coarse baseline, `D/L=-0.0367214` with the conditional two-MCSE
interval `[-0.0377613,-0.0356815]`. The corresponding stiffness-control
intervals are `[-0.0400863,-0.0379820]` at n=48 and
`[-0.0406354,-0.0382209]` at n=96. These quantify numerical sampling
uncertainty under stationarity/mixing assumptions, not biological uncertainty.

The combined control is a useful near-null: at n=96 the interval
`[-0.0009891,0.0004962]` includes zero. Its coarse counterpart's interval
does not. Do not claim a resolved effect at both meshes or continuum
convergence. The material changes are prescribed rod controls, not fitted
GapR occupancy or measured chromosome responses.

## Predetermined stride sensitivities

The primary grid remains fixed. Separate stride-2/4 analyses retain every
second/fourth saved polygon, starting at the same first frame; they are
not used to select a passing result. Coarse-baseline mean `D/L` is
`-0.0367214`, `-0.0370387`, `-0.0379775` across these grids. Its stride-4
bulk ESS falls below 400. Other thinned groups also lose gates.

The fine combined mean changes from `-0.0002464` to `-0.0001959` to
`+0.0000575`, with the stride-4 difference failing its complete ESS gate.
This sensitivity reinforces the absence of a resolved primary effect
there. Thinning does not recover unsaved states or supply more information.
The complete diagnostics for every observable and stride are in the JSON.

## Independent routes and verification limits

- Integral, zero-length, extreme-scale, symmetry and triangle-bound tests
  use independent numerical quadrature. Other tests check translations,
  rotations, scaling, cyclic origins and the paired-observation definition.
- The planar circle has positive `D`; a reversing geometry fixture has
  negative `D`. Thus a negative observed effect is not built into the formula.
  The reversing fixture is deliberately degenerate, not a valid rod sample.
- A four-increment Gaussian bridge gives per-component covariance
  `sigma^2*(I-11^T/4)`, adjacent correlation `-1/3` and exact mean
  half/quarter distance ratio `sqrt(4/3)`. Independent Gaussian increments
  with the same marginal give `sqrt(2)`. That second comparison also changes
  length correlations and is distinct from `J`. Neither Gaussian model
  reproduces the rod's hard support or establishes its mechanism.
- All 13,200 derived rows/native archives are authenticated. The quarter
  chord matches the original scalar archive to `2.23e-16 L`; maximum saved
  bond drift is `4.86e-13 L`. This is not a new independent clearance replay.
- An explicit cyclic-origin loop and adaptive orientation quadrature checked
  the first/middle/final saved polygon of each chain: **96 polygons**.
  Maximum null/difference discrepancy is below `6.96e-13 L`.
  All **120 new primary/sensitivity diagnostics** replay exactly in the
  recorded environment. The verifier does not claim independent geometry
  replay of every polygon, formal topology or equilibrium proof.

## Reproduce and use the result

The original study command runs focused fixtures and saved-data analysis,
with fresh outputs and 120-s subprocess caps:

```bash
python Supercoiling/run_endpoint_study.py --output .cache/endpoint_study_new
```

Verify the retained result without new production:

```bash
python -W error::RuntimeWarning Supercoiling/verify_endpoint_study.py --study Supercoiling/results/endpoint_correlation_study_20261112 --output .cache/endpoint_verification_new.json
```

Exact diagnostic replay was checked in the recorded environment; retain
cross-platform mismatches rather than rewriting historical evidence.

The direct implication is to **retain or regenerate adjacent-segment
correlations and validate the composed distance** when designing a domain
response. A radial marginal alone plus arbitrary independent directions
does not reproduce this rod benchmark. A conditional boundary distribution
with relative directions is now a concrete next target. The
[new paper review and ranked improvements](MODEL_IMPROVEMENTS_RESEARCH_20261112.md)
sets out the candidate methods and what must be checked before a new sampler
or chromosome coupling is implemented.
