# Signed supercoiling: completed mathematical and deterministic numerical study

15 November 2026. All three work packages in the
[approved brief](NUMERICAL_MATH_BRIEF_20261115.md) are complete within its caps.
We now have conditional analytical results, 72 signed-response curves, three
presentation figures, and an offline audit of a target-preserving cyclic rule.
**The biological GapR/supercoiling explanation and the old production
interaction remain unresolved.** No new Markov chain was run.

[Derivations](SIGNED_SUPERCOILING_DERIVATIONS_20261115.md) ·
[reproducible analysis and instructions](../analysis/signed_supercoiling_20261115/README.md) ·
[verification](../analysis/signed_supercoiling_20261115/results/verification.json) ·
[approval](NUMERICAL_MATH_APPROVAL_20261115.md).

## 1. An exact restriction on the current rod model

For the declared achiral rod, let N be model linking, H the integrated
preferred-turn shift, W geometric writhe and S=sum(ell/C). Its shape energy is

    U_N(x) = B(x) + (2*pi^2/S)*(N-H-W(x))^2.

Reflection reverses W while preserving bending, distances and Rg. If the
reference measure and admissible support are reflection invariant, changing
variables in the partition integral gives equal mean chords/Rg at N and
2H-N, with opposite mean writhe and torque. In particular, H=0 gives identical
mean distances at +N and -N. A negative-link rerun would therefore not add an
independent equilibrium sign mechanism to this model under those assumptions.

The derivation establishes reflection invariance of the continuous admissible
component containing the planar circle and gives a symmetric closure-conditioned
measure construction. It does not prove uniqueness of that measure, invariance
of the existing local sampler, or that its discrete reachable class fills the
continuous component. These are explicit limits of the theorem's application.
No monotonicity of a material-local chord in |N| follows from reflection alone.

We checked the algebra on **128 predetermined archived geometries**: four
post-warmup checkpoints per chain, at steps 51,000, 184,000, 317,000 and 450,000.
Both fast and independent NumPy mechanics were used. Maximum residuals were:

| Check | Largest residual | Allowed |
|---|---:|---:|
| Reflection/reference energy | 9.95e-14 kBT | 1e-9 kBT |
| Reflection/reference writhe | 6.88e-15 turns | 1e-10 turns |
| Reflected geometric lengths | 0 L | 1e-10 L |
| Reflection/reference torque divided by kBT | 8.55e-15 | 1e-9 |
| Cyclic bending/twist identity | 8.53e-14 kBT | 1e-9 kBT |

These are identity/implementation checks, not 128 independent equilibrium
replicas or a numerical proof of the reflection theorem.

## 2. What cancellation can and cannot explain

For a fixed material, length, force and boundary ensemble, suppose axial
extension is even and nonincreasing in absolute mechanical excess n=N-H.
Start at n0=-a<0 and add delta>=0 turns. Then

    0 <= delta <= 2a  =>  z(-a+delta) >= z(-a),
    delta >= 2a       =>  z(-a+delta) <= z(-a).

Maximum extension occurs at delta=a. Returning to the original absolute
excess requires **2a** positive turns. Strict recompaction requires a strict
decrease of the response between the compared radii; flat branches can give
equality. This is proved for the existing two-phase axial-extension law,
not for a local rod chord or the chromosome statistic.

The numerical study evaluates all **20,232 grid points on 72 curves**:
three forces, three phenomenological P values and the complete A/C/H endpoint
sensitivity product. All points pass the existing model's algebraic validity
rules. Thermodynamic derivatives, phase allocation, independent scalar
minimization, sign relations, monotonicity and boundary limits pass **6,440
checks**. Derivatives and boundary limits use two step sizes. The full
parameter ledger includes every case; no successful subset was fitted.

For the primary 11.1-kb bare tether at F=0.25 pN, A=40 nm, C=90 nm, P=12 nm,
H=0:

| Initial sigma | Initial z/L | Added turns to equal absolute excess | Return sigma |
|---:|---:|---:|---:|
| -0.02 | 0.396147 | 42.2857 | +0.02 |
| -0.03 | 0.181902 | 63.4286 | +0.03 |
| -0.04 | 0 | 84.5714 | +0.04 |

The last row starts on this approximation's pure-plectoneme zero-extension
plateau: it cannot show a strictly smaller axial extension. Across the full
fixed grid:

| Initial sigma | Cases | Extension then recompaction below baseline | Zero-extension baseline | Other nonzero baseline |
|---:|---:|---:|---:|---:|
| -0.02 | 72 | 64 | 8 | 0 |
| -0.03 | 72 | 54 | 18 | 0 |
| -0.04 | 72 | 28 | 44 | 0 |
| -0.06, separate plasmid-like sensitivity | 72 | 6 | 65 | 1 |

The one other case extends but has not recompacted within the finite imposed
sigma range. These are counts in a deliberately chosen sensitivity grid,
**not probabilities, confidence intervals or estimated cellular frequencies**.

![Signed mechanical response](../analysis/signed_supercoiling_20261115/results/figures/signed_response.png)

[Vector PDF](../analysis/signed_supercoiling_20261115/results/figures/signed_response.pdf).

This gives the group's proposed cancellation scenario a precise conditional
threshold. It does not show that actual fork motion supplies those turns or
partitions them as assumed between parent and daughters. A replication model
needs changing duplex lengths/references, gyrase/topoisomerase activity and
possible inter-daughter precatenation in one consistent ledger.

The baseline high-force expansion parameter is **0.6414**, so this low-force
approximation is not quantitatively controlled. Zero axial extension omits
finite end-loop physics; melting is absent. These curves are neither a full
Purohit Figure 5 reproduction nor measured chromosome responses.

## 3. A sampling rule with a proof, and its remaining limitations

For T_k(x)_i=x_(i+k mod n), hold the material arrays fixed. The derivation
establishes closure, clearance and continuous-component preservation and
states the needed conditioned-measure assumption. For symmetric proposal
probabilities the target-preserving acceptance is

    min(1, exp[U(x)-U(T_k x)]).

Only bending changes in the present equilateral material model. Homogeneous
rods have unit acceptance; patches generally do not. The correct finite-orbit
conditional distance estimator weights each registration by exp[-U(T_k x)].
Unweighted pooling is justified for homogeneous controls but is generally
wrong for a patch. Preservation of expectation and reduction of marginal
variance are proved under the invariant-measure/support assumptions.

The exact three-state audit has target weights (4/7,2/7,1/7) and readout
(1,2,4). Its correct expectation is 12/7; unweighted pooling gives 7/3.
Detailed balance and the weighted estimator pass the numerical fixture.

The archived audit enumerates **9,216 deterministic cyclic registrations**.
For the 16 checkpoints per mesh/condition, median mean acceptance over nonzero
shifts is:

| Mesh | Bare fixed | Bare relaxed | Patch fixed | Patch relaxed |
|---:|---:|---:|---:|---:|
| 48 | ~1 | ~1 | 0.2039 | 0.2578 |
| 96 | ~1 | ~1 | 0.0873 | 0.1226 |

Within an archived orbit, weighted and unweighted patch-chord averages differ
by as much as **0.06542 L**. This is a conditional estimator difference, not
an estimate of global equilibrium bias or a new compaction result. The saved
checkpoints are correlated and some source groups failed their original gates.

![Archived reflection and cyclic audit](../analysis/signed_supercoiling_20261115/results/figures/archive_and_orbits.png)

[Vector PDF](../analysis/signed_supercoiling_20261115/results/figures/archive_and_orbits.pdf).

No new kernel has been integrated or benchmarked. Marginal variance reduction
does not by itself establish lower Markov-chain asymptotic variance. Cyclic
shifts leave Rg and writhe unchanged, so they cannot directly cure the fine
groups' global failures. The remaining support question is whether the old
discrete reachable class is cyclic invariant, or whether a new study should
explicitly target a different declared invariant support. Existing sampler
measure invariance and ergodicity remain separate obligations.

## 4. The physical scale gap is now explicit

Matching the toy rod's A/L=0.1 to bare A=40 nm gives L=400 nm. Its quarter
contour is 100 nm, about **294 bp**, rather than 40 kb. Conversely, identifying
the quarter contour with 40 kb gives L=54,400 nm and A=5,440 nm, **136 times**
the nominal bare-duplex value. C becomes 10,880 nm under that same mapping.

This confirms the ring's role as a mechanics benchmark. A chromosome-scale
effective polymer may have different coefficients, but those require a
coarse-graining and boundary-statistics argument. Neither Rg nor force-clamp
axial extension uniquely supplies Harju's mean Euclidean endpoint distance.

![Regimes and scale mapping](../analysis/signed_supercoiling_20261115/results/figures/regimes_and_scale.png)

[Vector PDF](../analysis/signed_supercoiling_20261115/results/figures/regimes_and_scale.pdf).

## Reproducibility, correction and cost

- **22,812 total evaluations**: 21,896 forward equilibrium calls and 916
  independent scalar-objective evaluations, including the validation correction;
  below the approved 25,000 cap. Cached reprocessing adds no forward calls.
- **121.12 s** summed wall time across the 16 recorded commands, including
  the failed first validation, correction, all archived audits, four figure
  layout exports and final verification. Maximum command: 29.83 s. These
  figures exclude implementation/writing, file preparation and Git publication.
  Limits were 120 s per numerical command and 1,200 s aggregate, one worker.
- All **32 native database hashes remain unchanged**. No prior scientific
  engine, production data or diagnostic gate was changed. PNG exports were
  visually inspected; final PNG/PDF tables and hashes are retained.
- The first validator incorrectly tested z(boundary +/- h) directly against
  z(boundary) at an absolute tolerance near zero, producing **144 failed
  continuity checks**. The physical O(h) change was not a discontinuity.
  The corrected check extrapolates each one-sided extension to the boundary
  using its branch slope and repeats at h=1e-6 and 5e-7 turns. The original
  tolerance is unchanged. Initial failed outputs, exact initial source snapshot
  and receipt remain in the record. Numerical derivative/minimization checks
  did not fail. No old Monte Carlo gate was overridden.

The presentation now has three defensible messages: an exact limitation of
the achiral rod, a conditional cancellation/recompaction threshold with a full
sensitivity grid, and an explicit sampling/scale improvement path. Establishing
the biological mechanism still requires matched local distances, adequate
sampling and a justified parent/daughter topology model.
