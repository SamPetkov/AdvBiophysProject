# Cyclic sampler pilot and torque inverse: completed bounded study

15 November 2026. The [approved study](CYCLIC_PILOT_APPROVAL_20261115.md)
completed all sixteen fixed-count chains and the deterministic inverse audit.
**Cyclic moves improve the descriptive local-distance sampling metrics, but
none of the four case/method groups passes all tracked gates.** The inverse
also supplies an explicit torque-sign ambiguity for a fixed tether model.

[Source, native data and replay](../analysis/cyclic_inverse_pilot_20261115/README.md) ·
[target/measure audit](CRANKSHAFT_MEASURE_AUDIT_20261115.md) ·
[inverse derivation](TORQUE_INVERSE_DERIVATION_20261115.md) ·
[Raphaël's mechanism review](RAPHAEL_MECHANISM_REVIEW_20261115.md).

## What Raphaël's interpretation gets right and what needs correction

The fork–positive-torsional-load–GapR–topoisomerase feedback is a credible
candidate. The primary assays support GapR stimulation of existing enzymes;
enzyme production is a different claim. Increased bending persistence length
does not imply smaller spatial distances. Microscopic stiffness, plectoneme
geometry and effective chromosome stiffness must remain separate quantities.
The review gives the free-chain counterexample and the primary-paper evidence.

Localization is a good question, but the integer mesh count alone sets no
genomic scale. Matching this toy rod to bare A=40 nm gives roughly 25/12 bp
per edge at n=48/96, with a 294-bp quarter contour. Identifying that quarter
with 40 kb instead implies A=5,440 nm. These are alternative mappings, not a
calibrated chromosome model. A local microscopic change can still affect a
40-kb endpoint statistic. Negative supercoiling also need not extend DNA;
initial-state relaxation and daughter precatenation require separate accounting.

## Correctness gate and unchanged physical target

The separate new kernel composes four unchanged crankshaft proposals with one
cyclic material-registration proposal. In the hybrid, geometry labels shift
and the material patch stays fixed; acceptance uses the bending-energy change.
The homogeneous case has unit cyclic acceptance in exact arithmetic. The
closed-rod energy, hard clearance, natural-turn reference, patch factor and
old source kernels are unchanged.

The new audit proves ideal stationarity under the declared compatible
closure-conditioned bond-direction measure. The moved arc rotates within a
fixed-displacement conditional measure, and the exact dyadic clearance screen
has a symmetric reverse predicate. Cyclic component/measure preservation was
derived in the prior study. A composition of stationary kernels is stationary
without necessarily being reversible. These results do not prove uniqueness
of the measure, global reachability, floating-point topology or equilibration.

Eleven preparation checks passed: exact frozen-kernel parity without cyclic
moves, independent hybrid Metropolis replay, wrapped/rejected inverse screens,
rejection holds, nonuniform finite-orbit balance, exact native restart/counters/
RNG and owned-child cap termination. Largest independent replay discrepancy:
7.11e-15 in the declared units. The fixture ledger charges **1,188 attempts**
(including conservative allowances for reverse-screen calls) below 2,000.
An initial import-name collision failed before any fixture proposal; its log
and pre-fix helper source are retained.

Source was frozen and published at `569b363` before launch. Eight authenticated
old step-450,000 endpoints and all sixteen seed roots were bound before the
first pilot. Initial coordinates are paired between methods. No favorable
start, reseed, additional count or repeated pilot block was selected.

## Fixed pilot and diagnostic outcome

Two cases: n=48 quarter-stiffness patch at fixed N=2, and n=96 bare material at
fixed N=2. Both have L=1, A0=0.1L, C=0.2L, H=0, clearance >0.003L; the patch
multiplier is 1.6626188030963334. Each method/case has four independent streams.

Every chain executes 100,000 crankshaft attempts. Hybrid chains additionally
execute 25,000 cyclic attempts. Totals are **1,600,000 crankshaft and 200,000
cyclic attempts**, including warmup of 320,000 and 40,000 respectively. This
matches crankshaft work, not total proposal counts. Batch wall time includes
hybrid overhead. Proposals have no physical-time interpretation.

Recording every 100 crankshaft attempts after any due cyclic move gives 800
retained rows per chain after the prescribed 20,000-crankshaft warmup: 12,800
retained scalar/profile rows. Actual geometry is saved every 1,000 attempts,
including warmup: 1,600 checkpoints. Spatial origins are not extra replicas.

| Case/method | Batch wall [s] | Max tracked Rhat | Min bulk ESS | Min tail ESS | All tracked gates |
|---|---:|---:|---:|---:|---|
| 48 patch, plain | 48.318 | 1.11105 | 37.25 | 180.01 | Fail |
| 48 patch, hybrid | 49.267 | 1.01996 | 83.47 | 149.44 | Fail |
| 96 bare, plain | 138.074 | 1.14259 | 21.81 | 79.52 | Fail |
| 96 bare, hybrid | 138.501 | 1.08893 | 57.01 | 167.86 | Fail |

Predeclared gates remain Rhat<=1.01, bulk/tail ESS>=400, four streams and
no constant chain/half-chain, with all eight tracked fields required for
group eligibility. All full quarter/half profiles also retain pointwise gates.
There are 608 diagnostic calls. No equilibrium mean/interval is approved by
these pilot groups, and the prior production's decisions remain unchanged.

The local improvement is substantial in the reported pilot metrics:

| Case/readout | Plain bulk ESS | Hybrid bulk ESS | Hybrid/plain ESS per batch second | Individual hybrid gate |
|---|---:|---:|---:|---|
| 48 patch-spanning chord | 42.09 | 253.57 | 5.91 | Fail: bulk ESS |
| 48 opposite chord | 37.25 | 201.47 | 5.30 | Fail: bulk ESS |
| 96 marked local chord | 21.81 | 950.56 | 43.44 | Pass |
| 96 opposite chord | 56.94 | 943.49 | 16.52 | Pass |

The last two passing scalar checks cannot override their group's global
failures. In particular, fine hybrid Rg has Rhat=1.08893 and bulk ESS=57.01;
its Rg ESS/second is only 0.883 of plain in this run. Coarse hybrid Rg ESS/
second is 0.751 of plain. These are descriptive comparisons from four short
chains per group, not statistically certified universal speedup/degradation
factors. Cyclic moves leave Rg and writhe unchanged instantaneously, so their
failure to cure global mixing is consistent with the design.

![Sampler diagnostics](../analysis/cyclic_inverse_pilot_20261115/results/figures/sampler_diagnostics.png)

[PDF](../analysis/cyclic_inverse_pilot_20261115/results/figures/sampler_diagnostics.pdf).

![Local geometry and histories](../analysis/cyclic_inverse_pilot_20261115/results/figures/pilot_geometry.png)

[PDF](../analysis/cyclic_inverse_pilot_20261115/results/figures/pilot_geometry.pdf).

Cyclic acceptance is 30,861/100,000 in the patched hybrid and
100,000/100,000 in the homogeneous hybrid. Acceptance alone is not a mixing
diagnostic. No biological contraction/extension sign is inferred here.

## Torque solution space: an explicit nonunique inverse

The deterministic audit reuses all 72 existing force/material cases and four
initial sigmas, with target relative axial changes -10%, -5%, +5%, +10%.
These are illustrative tether targets, not a fit to Harju's local distances.
It analytically inverts the stretched/coexistence branches, retains both
mechanical signs where admissible, and applies nonnegative turn injection and
the fixed sigma window. Every retained root is checked against the unchanged
forward model and a twelve-significant-digit turn rounding.

Of 1,764 candidate/classification records:

- **914 admissible roots**, verified with 1,828 forward calls, below 2,500.
- 306 candidates require negative turn increments and are excluded.
- 4 lie outside the declared sigma window and are excluded.
- 540 relative targets are undefined because their baseline axial extension
  is zero in the approximation. No observed no-root-above-maximum cases occur.

Largest direct root error is 7.96e-13 nm; largest rounded-turn error is
6.08e-9 nm. Both satisfy the unchanged rtol=1e-5/atol=1e-7-nm check.
The derivation treats the zero-extension plateau as an interval inverse,
not a unique turn value.

For one fixed example, take the existing 11.1-kb bare material, A=40 nm,
C=90 nm, P=12 nm, H=0, F=0.25 pN and initial sigma=-0.03. A **5% axial
extension increase** to z=720.823131 nm has two admissible solutions:

| Mechanical excess / imposed difference [turns] | Added turns | Torque [pN nm] |
|---:|---:|---:|
| -31.265508 | +0.448778 | -3.344333 |
| +31.265508 | +62.979794 | +3.344333 |

Both increments are positive. Extension alone cannot identify which side of
the relaxed reference was reached, even when force/material are fixed. This
is a concrete model counterexample to unique torque inference from extension.
Its two branches are encountered before and after cancellation of the initial
negative excess. Additional turn/time information or another readout is needed.

Across the full declared grid at initial sigma=-0.03, a +5% target has 108
roots in 54 parameter cases, with signed-torque extremes -7.374 and +7.374
pN nm. A -5% target has 54 positive-torque roots, with extremes 2.086 and
7.374 pN nm. These are discrete solution-set extrema, not continuous
admissible intervals, confidence intervals or measured cellular bounds.

![Inverse solution sets](../analysis/cyclic_inverse_pilot_20261115/results/figures/inverse_solution_sets.png)

[PDF](../analysis/cyclic_inverse_pilot_20261115/results/figures/inverse_solution_sets.pdf).

The model's low-force approximation, missing melting/end loops, uncalibrated
material/force grid and axial-versus-Euclidean observation gap all remain.
The numbers above must not be reported as a measured or inferred fork torque.

## Integrity, costs and implications

All sixteen native histories authenticate; their RNG schedules were replayed
without physical proposals. All 1,600 checkpoint energy/geometry checks pass:
max energy discrepancy 1.28e-13 kBT, max writhe discrepancy 1.55e-14 turns,
minimum saved clearance 0.0030030713 L >0.003L. This is not an independent
replay of every acceptance decision or a formal floating-point topology proof.
The sixteen native databases total 26,353,664 bytes.

Recorded numerical command wall sums to **433.47 s (7.22 min)**: four sampling
batches 374.16 s, inverse 2.67 s, analysis/figures 34.10 s and validation
22.53 s including the import failure. Sampling batch caps were 600 s; the
largest batch used 138.50 s. Other numerical command caps were 120 s; the
approved aggregate cap was 3,000 s. Four sampling workers were used, with
one worker for validation/inverse/analysis. These times exclude implementation,
writing, package I/O audits and Git publication. No count or cap was extended.

The new evidence supports keeping cyclic registration as one component of a
future sampler while targeting global structural modes separately. It also
shows why a local-distance/torque forward map and branch information are
needed before fitting a fork mechanism. The next study should retain this
local gain and test genuinely structure-changing moves or biases, with a
separate fixed budget, while developing the chromosome observation mapping.
Neither simply adding negative-link duplicates nor rerunning to pass a
threshold addresses those two distinct gaps.
