# Bounded continuation: fixed-link sampling and material controls

Prepared 10 November 2026. Base repository commit:
`364e2fe5fd6d5b5df01fc88ac12aee5f57ca13b3`.
This continues the confirmed [closed-domain brief](NEXT_3D_BRIEF_20261109.md)
and the user's instruction to continue the supercoiling experiments.

## Question

Can the existing achiral closed-ring control yield reproducible equilibrium
estimates of writhe and **mean Euclidean chord**, with independent starting
shapes and numerical uncertainty, after improving the proposal/recording
implementation? If so, what sign does the geometry change have under separate
prescribed preferred-twist and stiffness perturbations?

## Fixed assumptions and model

- Inextensible equilateral closed polygon, contour `L=1`, initially an
  unknotted circle. Nonadjacent segment clearance is strictly greater than
  `2r`, with `r/L=0.0015`. This is not a smooth-tube curvature constraint.
- Reference homogeneous energy is the existing tangent-difference bending
  discretisation plus `2*pi^2*C/L*(N-Wr-natural_shift)^2` in `kBT` units.
  `N=2` is an integer actual link relative to the achiral zero reference;
  changing `natural_shift` does not change it.
- Baseline `A/L=0.1`, `C/L=0.2`. These are dimensionless numerical-control
  parameters, not a calibrated DNA substrate or chromosome.
- The target shape measure is product bond-direction sphere measure,
  conditioned on closure/fixed bond lengths and the noncrossing component
  reached from the circle; rigid translations/rotations are quotiented out
  for the reported invariant observables. No uniform Cartesian-constraint
  surface measure or automatic Fixman-factor equivalence is asserted.
- All materials remain fixed within each chain. Thermal-twist determinant
  terms are therefore shape-independent constants. No protein binding,
  finite pool, fork, enzyme, confinement or SMC is introduced here.

## Implementation and checks

1. Preserve the original geometry and historical receipts. Add accelerated
   scalar kernels, checked against the original independent solid-angle and
   direct-quadrature routes, with no fast-math approximation.
2. Select cyclic crankshaft arcs with state-independent probabilities.
   Rotation-angle distributions are symmetric. Certify the continuous sweep
   by the existing displacement/clearance inequality, with symmetric dyadic
   subdivision if needed. Reject any unresolved leaf. Never substitute an
   endpoint-only steric test.
3. Record on a fixed proposal schedule, including rejected moves. The old
   wrapper skipped scheduled records for adjacent-endpoint null proposals;
   its old files are retained unchanged.
4. Generate dispersed starting geometries only by topology-screened moves
   from the same circle/bond vector. Discard separately declared warmup.
5. Use four independent chains per condition, signed writhe, total energy,
   radius of gyration, and mean `L/4` Euclidean chord. The latter is not
   Harju's 40-kb observable.
6. Compute rank-normalized split/folded Rhat, bulk/tail ESS, and Monte Carlo
   uncertainty. A passing diagnostic is evidence, not an ergodicity proof.

## Predeclared conditions and decision rules

At each of 48 and 96 vertices compare:

| Label | A/L | C/L | Actual N | Natural shift, turns |
|---|---:|---:|---:|---:|
| baseline | 0.1 | 0.2 | 2 | 0 |
| preferred_twist | 0.1 | 0.2 | 2 | 2 |
| stiffness | 0.175 | 0.2*(120/90) | 2 | 0 |
| combined | 0.175 | 0.2*(120/90) | 2 | 2 |

The material ratios are inspired by the reported approximately 40→70 nm and
90→120 nm endpoints, but applying them to this dimensionless rod is a
**conditional sensitivity experiment**. The two-turn perturbation is
prescribed, not a measured occupancy/concentration mapping. The exact
effective-load degeneracy and reflection symmetry are independent controls.

Report all conditions, failures and diagnostics. No convergence claim if
rank/folded Rhat exceeds 1.01, bulk/tail ESS is below 400, or a chain is stuck.
Also compare meshes and independent starting-state groups; diagnostics alone
do not validate the continuum limit. Estimate differences only with the
actual mean chord and explicitly labeled Monte Carlo errors. Failed mixing
does not decide the sign of an equilibrium biological effect.

## Compute budget and stopping point

Measure an initial short kernel run before selecting fixed production draw
counts. Each numerical campaign has a hard 600-second wall-time cap; run
independent chains on at most four CPU workers. Preserve partial receipts if
the cap is reached. No cluster, paid compute, GPU production or new 3D
chromosome campaign is included. A limited follow-up is allowed only to
resolve a concrete mixing or discretisation failure exposed by these checks.
All selected draw counts and actual times must be recorded before reporting
results. Do not tune diagnostic thresholds after viewing outcomes.

## Primary methods references

- Lepage, Képès and Junier (2015), DOI
  [10.1016/j.bpj.2015.06.005](https://doi.org/10.1016/j.bpj.2015.06.005):
  swept-surface topology checks in crankshaft Monte Carlo.
- Vehtari et al. (2021), DOI
  [10.1214/20-BA1221](https://doi.org/10.1214/20-BA1221): rank normalization,
  folding and effective-sample diagnostics.
- Wei et al. (2026), DOI
  [10.1093/nar/gkag729](https://doi.org/10.1093/nar/gkag729): assay-specific
  material changes; Table S1 and full independent calibration remain absent.
