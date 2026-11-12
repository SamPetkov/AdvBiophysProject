# Proposed next model: does a local stiffness effect depend on supercoiling?

12 November 2026. **Confirmed for Stage 1 implementation/pilot:** the user
replied "Go on" after this brief was linked and summarized. Production
sampling remains a separate checkpoint.
**Completed:** [Stage 1 results and validation](LOCALIZED_STAGE1_RESULTS_20261112.md).
The [costed sampling brief](LOCALIZED_SAMPLING_BRIEF_20261112.md) is a new,
unexecuted approval checkpoint.
This follows the [original-direction review](SUPERCOILING_TEST_DIRECTION_20261112.md).
It changes the governing material model from homogeneous to heterogeneous
and adds an explicit torque-relaxed ensemble. The user's AGENTS.md therefore
requires confirmation before this major implementation. Production sampling
is a later, measured-cost checkpoint.

## Exact question and deliverables

Does a prescribed local increase in bending persistence change the local
mean Euclidean distance differently under fixed linking and torque-relaxed
conditions? This tests a necessary distinction between ordinary stiffness
and a torsional-constraint-dependent material response.

Stage 1 delivers a separate heterogeneous energy/kernel prototype, independent
deterministic tests, immutable source/output receipts and an execution-speed
pilot. It does **not** claim equilibrium material effects or confront Harju
with the pilot. A failed derivation, invalid geometry or excessive cost is
a valid stopping result.

## Frozen model and conventions

- Same unit contour `L=1`, 48/96 equilateral vertices, nonadjacent clearance
  radius `.0015 L`, same noncrossing component and conditioned product
  bond-direction measure as the archived rod. No confinement or force is
  introduced in this first benchmark.
- Four core conditions per mesh: bare/patch crossed with fixed-link/torque-
  relaxed. Fixed-link uses actual `N=2` with zero natural shift. Relaxed
  removes the global twist constraint; it does not replace `N-H` by zero or
  assign zero physical torsional stiffness.
- Bare `A/L=.1`, physical material `C/L=.2`. A single material-coordinate
  patch spans exactly `L/4`, beginning at origin vertex 0. Its bending factor
  is `1.6626188030963334`, the ratio of retained listed means at 800/0 nM.
  Transferring that nicked-tether ratio to this toy rod is an explicit
  sensitivity assumption. It is not a concentration/occupancy calibration.
- Define vertex bending weights consistently: average the two adjacent
  edge A values, then use `Abar_i*(1-t_(i-1) dot t_i)/ell_bar_i`. This declared
  interface convention must be held across meshes. Both fixed and relaxed
  patch controls use the identical profile.
- Hold contour length and excluded volume fixed. Retained contour shortening
  is a subsequent separate control. No explicit binding kinetics, finite pool,
  fork, SMC, enzyme, new natural-twist profile or twist–bend coupling is added.

For the future heterogeneous twist extension, use
`S=sum ell_i/C_i`, `H=sum theta0_i/(2*pi)` and
`U_tw=2*pi^2*(N-W-H)^2/S` only under the declared fast-equilibrated,
fixed-profile isotropic model. Material angles are radians; N,W,H are turns;
all energies are in kBT and all persistence/contour lengths use the same unit.
Equal H/S with identical bending/support must recover identical shape energies.

## Main readout for eventual production

For each retained shape and each genomic/material origin, calculate actual
Euclidean quarter/half-contour chords. Retain their joint directional
information and the full profile in relation to patch boundaries. There is
no freely fitted occupancy-to-distance gain. Do not count overlapping origins
as independent chains or average away the spatial effect.

The later primary contrast will be

```text
I(g) = [mean d_patch(g)-mean d_bare(g)]_fixed_link
       -[mean d_patch(g)-mean d_bare(g)]_torque_relaxed.
```

This difference of effects tests constraint dependence. Its uncertainty,
any predeclared spatial bands/resolution target and the production count must
be frozen in the later production brief. No desired sign is assumed. Total
writhe is nonlocal; a local contact/curvature readout must not be mislabeled
as an independently conserved local linking integer.

## Stage 1 methods and acceptance criteria

1. Preserve frozen kernels/results. Use a separate module and reproduce the
   homogeneous energy and zero-patch limits before comparing new profiles.
2. Independently check heterogeneous bending on explicit NumPy geometry and
   the stated circle/interface convention. Check rotation, translation,
   material relabeling and scale units. Include mesh sensitivity at interfaces.
3. Check closed twist energy/torque against a constrained quadratic route;
   retain equal-H/S degeneracy, zero-residual and signed-load tests. Check
   that the relaxed branch removes the global constraint while preserving
   positive physical material coefficients.
4. Retain continuous-path steric screening and fixed-proposal recording.
   Validate reversal/support and source-pinned geometry. An endpoint-only
   crossing test is insufficient. Validate zero-patch reduction for identical
   proposal randomness; the relaxed kernel is compared to a genuinely
   relaxed reference, not the closed zero-excess case.
5. Execute at most **200 proposals for each of eight mesh/condition cases**,
   initialized from the corresponding authenticated chain-0 baseline
   endpoint. Use separate deterministic seeds recorded before execution.
   Seeds are `202611120700 + 100*(n==96) + condition_index`, with condition
   order bare-fixed, patch-fixed, bare-relaxed, patch-relaxed.
   This is an execution/cost fixture only; these starts are not equilibrium
   draws for the changed Hamiltonian.

Per test command: **120-second cap**, one worker. The entire eight-case
execution pilot: **60-second cap**, at most four CPU workers. Warm/JIT and
checkpoint overhead belong in reported costs. Preserve incomplete output
and stop on an invalid identity, source/input mismatch or cap. No paid or
remote compute, GPU run or biological-time conversion is included.

## Next confirmation point

After Stage 1, use measured costs to propose a fixed-work independent-chain
study, including initialization/warmup, all tracked old/new convergence gates,
both meshes and uncertainty for the interaction contrast. The known old fine-
baseline failure remains visible. Do not adapt counts until a threshold
passes, call an execution pilot equilibrium, or launch that production study
under Stage 1 approval.

Passing Stage 1 establishes implementation checks and a cost estimate, not
the supercoiling hypothesis. A successful later rod result would still need
matched boundary/scale coarse-graining and joint ahead/wake chromosome tests
before a GapR mechanism could be supported.
