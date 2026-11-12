# Proposed bounded study: adjacent-domain endpoint correlations

Prepared 12 November 2026 after commit
`1da118cfcb2acbc5daeb129761f21391a61989d9`.
**Status: confirmed and executed.** See the
[completed result](ENDPOINT_CORRELATION_RESULTS_20261112.md) and
[focused reading update](MODEL_IMPROVEMENTS_RESEARCH_20261112.md). The user replied
"Go on try researching more papes on what you can do and improve this further"
after this brief and its confirmation request. That go-ahead covers this
study and the focused reading update below; it is not a new production-run
approval.
The user's instruction to continue is retained; this brief defines the new
scientific question after the completed, unsuccessful exchange comparison.

## Question, deliverables and acceptance criteria

Can independently oriented radial responses reproduce the mean displacement
of two adjacent quarter-contour segments in the archived closed-ring model?
Measure the effect of removing their relative-angle correlation while
preserving their joint lengths. This is a necessary observation-law control
before constructing a scalar domain potential for the chromosome; it does
not construct or calibrate that potential.

Deliver a derivation, a small isolated analysis module and meaningful
geometry tests, authenticated input/output receipts, per-chain observables,
all eight material/mesh groups and a report of failures as well as effects.
Keep source, results and the updated mathematical handoff on GitHub.

A successful study means reproducible accounting and an honest decision
about this declared approximation. A zero effect, failed new-observable
diagnostics or inability to justify equilibrium is an acceptable outcome.
There is no required sign or biological conclusion.

## Definitions, inputs and assumptions

Use the same eight groups as the completed fixed-link follow-up:

```text
Supercoiling/results/sampling_extension_n48_20261110
Supercoiling/results/sampling_extension_n96_baseline_20261112
Supercoiling/results/sampling_extension_n96_preferred_twist_complete_20261110
Supercoiling/results/sampling_extension_n96_stiffness_complete_20261110
Supercoiling/results/sampling_extension_n96_combined_complete_20261110
```

These contain 32 independent chains. Each retained polygon is a closed,
equilateral ring of contour `L=1`, with `n=48` or `96` vertices and hard
nonadjacent clearance `>0.003 L`, in the component reached from the circle.
Material settings, Hamiltonian, measure, initial conditions and proposal
grids remain exactly those in the authenticated receipts. Fine baseline
has 500k retained proposals/chain; all other groups have 400k. Use the
1000-proposal saved-frame grid, not reconstructed missing configurations.
Do not combine the newer exchange histories with these chains.

For each origin vertex `i`, let `q=n/4` and define, with cyclic indexing,

```text
R1_i = r_(i+q)   - r_i
R2_i = r_(i+2q)  - r_(i+q)
a_i = ||R1_i||, b_i = ||R2_i||
c_i = (R1_i dot R2_i)/(a_i*b_i), when a_i*b_i > 0
d_i = ||R1_i + R2_i||.
```

Vectors and distances have units of `L`; `c_i` is dimensionless. These are
quarter- and half-contour distances in a toy ring, **not Harju's 40-kb
endpoint separation**. Use rotation-invariant quantities. A fixed global
orientation of the archived polygon must not masquerade as anisotropy.

Conditional on lengths `a,b`, replace the relative cosine by an independent
uniform value on `[-1,1]`, the isotropic-direction null in three dimensions.
Its mean combined distance is

```text
G(a,b) = (1/2) integral_-1^1 sqrt(a^2+b^2+2*a*b*c) dc
       = [(a+b)^3 - |a-b|^3]/(6*a*b), a*b > 0.
```

Use the continuous extension `G(a,0)=a`, `G(0,b)=b`; compute it stably as
`M + m*(m/M)/3`, where `M=max(a,b)>0` and `m=min(a,b)`.
This null preserves the **joint** empirical lengths. It does not additionally
assume independent lengths, and it need not correspond to a realizable
closed ring. It is a deliberately defined counterfactual observation rule.

For each saved polygon, average over all origins:

```text
H = mean_i d_i                     [actual half-contour distance]
J = mean_i G(a_i,b_i)              [orientation-randomized readout]
D = H-J                           [paired absolute difference]
Q = mean_i (R1_i dot R2_i)         [adjacent-vector correlation, L^2].
```

Also retain the mean quarter chord for cross-checking the existing archive.
Do not infer independence from different origins, adjacent pieces or
overlapping windows: the saved polygon is the basic time-series unit.
Define `c`-based summaries only with an explicit zero-length policy; `Q`
does not require dividing by a chord length.

## Distinct routes and evidence

1. Derive the conditional orientation integral and its continuous limits.
   Independently verify it by one-dimensional numerical quadrature.
2. Directly measure `H,J,D,Q` on the saved 3D polygons, averaging origins
   within a polygon before chain diagnostics. This retains length/angle
   correlations rather than inferring them from a marginal histogram.
3. Use an analytically solvable four-increment Gaussian closure control:
   independent isotropic Gaussian increments conditioned on their sum zero.
   It distinguishes ordinary closure-induced anticorrelation from a putative
   material-specific mechanism. It is an exact separate model, not a fit to
   the excluded-volume elastic rod. Include straight, reversing and planar
   circle fixtures and rotation/scale invariance checks.

   The fully independent Gaussian-increment comparator also removes length
   correlations. It is not identical to `J`, which preserves joint lengths;
   keep those two counterfactuals distinct.

No new empirical literature claim is needed for the elementary integral or
Gaussian conditioning. Cite existing primary project sources for the model
and observable. Retrieve primary sources if a new scientific claim needs one.

## Validation, uncertainty and failure modes

- Authenticate every input using the existing strict source/data verifier;
  preserve all native archives and source snapshots. Record all digests and
  the exact commands, versions and output hashes.
- Check vector addition, cyclic indexing, the existing quarter-chord values,
  triangle bounds, dimensional scaling and the stable integral against
  independent quadrature, including zero and unequal lengths.
- Apply the existing four-chain rank/folded Rhat `<=1.01`, bulk/tail ESS
  `>=400` and no-stuck-half rules to **each new per-polygon observable**.
  Old scalar gates do not automatically validate these new quantities.
- Use the paired series `D` for uncertainty in the orientation effect.
  Report MCSE and any two-MCSE interval only with its sampling assumptions;
  treat failed-gate estimates as descriptive. Do not present MCSE as
  biological uncertainty, or treat passing finite diagnostics as proof.
- The saved-frame stride is fixed. Check coarser strides 2 and 4 as
  sensitivity analyses without pretending to recover unsaved states or
  select whichever stride passes. The full declared grid remains primary.
- Compare material/mesh results only with their actual chain counts/budgets.
  A numerical mismatch across meshes is not continuum convergence. The
  known fine-baseline failure remains visible even if a new quantity passes.
- Ring closure itself induces correlations. Any difference `D` cannot by
  itself be assigned to GapR, linking, sterics or a local tangent law.
  This study tests a specific independence approximation, not every scalar
  effective-potential construction or the entire chromosome mechanism.

## Compute, stopping and confirmation

This is saved-data analysis: **no new MCMC, MD, GPU or remote job**.
Use one CPU worker by default, no more than four; cap each analysis/test
command at 120 seconds. An implementation/test pass and one full primary
analysis plus fixed stride sensitivities should take seconds to a few
minutes of compute. Stop and retain partial/error receipts if authentication
fails, the cap is reached, or analytic/numerical routes disagree beyond
declared tolerances. Do not extend chains to force a new diagnostic to pass.

The confirmation point was this brief before implementing the full study;
the user's subsequent go-ahead is recorded at the top.
It is required by the user's supplied AGENTS.md prompt-design checkpoint:
"Ask the user to confirm or amend that brief before launching a long-running
simulation, broad research campaign, major code change, external action, or
presenting a result as complete." Routine inspection and the small formula
check may proceed while confirmation is pending.

New sampler changes, resolved-to-chromosome force/torque coupling, molecular
calibration, a larger simulation campaign and additional hypotheses remain
outside this brief. A later continuation must specify its own checkpoint.

## Confirmed focused literature update

In response to the user's go-ahead, inspect approximately 6–10 additional
primary sources or previously unread primary methods sections. The exact
question is which established methods address (a) slow global-size sampling,
(b) endpoint/tangent coarse-graining, and (c) a defensible GapR/topology/SMC
mechanism. Keep alternative routes and source-specific limitations visible.
Deliver DOI/URL/version and reading-status records, claim-level evidence,
ranked implementation options with required checks, and an updated handoff.
Prefer primary full text; label abstract-only access and preprints. Distinguish
new-to-this-project sources from recently published ones. This is a bounded
reading/design task: do not claim systematic coverage, measured parameters
from unrelated organisms, or improved simulation performance without a test.
No new stochastic production or chromosome-model rewrite is included.

## Completed preflight only

The [preflight receipt](../Supercoiling/results/endpoint_correlation_preflight_20261112.json)
authenticates **32 independent chains and 13,200 saved polygons** without
computing the proposed endpoint-correlation study. Eight small formula
fixtures agree with independent numerical quadrature to a maximum scaled
absolute error of `4.45e-16`; zero-length and extreme-scale fixtures are
included. The recorded preflight took 2.04 seconds. This validates readiness
and an elementary integral, not the full analysis or any material effect.
