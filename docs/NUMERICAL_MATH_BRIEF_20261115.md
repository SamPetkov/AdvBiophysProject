# Signed supercoiling, observable mapping and sampling: bounded research brief

15 November 2026. **Proposed; awaiting user confirmation.** Preparation base:
`6cc226be709309843231cfd19e329b903d9b5abc`. This brief follows the group discussion
about negative initial supercoiling, persistence length, Purohit's curves and
the meaning of the eight rod conditions. No new physical trajectory or result
is claimed by this document. The completed production and its failed diagnostic
gates remain unchanged.

## Question and deliverables

Can we establish which parts of the proposed relaxation/compaction explanation
are possible in our existing models, identify what those models cannot predict,
and prepare a mathematically valid way to improve material-local sampling?

Deliver a derivation note, a reproducible deterministic analysis with CSV/JSON
outputs and source/input hashes, up to three presentation figures, and a short
group-facing explanation. Report counterexamples, invalid regimes and negative
findings with the same status as supporting results. This stage does not promise
a resolved GapR interaction or a fit to Harju.

## Established starting point

- [Completed rod production](LOCALIZED_PRODUCTION_RESULTS_20261113.md): 32
  chains, 14.4 million proposals, two of eight groups eligible; all primary
  fixed-versus-relaxed interactions remain inconclusive.
- [Existing response identities](LOCALIZED_RESPONSE_IDENTITIES_20261112.md):
  stiffness response is a covariance; an interaction sign alone cannot prove
  compaction. Reuse this result rather than present it as a new discovery.
- [Dimensioned two-phase model](../Supercoiling/MECHANICS.md): an existing
  force-clamped stretched/plectonemic free-energy approximation with signed
  linking, derivative-consistent torque and axial extension.
- [Mathematical handoff](../MATH_AGENT_HANDOFF_20261112.md): local-distance
  mixing, fine-mesh global mixing, conditioned reference measure and topology
  remain explicit obligations.

## Definitions, assumptions and boundary conditions

### Closed rod

Retain the production model: closed equilateral polygons, contour L=1,
n=48 or 96, A=0.1L, C=0.2L, nonadjacent clearance >0.003L, and the declared
component containing the planar unknotted circle. A prescribed material patch
on the first quarter of edges multiplies A by 1.6626188030963334. Material
labels and coefficients remain fixed. Energies U are in kBT, lengths in L,
linking and writhe in turns, local natural-twist angles in radians.

For geometric writhe W, actual model linking N, integrated preferred turns
H=sum(theta0)/(2*pi), and compliance S=sum(ell/C),

    U_N(x) = U_b(x) + 2*pi^2*(N-H-W(x))^2/S.

The sign-symmetry primary case has H=0. Positive and negative N refer to the
model's declared reference, not to a reversal of B-DNA's natural helicity.
The torque-relaxed target omits this global shape penalty while retaining
positive physical C; it is different from a closed N=0 target.

The primary geometric readout remains the mean Euclidean chord at a fixed
material location and contour separation. Rg, axial extension, RMS distance,
and the norm of the mean displacement are separate observables.

### Force-clamped two-phase comparator

Use the unchanged `two_phase.py` equations and validation rules. This is an
open tether with imposed linking, fixed end frames/closure convention and
constant tensile force F. It is separate from the free closed-ring ensemble.
Parameters: 11,100 bp, nominal rise 0.34 nm/bp, relaxed bare reference
Lk0=bp/10.5, kBT=4.114 pN nm. Define imposed bare-reference difference N,
material preferred shift H, mechanical excess n=N-H, and sigma=N/Lk0.

Primary bare material: A=40 nm, C=90 nm, H=0, phenomenological plectonemic
parameter P=12 nm. Sensitivities are the complete Cartesian product
A in {40,70} nm, C in {90,120} nm, H in {0,14} turns, P in {8,12,20} nm,
and F in {0.20,0.25,0.40} pN: 72 curves. These endpoint-informed combinations
are sensitivity assumptions, not measured joint materials or occupancy states.
P is not a measured Caulobacter bending persistence length.

Evaluate sigma from -0.060 to +0.080 inclusive in steps of 0.0005
(281 points/curve; 20,232 primary evaluations). Mark initial bare-reference
sigma in {-0.02,-0.03,-0.04}; -0.06 is a separately labelled plasmid-like
sensitivity. These are exploratory literature ranges, not a measured
fork-resolved Caulobacter initial condition. Keep N and N-H distinct when H
changes. Separate imposed-turn changes from changes in material or contour.

At fixed material and length, an imposed sweep N=N_initial+delta_N is a family
of equilibria, not a replication trajectory. No physical-time initial condition
or claim about the daughter-turn budget is introduced.

## Work packages and acceptance criteria

### A. Exact sign and scale audit

1. Derive the reflection relation for U_N with H=0, conditional on invariance
   of the reference measure and admissible support under an orthogonal
   reflection. State precisely when even geometric observables must have equal
   expectations at +N and -N and when writhe/torque are odd. Audit the planar
   circle component and distinguish a target-measure identity from sampler
   ergodicity. For H nonzero, examine reflection of mechanical excess about H;
   do not confuse preferred-twist changes with linking-changing enzyme action.
2. Recheck the relation numerically with both independent reference and fast
   mechanics on at most 128 preselected saved production geometries (four
   evenly spaced post-warmup checkpoints per chain, with exact indices logged).
   Record geometry, distance, bending/twist energy, writhe and torque residuals.
   These transformed archived shapes are algebra checks, not new equilibrium
   samples. Tolerances: energies <=1e-9 kBT, writhe <=1e-10 turns, geometric
   lengths <=1e-10 L, torque/kBT <=1e-9 (radians dimensionless); record maxima
   and failures.
3. Tabulate the dimensionless ratios and possible physical-unit mappings.
   Explicitly compare the toy quarter-ring chord with a 40-kb duplex contour
   separation. Demonstrate which quantities would change if one forced that
   mapping. Do not identify a chromosome's effective coarse-grained stiffness
   with a microscopic duplex coefficient without a derivation.

Success is a correct conditional statement with its support/measure obligations,
or an explicit obstruction/counterexample. A numerical reflection match is not
its proof. Determine whether negative-link reruns contain independent physics
in the present model before proposing them.

### B. Quantitative cancellation and recompaction feasibility

1. Plot torque and normalized axial extension against imposed sigma. For each
   initial condition, show the absolute extension and its change from that
   same-material baseline, along with phase boundaries and the high-force
   expansion parameter. Display invalid points as invalid, not interpolated.
2. Derive the condition under which a positive increment first relaxes and then
   recompacts a negative baseline, explicitly assuming an even response that
   is monotone in absolute mechanical excess where that assumption is used.
   Treat flat branches separately. Check the condition against the computed
   two-phase branches; do not assume it for a local closed-ring chord.
3. Keep bending stiffening, torsional stiffening and preferred-link shifts
   separately identifiable in the plots before discussing combined controls.
   Report parameter regions where the proposed sign pattern cannot occur.
4. Recheck linking allocation and thermodynamic derivatives against independent
   scalar minimization/finite differences on fixed fixtures away from branch
   singularities. At boundaries check continuity and one-sided derivatives.
   Keep no-turn, zero-shift and sign-reversal limits explicit.

Acceptance: all arithmetic/derivative checks meet predeclared fixture tolerances
(relative 1e-5, absolute 1e-7 in the relevant pN/nm/turn units, with derivative
step-size sensitivity reported). A failure stops inference for that regime.
All 72 parameter curves, including rejected regimes, must appear in the output
ledger. Fully plectonemic zero-axial-extension branches must be labelled as a
limitation of this approximation, not a literal prediction for the chromosome.

The existing high-force expansion is not quantitatively controlled near
0.25 pN. This is a conditional feasibility calculation, not reproduction of
Purohit Figure 5 or validation of the approximation against experimental data.
No melting override, fitted P, fitted Harju gain or selected successful
parameter subset is permitted.

### C. Sampling mathematics and offline feasibility

Audit T_k(x)_i=x_(i+k mod n), with the material patch held fixed. Establish or
identify the missing conditions for bond closure, hard support/component,
reference measure, inverse proposal probabilities and detailed balance. Derive
the Metropolis acceptance and any finite-orbit conditional estimator rather
than assume unit acceptance or unweighted pooling of patched data.

On the same <=128 archived geometries, enumerate these finite label orbits
deterministically and check energy/profile identities. Report conditional
acceptance/variation only as an offline diagnostic; no new Markov chain runs.
Supply a small exactly enumerable fixture with nonuniform weights to detect
an incorrect estimator. Pointwise variance reduction, if established, is not
automatically a reduction in Markov-chain asymptotic variance.

Acceptance: prove the proposed target-preserving rule under explicit assumptions,
or name the exact missing support/measure lemma. Recognize that cyclic shifts
leave Rg and writhe unchanged and cannot by themselves resolve the observed
fine-mesh global failures. No reclassification of the original diagnostic
decisions or equilibrium claim follows from this work.

## Evidence, provenance and validation

Record source commit, script hashes, exact input hashes/indices, parameter grid,
software versions, numerical tolerances and failed checks in a fresh output
directory. Open native production databases read-only. Use authenticated
production inputs and their existing receipts; do not rewrite historical data,
kernel files, RNG streams, manifests or reported gates.

Literature inputs are assumptions with provenance, not one jointly calibrated
parameter set. The shared `Literature_Values.docx` (Drive ID
`14n0LLK0xxYd4k7O78OTN2i1rLRkKJgQR`, read 15 November) supplies a useful
reading map; recheck original sources before making numerical experimental
claims. Existing retained Wei excerpts and their summary discrepancies remain
documented in [the source audit](SUPERCOILING_TEST_DIRECTION_20261112.md).

Maintain three separate labels in the report: analytical result under stated
assumptions, deterministic numerical evidence, and biological hypothesis.
Agreement in normalized signs is not a Harju fit. Axial extension is not
Harju's mean 40-kb Euclidean endpoint distance. A spatial loop contact alone
does not establish torsional insulation.

## Scope, cost and confirmation

This is a mathematical/deterministic study using existing model equations and
saved geometries. Maximum 25,000 two-phase evaluations including fixtures,
128 archived geometries, one CPU worker per calculation, 120 seconds per
numeric command, and 20 minutes total numerical wall time. Stop and retain
partial outputs if a cap or validation gate fails; do not escalate budgets
automatically. Analysis/implementation and writing are expected to take roughly
one working session, with the compute budget much smaller than production MC.

Output locations after confirmation: `analysis/signed_supercoiling_20261115/`
for standalone analysis/fixtures/results, and
`docs/NUMERICAL_MATH_RESULTS_20261115.md` for the report. Reuse project plotting
conventions; export PNG and PDF with source tables for presentation figures.

**Confirmation requested now, before executing this new investigation.** It
authorizes the three bounded work packages and routine GitHub progress/results
publication. It does not authorize new stochastic production, cluster jobs,
new sampler integration, chromosome rewrites, a full Purohit boundary-value
solver, explicit fork/precatenane dynamics, or a broad literature campaign.
Any of those next stages needs a concrete subsequent brief and confirmation.
