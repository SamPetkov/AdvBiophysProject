# Return to the original supercoiling question: test design

12 November 2026. Working research brief and evidence review, continuing the
confirmed overall project brief and the user's request to explore the earlier
GitHub research directions. Base inspected: `361aea2`.

**Subsequent confirmed Stage 1:** the
[localized prototype and execution checks](LOCALIZED_STAGE1_RESULTS_20261112.md)
have completed: 43 tests and eight 200-proposal pilot cases pass; independent
energy replay matches the saved data. The
[larger sampling brief](LOCALIZED_SAMPLING_BRIEF_20261112.md) is a separate,
unexecuted checkpoint. This earlier review's proposed controls remain its
scientific rationale; no material-effect result follows from the pilot.

## Scope of this pass

Review GitHub issues/discussion documents and existing implementations;
recheck retained mechanical data arithmetic, original scoped tests, and a
small finite-dimensional twist-minimization identity. Deliver a concrete
mechanism/control matrix, an evidence correction and a proposed next model.
This is a bounded design/evidence audit, not a new sampler campaign or a
chromosome-model rewrite. Each numerical command is capped at 120 seconds,
one CPU worker. No new physical parameters are fitted.

The small analytical check assumes fixed inextensible segments, prescribed
material/natural-twist profiles, common centreline support and fast Gaussian
twist equilibration. All angles are radians; linking/writhe are turns;
persistence and contour lengths share a length unit. Its exact statement
and independent numerical check will be kept separate from biological claims.

The next heterogeneous-rod implementation and any stochastic production
require their own confirmed model/budget checkpoint under the supplied
AGENTS.md. This pass prepares that checkpoint; it does not silently start it.

## What the earlier GitHub direction actually was

[Issue #1](https://github.com/SamPetkov/AdvBiophysProject/issues/1) asks for a
finite-pool NAP model, fork-localized load injection, transport/removal,
topology-sensitive affinity, optional occupancy-dependent removal, and the
corresponding controls. Its acceptance criterion is a joint explanation of
ahead localization, depleted/recovering wake and length/time scales. It
explicitly distinguishes its effective load from twist, writhe and torque.
The issue remains open; the two November comments already record failed
geometry/identifiability tests and incomplete molecular validation.

[Issue #2](https://github.com/SamPetkov/AdvBiophysProject/issues/2) asks what
geometric relaxation identifies. Its existing comment correctly leaves
biological covariance and rate identification open.

The broader directions are in [research_directions.md](research_directions.md),
the [7 November discussion guide](discussion_guide_20261107.md), and the
[source-based revision](uploaded_sources_revision_20261025.md). They connect
binding history, mechanical sign, transport, observation/inference and
genomic heterogeneity. The newest ring sampler is a tool for this question,
not a replacement of it.

| Original direction | Evidence already present | Useful next discriminator |
|---|---|---|
| Coupled recruitment/load feedback | `analysis/coupled_front` implements the effective-field model and controls | Replace the arbitrary geometry proxy with a validated response; do not rename load as linking |
| Occupancy/history | Source-grounded inherited profiles and finite protein bookkeeping | Match initial occupancy/history and supply before attributing localization to stress affinity |
| Local material mechanics | Uniform rod controls; archived bending/contour measurements; direction-correlation test | Localized material patch, fixed-link versus genuinely torque-relaxed comparison |
| Catalytic regulation | Primary assay motivation and reduced gate/removal controls | Separate actual linking-changing events from passive reference-twist changes and enzyme-free mechanics |
| Fork-speed response | One-field analytical front/wake counterexample and feedback/export controls | Controlled speed perturbations with matched clearance/occupancy; opposite trends alone do not identify two mechanisms |
| Relaxation clocks | Exact occupancy/mechanical two-clock ambiguity | Joint occupancy and geometry trajectories; a fitted 16-minute geometric time is not an off-rate |
| Inference/density/SMC | Deposited ensembles, released author summaries, matched readout checks | Both arms, ahead and wake, all declared scales, matched fork progression and reference conditions |

## What is still missing in the original coupled pilot

The existing October pilot solves protein and effective-load bookkeeping,
but its output `e=A*occupancy_response-B*load_response` contains imposed
mechanical gains/signs. It is not Harju's mean Euclidean distance. The closed
pool default gives extension on both sides; adding the assumed matched
protein supply changes that example's proxy signs. These are documented
conditional scenarios, not a physical explanation of the chromosome pattern.

It also records load lost when a fork crosses a bin. That ledger is useful
numerically, but it is not a parent/daughter DNA-linking conservation law.
New curves from that proxy alone cannot complete issue #1.

The important next question is therefore:

**Does localized GapR-like material action have a spatial mean-distance
response that depends on the torsional constraint, and can a justified
version of that response improve the joint chromosome comparison?**

Keep stiffness, preferred twist and catalytic linking relaxation as separate
mechanisms. Do not require any of them to compact DNA by construction.

## Correction: selected Table S1 data were already retained

The recent blanket statement that Table S1 was unavailable was too broad.
The October source audit had already read a user-supplied workbook and
committed [numeric excerpts](../analysis/source_grounded_revision/source_values.json),
with sheet/cell ranges and original workbook SHA256
`ce81ab2e5436d6ac218fbb4e7bf1bbbc00e99c1739eb2d0c2e144441f50768ed`.
These cover Fig.3c bending persistence, Fig.3d contour length and selected
BLI washout rows. The complete workbook was not found/reacquired in this
pass. Its recorded historical digest is not fresh authentication of that file.
The recent web-download failures remain genuine failures, not proof that
all numerical information is absent.

The new [excerpt audit](../analysis/research_direction_audit_20261112/results/retained_wei_excerpts_audit.json)
reproduces all 16 retained mechanical rows' arithmetic. Listed means include:

| GapR concentration | Bending persistence (nm) | Contour length (micrometres) |
|---:|---:|---:|
| 0 nM | 39.440960 | 3.290943 |
| 800 nM | 65.575282 | 3.137956 |
| 1400 nM | 71.600797 | 3.005177 |

The reported summaries at rows **56 and 70** disagree with means of the
listed retained replicates, as already flagged in October. Both versions
remain preserved. Many reported errors match population-SD/sqrt(n), not
the conventional sample SEM. No unknown pairing/covariance is invented.
The excerpt does not supply a complete torsional-stiffness/natural-twist
calibration or a concentration-to-occupancy map.

As an explicitly free, long-Gaussian-chain limiting calculation, plugging
the 800-nM means into `mean_distance_ratio=sqrt(A1*L1/(A0*L0))` gives
**1.2591**, despite shorter contour. This is not a chromosome prediction or
a paired experimental estimate. It illustrates why ordinary stiffness and
contour changes need their own control when testing supercoiling.

## An exact restriction on a proposed spatial twist patch

For any finite number of fixed segments, take `ell_i>0`, `C_i>0`,
`a_i=C_i/ell_i`, natural twist angles `theta0_i`, and

```text
U_tw = (1/2) sum_i a_i*(theta_i-theta0_i)^2,
sum_i theta_i = 2*pi*(N-W),
H = sum_i theta0_i/(2*pi),  S = sum_i 1/a_i = sum_i ell_i/C_i.
```

`theta` is in radians, `N,W,H` in turns, `S` dimensionless and `U` in kBT
units. Use one declared natural-link reference; these variables are not
silently mixed with a physical duplex's absolute bare helical turns.

For fixed centreline/writhe and prescribed material profiles, strict
convexity gives the unique minimizer

```text
theta_i = theta0_i + 2*pi*(N-W-H)/(a_i*S),
U_tw,min = 2*pi^2*(N-W-H)^2/S,
tau/kBT = a_i*(theta_i-theta0_i) = 2*pi*(N-W-H)/S.
```

Substitution satisfies the constraint and gives the stated energy; positivity
of every `a_i` proves uniqueness. In the Gaussian thermal integral, the
additional determinant factor depends on the fixed material profile but
not on centreline shape for these fixed bonds. It cancels within each
normalized shape distribution.

Consequently, **two fixed profiles with equal H and S, the same bending
profile A(s), geometry support and reference measure have the same shape
target in this model**, even if their C/natural-twist patches are at different
places. Local twist strain can differ. Merely moving such a patch cannot
create a distinct spatial shape effect here. Local bending changes, explicit
twist–bend/frame coupling, boundary constraints or nonequilibrium transport
are different assumptions, requiring their own models.

This identity does not apply without qualification when binding/material
states fluctuate: profile-dependent determinant and binding free energies
then enter their statistical weights. It also does not assert a local,
additive writhe law for a branched chromosome.

An independent dense constrained-quadratic solve passes all **48** small
fixtures, including zero residual and both load signs; maximum energy
disagreement is `5.69e-14 kBT`.
[Fixture data](../analysis/research_direction_audit_20261112/results/twist_equivalence_control.json).
This is numerical verification of the implementation, separate from the
analytical convexity/substitution argument above.

**Zero excess is not a nick:** in a closed model with `N-H=0`, the twist
energy remains `2*pi^2*W^2/S`. A torque-relaxed/nicked model removes that
global constraint; the minimized twist energy is shape-independent in this
idealized model. The distinction must be explicit in the next experiment.

## The minimal informative test

Start with a static, localized stiffness patch and a 2x2 control matrix:

| | Bare A | Prescribed local A patch |
|---|---|---|
| Fixed actual linking | Constrained baseline | Patch under torsional constraint |
| Torque-relaxed | Relaxed baseline | Ordinary local-stiffness control |

Hold contour length, excluded volume, knot component and geometric boundaries
fixed in this first comparison. A patch amplitude can be a declared
data-informed sensitivity, with its assay-transfer limitation explicit;
protein concentration is not assumed to equal occupied fraction. Choose
patch length/location in material coordinates, not from the desired trough.

Measure the local mean Euclidean chord profile, preserving relative directions,
plus global geometry/writhe as diagnostics. Averaging every cyclic origin
would erase the localization one is trying to test. Compare the patch effect
between constrained and relaxed ensembles, rather than comparing only two
constrained conditions. A nonzero interaction is evidence for constraint
dependence within that rod model, not proof of GapR causality.

Use the equal-H/S twist-profile identity above as a deterministic null.
Subsequent preferred-twist, contour-shortening and catalytic controls must be
added separately. Do not rebrand a zero-effective-link closed ring as nicked.

This is the first **mechanical discriminator**, not a complete test of the
original GapR-assisted catalytic hypothesis. A negative stiffness-patch result
would not reject that route. Its later test needs explicit linking-changing
enzyme events or a separately declared signed coarse-grained turnover law,
with generation/transfer/removal and chemical-work ledgers. The torque-relaxed
control is not itself a model of a topoisomerase or its ATP-driven setpoint.

[The concrete next implementation/pilot brief](LOCALIZED_SUPERCOILING_BRIEF_20261112.md)
defines the model, checks and confirmation gate. No new production sampling
has been launched for it.

## What the eventual chromosome test must explain

The retained unfitted origin+SMC comparison at 60 minutes and 40-kb endpoint
separation gives the following **correlated inferred/model-mean contrasts**:

| Contrast (percentage points) | Harju right | Origin+SMC right | Harju left | Origin+SMC left |
|---|---:|---:|---:|---:|
| Ahead near minus far | -5.55 | -2.86 | -2.70 | -0.10 |
| Wake near minus far ahead | +2.40 | -5.17 | +6.82 | +3.00 |

[Native comparison/definitions](HYPOTHESES_AND_PROCIDA_20261109.md) ·
[saved contrast table](../Supercoiling/results/baseline_hypotheses_20261109/contrasts.csv).
Near centres are 30–150 kb, far 200–300 kb, with endpoint eligibility and
system-specific mean-fork registration. These bands differ from the earlier
pilot's 30–100-kb near band. Different source growth/fork histories remain
limitations. The table is retained evidence, not a fresh simulation or a
biological significance test.

A candidate needs one shared, physically stated readout and parameter set
across both arms, ahead/wake and 20/40/80-kb scales. Existing times/scales
have been inspected, so this is retrospective validation. A stronger causal
test needs an independent perturbation/condition: for example jointly measure
occupancy and geometry under distinct GapR/topoisomerase perturbations while
matching actual fork progression, copy density and initial organization.
Source perturbations can also change replication speed, so fixed laboratory
time alone is not a matched control.

Closed/leaky/transparent SMC boundaries remain hypotheses. Any moving-domain
coupling needs a signed parent/daughter/transfer ledger and separate enzyme
work. The 10–20-minute geometric recovery cannot by itself identify a binding,
polymer or topoisomerase timescale; the retained one-field and two-clock
counterexamples remain relevant adversarial controls.

## Checks completed in this review

[Receipt and replay command](../analysis/research_direction_audit_20261112/results/receipt.json):
14 source-grounded checks, 6 coupled-front checks and 12 discrimination checks
pass (**32 tests**), with RuntimeWarnings as errors. Sixteen mechanical
excerpt rows and 48 twist fixtures were audited. Total runner wall time was
8.20 seconds; each subprocess had a 120-second cap. No historical numeric
input, core simulation kernel or original biological data was altered.
