# Confirmed fixed-count localized-stiffness / torsion comparison

Prepared 12 November 2026. **Confirmed 13 November 2026:** the user answered
"Approve the bounded study" to the updated costed brief. See the
[approval record](LOCALIZED_PRODUCTION_APPROVAL_20261113.md). Production
will execute in a fresh root under the unchanged matrix and caps below.

**Executed:** all 36 blocks and 14.4 million proposals completed, followed by
native authentication and diagnostics. The
[completed report](LOCALIZED_PRODUCTION_RESULTS_20261113.md) retains six
groups' tracked diagnostic failures and withholds all primary interaction
intervals. The fixed-count study is complete; the supercoiling interaction
remains inconclusive. No extension was launched.
The [confirmed Stage 1](LOCALIZED_STAGE1_RESULTS_20261112.md) is complete.
This is its separate production checkpoint, required by the user's AGENTS.md
and the Stage 1 brief before a long campaign. The complete model, data,
recording implementation and cost checks must be reviewable before launch.

**Preparation update:** the [recording/restart gate](LOCALIZED_RECORDING_RESULTS_20261112.md)
has passed twelve focused tests, exact archived replay and synthetic storage
checks. The separate campaign runner and aggregate diagnostics remain to be
implemented and validated at that earlier checkpoint. They have now passed
the [13 November campaign software gate](LOCALIZED_CAMPAIGN_SOFTWARE_RESULTS_20261113.md),
with eleven integration tests, archived dispatch and full-size synthetic
diagnostics. The separate long-run approval has now been supplied.

## Question and deliverables

Does a local bending-stiffness patch have a different mean Euclidean
distance effect at fixed linking than under torque relaxation, with all
other declared mechanical inputs matched? Deliver full local profiles,
predeclared interaction contrasts, independent-chain diagnostics, numerical
uncertainty, both meshes and every unsuccessful/incomplete case.

Passing diagnostic gates is numerical evidence, not proof of equilibrium,
continuum convergence or a GapR mechanism. No desired effect sign is required.
An unresolved effect or failed mixing is an acceptable outcome; extra draws
must not be triggered merely to obtain a passing threshold.

## Model and boundary conditions

Keep the Stage 1 energy, interface convention, geometry/support and material
profiles unchanged: `L=1`, equilateral 48/96-vertex closed polygons, radius
`.0015 L`, conditioned bond-direction measure and the same noncrossing
component. Bare `A=.1 L`, physical `C=.2 L`; the patch is `[0,L/4)` with
factor `1.6626188030963334` on A alone. Fixed linking uses N=2 and H=0.
Torque-relaxed uses `actual_link=None` and omits the global twist penalty,
while retaining positive physical C. Neither contour shortening, binding,
fork motion, confinement, SMC nor catalysis is introduced.

Lengths share the arbitrary contour unit; energies are kBT, linking/writhe
turns and natural material angles radians. Proposal indices are not physical
time. The assay-derived ratio/patch fraction remain prescribed sensitivity
inputs, not occupancy or chromosome calibration.

At each mesh compare bare-fixed, patch-fixed, bare-relaxed and patch-relaxed.
Four independent production RNG streams per group start from the corresponding
four authenticated archived baseline endpoints. These starts are not claimed
equilibrium for changed targets. Discard a fixed **50,000 proposals/chain**;
then retain **400,000 proposals/chain**. There are 32 chains and **14,400,000
total local proposals**, of which 1,600,000 are warmup. The earlier 1600-proposal
pilot is not counted as independent production data.

Seeds are `202611122000+1000*(n==96)+100*condition_index+chain_index`, in the
Stage 1 condition order. Proposal-generation/chunk and RNG-continuation
conventions must be frozen in the production driver before execution.
Restarts retain state and RNG and preserve exact prefixes; no reseeding,
selective tails or replacement of failed chains is permitted.

## Readout and analysis

For material midpoint `g`, let `d_q(g)` be the actual Euclidean separation
at quarter contour. Primary interaction is

```text
I(g) = [E d_q(g)|patch,fixed - E d_q(g)|bare,fixed]
       -[E d_q(g)|patch,relaxed - E d_q(g)|bare,relaxed].
```

Report both constituent changes, Delta_fixed and Delta_relaxed, alongside I.
The [exact response identities and sign counterexample](LOCALIZED_RESPONSE_IDENTITIES_20261112.md)
show why I<0 alone does not establish compaction: both distances can increase.
Compaction of the constrained rod separately requires Delta_fixed<0 with its
own diagnostic/uncertainty checks. Neither claim identifies a GapR mechanism.

Predeclare primary midpoints **g/L=1/8** (chord spans the patch) and
**g/L=5/8** (opposite chord). Retain complete quarter/half profiles and
midpoint coordinates as secondary outputs. Use mean norms, not RMS or norm
of mean coordinates; overlapping origins are not independent replicates.

Record global scalars and local profiles every 50 proposals including
rejections; save actual XYZ polygons at least every 1000. The Stage 1 prototype
currently derives profiles from every saved shape. Its production recording
extension must be tested against the archived variates/states so that profile
recording does not alter the transition kernel. Buffer/append data with
bounded checkpoint cost; do not rewrite the entire growing archive every 50
proposals. Authenticate final native arrays and preserve the intermediate
checkpoint/continuation ledger.

Track writhe, total/bending energy, Rg, mean quarter/half chord and the two
primary local chords. Every four-chain group must meet the original
rank/folded Rhat<=1.01, bulk/tail ESS>=400 and no-stuck-half rules for these
tracked quantities before a primary interaction is interpreted. Retain
pointwise diagnostics for the secondary profiles; passing a primary point
does not certify every profile point. All four contributing groups must
pass for the corresponding interaction. The known old fine-baseline failure
must remain visible, not be erased by different labels.

Report conditional numerical MCSE and pointwise two-MCSE intervals, with
covariance assumptions for the four-mean contrast explicit. Shared starting
states are not biological replicates or a guarantee of stationarity. The
prospective numerical resolution target is **0.005 L** in a primary
interaction, not a biologically calibrated effect threshold. Broad intervals,
failed diagnostics or insufficient resolution mean inconclusive, not evidence
that the biological mechanism is absent. No simultaneous biological confidence
band or multiplicity-adjusted causal claim follows from pointwise MCSE.

Check both meshes without silently applying the optional open-chain bending
calibration. Agreement between two meshes is not a continuum proof. Report
all model/mesh differences; no per-origin/time/arm amplitude fits are added.

## Cost and fixed execution blocks

The [machine-readable planning calculation](../Supercoiling/results/localized_stage1_20261112/cost_projection.json)
uses the worst mesh-specific post-JIT pilot target-function wall time per
proposal, including its small checkpoint/reference costs:

```text
projection = 30 s startup + 2.5 * measured_seconds_per_proposal * block_count
planning gate <=520 s; hard execution cap <=600 s/block; <=4 CPU workers.
```

Each block advances four independent chains of **one** condition in parallel.

| Mesh | Fixed per-chain block sizes | Split of warmup/production | Blocks across four conditions | Planning seconds/block |
|---|---|---|---:|---:|
| 48 | 3 x 150,000 | First:50k warm+100k retained; then 150k+150k retained | 12 | 441.61 |
| 96 | 6 x 75,000 | First:50k warm+25k retained; then 5 x 75k retained | 24 | 440.83 |

All boundaries align to 1000-proposal checkpoints. Blocks continue the same
histories; they do not create new chains. Total: 36 blocks, about **1.94 h
nominal**, **4.41 h under the planning formula**, maximum **6 h sum of caps**,
on at most four local CPU workers. No paid service, GPU or remote submission.
The estimates are uncertain: 200 proposals/case, validation-warmed caches and
tiny archives do not bound future adaptive-screen/storage costs.

**Native-analysis cost clarification (13 November):** the proposed execution
software adds a separate 1200-s cap for native-chain authentication and full
aggregate diagnostics after sampling. The sum of block caps remains 6 h;
block plus analysis caps sum to 6 h 20 min, excluding preparation and small
termination/receipt overhead. The 1.94/4.41-h estimates describe sampling
planning, not the measured whole workflow. Full native audit cost is not
inferred from synthetic IID diagnostic timings. See the
[software-gate brief](LOCALIZED_CAMPAIGN_SOFTWARE_BRIEF_20261113.md).

Before stochastic production, validate source-frozen recording/continuation,
the planned storage layout and bounded cost checks against archived variates
or explicit synthetic storage fixtures, clearly labelled as such. If that
gate fails, stop and revise the brief; do not alter counts after seeing new
physical outcomes. Stop and preserve partial receipts if a source/energy/
geometry check fails or a block exceeds its cap. No incomplete/truncated
matrix is relabeled as the completed fixed-count study.

## Acceptance and next boundary

The study is complete only when the declared matrix has executed and its
native outputs/replay/diagnostics have been reported, including failures.
Any claim about the interaction is separately gated by diagnostics and
resolution. Further sampling, new Hamiltonians or a retuned patch require a
new checkpoint rather than automatic extension.

Even a resolved interaction is a rod-model result. Coupling it to Harju still
requires matched boundary/scale coarse-graining and the joint ahead/wake,
both-arm tests in the original-direction review. The torque-relaxed control
is not an enzyme model; the catalytic hypothesis remains a separate route.
