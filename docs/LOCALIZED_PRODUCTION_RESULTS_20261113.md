# Localized stiffness and torsional constraint: completed bounded study

13 November 2026. **All 36 blocks and 14.4 million proposals completed; the
supercoiling interaction remains inconclusive under the predeclared gates.**
Only two of eight groups pass all eight tracked diagnostics, both torque-
relaxed controls at n=48. Every primary interaction interval is withheld.
The valid coarse torque-relaxed comparison resolves increased distance at
the patch; it does not establish the fixed-link response or a GapR mechanism.

This executes the [confirmed brief](LOCALIZED_SAMPLING_BRIEF_20261112.md) under
the [explicit human approval](LOCALIZED_PRODUCTION_APPROVAL_20261113.md).
No extra proposals, replacement chains, retuned targets or relaxed thresholds
were used. No further sampling was launched after the fixed matrix.

[Native analysis](../Supercoiling/results/localized_production_20261113/analysis.json) ·
[analysis command/cap receipt](../Supercoiling/results/localized_production_20261113/analysis.wrapper.json) ·
[compact numerical summary](../Supercoiling/results/localized_production_20261113/summary/summary.json) ·
[group diagnostic CSV](../Supercoiling/results/localized_production_20261113/summary/group_diagnostics.csv) ·
[primary contrast CSV](../Supercoiling/results/localized_production_20261113/figures/primary_contrasts.csv).

## Model, data and fixed execution

At each mesh, n=48 and n=96, compare bare/patch material crossed with fixed
actual linking N=2 or released global twist constraint. All polygons are
equilateral closed rings with L=1, hard nonadjacent clearance >0.003 L and the
same declared noncrossing component/reference measure. Bare A=.1 L, physical
C=.2 L, natural turns H=0. Patch edges [0,n/4) have A multiplied by
1.6626188030963334; C stays positive in both ensembles. The assay-derived
ratio remains a prescribed sensitivity, not measured occupancy or chromosome
calibration. Contour shortening, binding kinetics, fork motion, confinement,
enzymes and SMC are absent.

The governing bending/twist expressions, interface convention and target-
measure qualifications are unchanged from
[Stage 1](LOCALIZED_STAGE1_RESULTS_20261112.md). A torque-relaxed shape target
is distinct from closed zero effective linking, which still penalizes writhe.
MC proposals are not physical time. These quarter/half-contour ring chords
are not Harju's 40-kb chromosome statistic.

Four independent declared RNG streams per group start from the corresponding
four authenticated archived baseline endpoints. Every chain executes exactly
50,000 warmup plus 400,000 retained proposals, using the frozen 50-proposal
batches. Local profiles/scalars are recorded every 50 proposals including
rejections; XYZ every 1000. There are **256,000 retained scalar/profile rows**,
with 8000 per chain. The native archives retain 14,400 XYZ/checkpoint states
including warmup. No unsaved intermediate shapes are invented.

The [manifest and exact source inventory](../Supercoiling/results/localized_production_20261113/manifest.json)
bind the approved brief snapshot, original parent receipts/native hashes,
32 seeds, initial genesis/native hashes and 21 frozen source files. The
[36-block ledger](../Supercoiling/results/localized_production_20261113/blocks/)
retains actual starts, human approval notes, worker receipts, logs and exact
continuation-prefix hashes. All 32 native SQLite files are retained. Earlier
validation fixtures and original numerical data remain intact.

## Diagnostic decisions

The unchanged gates require rank/folded split Rhat<=1.01, bulk/tail ESS>=400,
four chains and no constant chain/half-chain. All eight tracked scalars must
pass before that group's primary/local inference is eligible. Full quarter/
half-profile points have their own additional gates. Different origins are
coordinates within a polygon, not independent replicas.

| n | Condition | Max tracked Rhat | Min bulk ESS | Min tail ESS | All tracked gates |
|---:|---|---:|---:|---:|---|
| 48 | Bare, fixed | 1.02839 | 239.1 | 712.2 | Fail |
| 48 | Patch, fixed | 1.01117 | 217.1 | 472.1 | Fail |
| 48 | Bare, relaxed | 1.00671 | 592.7 | 1126.8 | Pass |
| 48 | Patch, relaxed | 1.00870 | 599.8 | 1059.5 | Pass |
| 96 | Bare, fixed | 1.04142 | 94.8 | 353.3 | Fail |
| 96 | Patch, fixed | 1.01295 | 132.8 | 244.7 | Fail |
| 96 | Bare, relaxed | 1.01705 | 272.4 | 560.9 | Fail |
| 96 | Patch, relaxed | 1.01503 | 250.2 | 553.0 | Fail |

In the coarse bare-fixed group, the original global observables and mean
half chord pass, but both primary **local** chords fail. Thus a global-only
diagnostic would have missed the inadequacy for the requested readout.
The coarse patched-fixed group also fails Rg. Fine groups have additional
global failures; the known fine-baseline warning is not resolved by this run.
Exact failed fields and all 1216 diagnostic calls are retained in the JSON.

Both full profiles pass their pointwise gates for the two coarse relaxed
groups. Some individual fine points pass, but their groups' tracked failures
still prevent inference. A selected passing point cannot override these rules.
Passing diagnostics remain numerical checks, not equilibrium, irreducibility
or continuum proofs.

## Primary distance changes

The readout is a mean Euclidean quarter chord at material midpoint g.
The patch-spanning midpoint is g/L=1/8; the opposite midpoint is 5/8.
Define Delta_fixed=patch-minus-bare at fixed linking, Delta_relaxed likewise
under torque relaxation, and I=Delta_fixed-Delta_relaxed. The
[response-identity note](LOCALIZED_RESPONSE_IDENTITIES_20261112.md) explains
why an interaction sign alone cannot establish actual compaction.

| n | g/L | Delta_fixed/L | Delta_relaxed/L | I/L | Interaction interpretation |
|---:|---:|---:|---:|---:|---|
| 48 | 0.125 | +0.036236 | +0.024597 | +0.011639 | Inconclusive |
| 48 | 0.625 | +0.014564 | +0.005605 | +0.008959 | Inconclusive |
| 96 | 0.125 | +0.041426 | +0.025961 | +0.015465 | Inconclusive |
| 96 | 0.625 | +0.006121 | +0.009378 | -0.003258 | Inconclusive |

Except the two coarse relaxed changes, the table entries are **descriptive
means without inferential intervals**. All four I values fail the required
contributing-group gates. Their signs are not evidence for or against the
biological supercoiling hypothesis; the 0.005 L resolution criterion is not
certified. Apparent cross-mesh agreement or disagreement is not a convergence
conclusion when the relevant groups fail.

The eligible coarse torque-relaxed changes are:

- Patch-spanning: **+0.024597 L**, pointwise two-MCSE interval
  **[+0.020732,+0.028463] L**.
- Opposite: **+0.005605 L**, pointwise two-MCSE interval
  **[+0.001494,+0.009716] L**.

These resolve expansion in the specified coarse rod target, conditional on
stationarity/mixing and independent group mean errors. They are not biological
confidence intervals, a simultaneous profile band, or evidence that the fine
mesh or fixed-link comparisons are resolved. The experiment does not validate
the proposed supercoiling explanation against Harju's data.

## Profiles and figures

![Quarter-chord profiles and material/constraint contrasts](../Supercoiling/results/localized_production_20261113/figures/quarter_profiles.png)

Solid segments meet the required group/point gates. Dotted segments are
descriptive; no inferential bands are drawn there. Bands are pointwise +/-two
MCSE. Shading marks material patch positions, not a claim that every chord
there lies wholly inside the patch. Dashed guides mark the primary midpoints.
The panels share scales for comparison; the ring contour unit is arbitrary.

[PDF](../Supercoiling/results/localized_production_20261113/figures/quarter_profiles.pdf) ·
[SVG](../Supercoiling/results/localized_production_20261113/figures/quarter_profiles.svg) ·
[full group profiles](../Supercoiling/results/localized_production_20261113/figures/group_profiles.csv) ·
[all profile contrasts](../Supercoiling/results/localized_production_20261113/figures/profile_contrasts.csv) ·
[figure/source/input digests](../Supercoiling/results/localized_production_20261113/figures/receipt.json).
The exported PNG was visually inspected for labels, legends, scales and the
distinction between valid and descriptive curves.

## Geometry, execution cost and verification limits

All 36 blocks finish within their 600-s caps on at most four sampling workers.
Recorded block walls sum to **3657.29 s (60.95 min)**; the maximum is
**124.63 s**. Native authentication/analysis takes **431.84 s (7.20 min)**,
below its 1200-s cap. The sum excludes preparation, small controller/receipt
overhead, rendering and Git publication. The native databases total
337,440,768 bytes. Runtime uses the pinned Python-3.12/NumPy-2.3.5/Numba
environment with one BLAS/OpenMP thread per process.

Across the 14,400 recorded independent-reference checkpoints, maximum bond
drift is **5.682e-13 L**, minimum saved clearance **0.00300689 L** (>0.003 L),
and maximum recorded writhe/energy discrepancies are **2.154e-14 turns** and
**1.279e-13 kBT**. Native analysis authenticates the complete chunk ledger,
RNG-grid continuation and final database bytes, and rechecks checkpoint
energies/geometry through the independent NumPy route. Accepted, sweep-rejected
and energy-rejected proposal totals are 11,008,506; 354,605; and 3,036,889.
Acceptance frequency does not establish adequate mixing.

This does not independently replay every one of the 14.4 million acceptance
decisions or prove every continuous sweep/topology. The archived small replay
fixtures and frozen screened kernel remain part of the transition evidence.
The numerical match is not an analytical proof or calibrated chromosome model.

## Reproduction and next mathematical issue

The complete fixed-count study has been reported, including failed convergence
gates. No extra sampling is used to obtain a passing threshold. The next issue
is **mixing of material-local readouts under the constrained targets**, alongside
the fine groups' global failures. A useful separate mathematical investigation
would audit cyclic material-shift proposals and symmetry-pooled estimators for
homogeneous controls: prove the measure/support invariance and detailed balance,
then test any sampler fairly at a new fixed budget. Material coefficients must
stay fixed; a geometry-shift proposal would need its proper acceptance factor.
Unweighted symmetry pooling of patched data is not justified.
These are unimplemented candidate routes, not a claim that they solve mixing;
the previous natural-shift exchange comparison already failed to improve it.
No new campaign or algorithm change is authorized by this result.

Reanalyze retained outputs in a fresh location without new sampling:

```bash
python Supercoiling/analyze_localized_campaign.py --root Supercoiling/results/localized_production_20261113 --output .cache/localized_analysis_new.json
```

The source inventory must match the retained campaign; preserve historical
receipts and any cross-platform mismatch. Tables/figures can be regenerated
from the authenticated original analysis without rerunning the sampler:

```bash
python Supercoiling/summarize_localized_production.py --root Supercoiling/results/localized_production_20261113 --output .cache/localized_summary_new
python Supercoiling/render_localized_production.py --analysis Supercoiling/results/localized_production_20261113/analysis.json --output .cache/localized_figures_new
```

The runner's original `progress.json` label "awaiting_analysis" describes its
execution stage. The completed analysis wrapper and final summary linked above
are the evidence that authentication/diagnostics have subsequently finished.
