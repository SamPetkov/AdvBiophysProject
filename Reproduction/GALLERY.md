# Numerical figure reconstructions and model checks

These figures are redrawn from verified numerical inputs. Their layouts are
not pixel copies of the manuscript. The [registry](README.md) distinguishes
fresh coordinate postprocessing from released author MD summaries and new
simulations. Original image segmentation and MaxEnt inference remain pending.

## Contact-map output of the inference

All six Full MaxEnt conditions below were recomputed from deposited lattice
states and agree with the released maps. The separate Hi-C-only zero-time
control has an unresolved one-event-scale discrepancy; it is not hidden by
loosening the check tolerance.

![Fresh deposited-ensemble contact maps](Figure1/results/20261109/contact_maps.png)

## Microscopy validation

Raw coordinate processing and the resolution-conditioned model calculations
agree with 120 authenticated source tables (1,488 scalar values). Shading is
standard deviation, not a confidence interval.

![Coordinate validation](Figure2/results/20261109/coordinate_validation.png)

## Large-scale organisation and strand density

The MaxEnt positions and density histograms were freshly recomputed. The two
MD controls use released, authenticated 200-trajectory summaries.

![Figure 3 numerical panels](Figure3/results/20261109/figure3_panels.png)

## Local extension, recovery and ahead-fork compression

These numerical panels and all 58 Table S2 entries now come from fresh
postprocessing of the deposited conformations. The source 75-minute ahead
windows overlap; the plot preserves that source choice and labels it.

![Figure 4 numerical panels](Figure4/results/20261109/figure4_numeric_panels.png)

## Effective spring-modification model

The plots below are reconstructed from released author ensemble summaries.
They show prescribed changes of effective springs, not a molecular GapR
mechanism. The separate new CUDA run is documented under Figure 5 results.

![Figure 5 author-summary panels](Figure5/results/20261109/figure5_author_summaries.png)

## Newly executed original 3D source trajectory

One approximately 80-minute source schedule completed on CUDA, saving 80
finite configurations. These are actual coordinates, not a production
ensemble. Blue/orange show replicated copies; grey shows the parental region;
green shows SMC contacts. No DNA twist/writhe is represented.
[Movie and exact replay commands](Figure5/README.md).

![Original CUDA polymer trajectory](Figure5/results/20261109/single_source_80min_trajectory_snapshots.png)

## GapR candidate calibration and checks

Three nuisance parameters were fitted once per candidate, using one
40-kb profile at 30 minutes. Other scales/times/arms were checked without
refitting. These are retrospective model checks of an unvalidated contact
law. The strong trough from the pilot's single SMC loop is unsupported by
the target; see [the scientific interpretation](../docs/MODEL_COMPARISON_20261109.md).

![Conditional model comparison](../Supercoiling/results/calibration_20261109/calibration_checks.png)

PNG and editable SVG outputs are retained in the corresponding dated result
folders. All inferred-model means remain distinct from direct measurements.

## Closed-domain 3D geometry and energy controls

This new achiral reference-rod model is separate from the source chromosome.
Independent geometry, linking and energy checks pass; short Monte Carlo
trajectories have not established equilibrium. There is no calibrated GapR
or chromosome observation law. [Definitions, derivation and limits](../Supercoiling/CLOSED_DOMAIN.md).

![Closed-domain geometry and energy checks](../Supercoiling/results/closed_domain_landscape_20261109/geometry_energy_checks.png)

![Seed, mesh and proposal controls](../Supercoiling/results/closed_domain_landscape_20261109/sampling_controls.png)

## Unfitted density/origin/SMC baseline contrasts

These new diagnostics compare the same normalized mean Euclidean readout
using fresh inference summaries and released author MD means. They expose
joint ahead/wake failures, without a fitted geometry gain or a new production
ensemble. [Hypotheses and limitations](../docs/HYPOTHESES_AND_PROCIDA_20261109.md).

![Baseline contrast diagnostics](../Supercoiling/results/baseline_hypotheses_20261109/baseline_contrasts.png)
