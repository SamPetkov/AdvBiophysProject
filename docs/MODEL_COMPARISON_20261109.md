# What the GapR candidates predict, and what the source data reject

## Common target and evidence level

The target is the source mean Euclidean distance between genomic endpoints
40 kb apart, normalized by its own zero-time ensemble mean. The new target
was recomputed from the deposited Full MaxEnt conformations. It is an
inference output constrained by Hi-C/microscopy, not a direct measurement
of molecular DNA extension or linking number. Positions are registered
to the source's two fork positions on the 10-kb grid.

The existing `model.py` / `geometry.py` pilot supplies a conditional Gaussian
polymer observation of a turn-density proxy. This is distinct from the newer
dimensioned `two_phase.py` / `loop_gate.py` free-energy controls. The latter
predict force-clamp extension and cannot be substituted into this chromosome
distance comparison without a justified observation operator.

## Frozen parameters: the existing pilot fails the magnitude check

No parameters were fitted for [the first comparison](../Supercoiling/results/harju_20261109/receipt.json).
Five existing alternatives were run with the same 40-kb statistic. Across
30/45/60 minutes and both arms, spatial profile RMSE was 8.25 percentage
points for no SMC, 14.20 for transparent/open SMC, 14.85 for pushing SMC,
12.43 for the GapR binding surrogate and 11.01 for GapR plus topo enhancement.

At 60 minutes the observed near-minus-far contrasts were -6.60 and -3.19
percentage points. The frozen GapR+topo pilot predicted -18.79 points for
both arms. Its correct qualitative sign does not establish a quantitative
explanation. The imposed symmetric window cannot reproduce arm-specific
sequence effects, and it contains no behind-fork recovery domain.

## Equal-budget retrospective calibration

The second comparison fitted three common nuisance parameters to only the
right-arm 30-minute 40-kb profile: effective diffusivity, basal clearance,
and plectoneme-contact spring strength. The search used 24 coarse starts
followed by four bounded least-squares starts, with the same budgets and
bounds for every route. The other arm, other times and 20-/80-kb endpoint
separations were checked without refitting. These source means had already
been inspected; this is retrospective cross-validation, not an independent
or prospective biological test.

| Route | Calibration RMSE (percentage points) | Other-time/arm/scale RMSE (percentage points) |
|---|---:|---:|
| No SMC, torsional/contact proxy | 3.45 | 2.89 |
| Transparent/open SMC | 11.40 | 8.74 |
| Pushing SMC | 11.40 | 8.74 |
| GapR binding surrogate | 11.40 | 8.74 |
| GapR + topo surrogate | 11.40 | 8.74 |

The added single-loop Gaussian constraint itself produces a large geometric
trough absent from the inferred profile. At the best GapR fits the extra
plectoneme contacts are inactive and the three-parameter Jacobian has rank
zero. Those returned biochemical parameter values are **not identified
estimates**. A coarse global screen was included because a local optimizer
can otherwise stop on this flat threshold plateau.

This result challenges the pilot's chosen geometry/transport mapping. It
does not exclude bacterial SMC, GapR or topoisomerases in the cell. The
smaller error of the no-SMC proxy is not a discovery that SMC is absent;
the candidate contact law and fixed SMC spring are uncalibrated hypotheses.
No biological significance level or mechanism probability follows from the
RMSE of correlated inferred means.

[All parameters, bounds and diagnostics](../Supercoiling/results/calibration_20261109/receipt.json)
and [spatial predictions](../Supercoiling/results/calibration_20261109/profiles.csv)
are retained. No per-time gain was fitted.

## Independent-force challenge to the dimensioned mechanics

The width-constrained two-phase control uses the approximate eight-turn
positive buckling width at 0.25 pN as calibration. With the same P at 0.5 pN
it predicts about 11.8 turns, rather than the primary text's approximate
15-turn width. The fixed-P null predicts a marked concentration-dependent
width decrease. [Forward calculations](../Supercoiling/results/wei_force_20261109/receipt.json)
make both assumptions explicit.

This is a useful challenge, not a high-precision fit: authentic Table S1
values/errors remain unavailable, contour shortening is not fitted, and the
first-order high-force expansion is not controlled quantitatively at these
forces. A force-dependent plectoneme constitutive law must include its force
derivative in the extension; changing P(f) in one formula alone would break
thermodynamic consistency.

## Consequence for 3D work

Preserve the original polymer baseline as a source reproduction. Do not
promote the current one-loop Gaussian readout into a validated 3D GapR
coupling, or use an adjustable local spring contraction as a molecular
explanation of the same contraction used to fit it. The next physical stage
needs the scale, topology, recruitment and observation requirements in
[the 3D specification](../Supercoiling/3D_MODEL_SPEC.md).
