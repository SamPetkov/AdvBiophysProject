# Final dark scientific synthesis — 24 October 2026

This file records the scientific content of the final dark release. It contains no draft correspondence or administrative notes.

## Source paper in one minute

Harju *et al.* combine synchronized time-course Hi-C with origin-separation microscopy to infer maximum-entropy ensembles of partially replicated *Caulobacter crescentus* chromosomes. Independent tagged-locus microscopy supports the inferred large-scale organisation. Origin pulling and loop extrusion explain important global features, but not the inferred local fork response: extension behind the forks, compaction ahead and recovery over roughly 10–20 minutes. NAP eviction/rebinding and positive supercoiling are plausible mechanisms; their local effects are represented phenomenologically in the final coarse-grained spring model.

## Conceptual contract

Three levels must remain distinct:

1. **Molecular bookkeeping:** binding capacity, bound protein and free protein. Replication creates binding sites, not protein.
2. **Effective torsional load:** a reduced transport/removal field, not automatically linking number, twist, writhe or signed superhelical density.
3. **Geometry:** the paper's mean segment-distance statistic, not occupancy, contact probability or radius of gyration.

A local occupancy excess relative to distant DNA can coexist with depletion relative to the initial state; neither statement determines chromosome compaction without a mechanical map.

## Result 1: moving-fork speed can discriminate response classes

For local exponential recovery behind a fork of speed `v`, the genomic wake length is `v*tau`. For a distinct diffusing/removing ahead field satisfying `D s'' + v s' - kappa s = 0`, the decaying length is

`ell_ahead = 2D / (v + sqrt(v^2 + 4D kappa))`.

Holding all other parameters fixed, a faster fork lengthens the recovery wake but shortens the ahead-load profile. In the retained coupled-model speed sweep, the fitted ahead-load length decreases approximately `65 -> 50 -> 33 kb` for `13 -> 26 -> 52 kb/min`. Disabling occupancy-dependent load removal broadens the profiles; doubling the spatial resolution and halving the time step changes the fitted full-model lengths by less than 1%.

These are simulated effective-load lengths, not fitted chromosome-extension lengths. The paper's 50–100 kb ahead interval is an averaging window, not an independently inferred exponential decay length.

## Result 2: molecular shortening need not imply compaction at every scale

A force-free persistent-chain control combines a hypothetical 10% contour shortening with a persistence-length increase from 40 to 70 nm. Sixteen thousand paired samples measure the mean end-to-end distance directly. Short segments contract while sufficiently long segments extend. In the limiting regimes, the ratio approaches the contour multiplier `q` for short nearly straight segments and `sqrt(pq)` for long Gaussian segments.

This is a counterexample to a universal occupancy-to-compaction rule. It is not an in-vivo chromosome prediction because confinement, bridging, self-avoidance, force and explicit topology are omitted.

## Feedback and topology controls

Topology-sensitive binding and occupancy-dependent load removal form a negative feedback loop. The minimal local instantaneous model has one stable equilibrium under the stated positive-rate assumptions, but a geometric readout can still be non-monotonic when direct binding and load removal contribute with competing signs.

A positive increment to an initially negative topological baseline need not immediately increase the magnitude of supercoiling. Therefore a nonnegative excess-load variable should not be silently treated as an absolute positively supercoiled state.

## Presentation selection

The eight-minute deck develops one argument:

- the source paper provides a validated fork-associated structural response;
- moving-fork speed yields a mechanism-discriminating prediction;
- a mechanical model is required to translate occupancy or load into the measured geometry;
- a decisive test should jointly perturb, measure and predict an uncalibrated condition.

The deck contains 9 main slides totaling 480 seconds and 6 backups. It uses a dark navy theme, Okabe–Ito colours, no chart gridlines and no grey divider lines.

## Claim boundary

The completed calculations are analytical and numerical mechanism tests. They are not a fit to Harju's inferred profiles, experimental validation, an explicit twist–writhe chromosome simulation or proof of a unique molecular mechanism. The source basis is the supplied main paper posted 8 April 2025 and its supplement.
