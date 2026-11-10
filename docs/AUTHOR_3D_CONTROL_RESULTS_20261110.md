# Actual 3D chromosome controls: 10 completed runs and relaxation sensitivity

**10 November 2026.** Ten bounded CPU simulations of the pinned authors' 3D
chromosome force model completed, producing 120 saved configurations. The useful
scientific result is a sensitivity warning: the apparent generation-dependent
distance difference in a short lineage-1 comparison almost disappears when the
number of polymer integration steps per nominal source tick is increased
fivefold. The current short controls therefore do not justify interpreting that
difference as a stable biological effect of SMC inheritance.

Sources of numerical evidence are the
[campaign receipt](../Supercoiling/results/source3d_inheritance_cpu_20261110/receipt.json),
[authenticated analysis summary](../Supercoiling/results/source3d_inheritance_cpu_analysis_20261110/summary.json)
and [independent native-input verification](../Supercoiling/results/source3d_inheritance_cpu_analysis_20261110/native_lookup_verification.json).
The [source-method audit](AUTHOR_3D_CONTROL_AUDIT_20261110.md) explains the
observation operator, clock conventions, initialization and numerical limits.

## What was actually run

| Quantity | Completed configuration |
| --- | --- |
| Source revision | `dc4a0d00986ea15470a25f90b1d5ffd99da72902` |
| Model | Original source force laws, replication updater, confinement, tethers and SMC bonds; spring modification factors one |
| Spatial representation | 1620 beads per chromosome copy; two copies in 3240-position arrays |
| Declared conversion | 2.5 kb per bead, 50 nm per source spatial unit |
| Main comparison | Four native SMC lineages, each at generations 1 and 21, twenty integration steps per source tick |
| Sensitivity pair | Lineage 1 at both generations, one hundred integration steps per source tick |
| Source default for comparison | 3500 integration steps per source tick; it was not used in these short CPU controls |
| Initial relaxation | `500 × steps_per_sample`: 10,000 or 50,000 integration steps |
| Driven integration | 62 native input rows, 60 updates after the initial setup; 1200 or 6000 integration steps |
| Saved frames | Twelve per trajectory, 120 total; these are correlated configurations |
| Saved nominal time | 0.0333 to 0.9500 minutes, every five nominal source ticks |
| Platform | OpenMM CPU, two threads, one trajectory running at a time |
| Random streams | Explicit NumPy/Python seed `202611100 + lineage`; Langevin and velocity seeds use documented offsets |

The campaign orchestrator completed in **292.05 seconds**, including exact reuse
of the previously measured **17.71-second** lineage-1 generation-1 speed pilot.
The reused pilot is one of the ten trajectories, not an eleventh realization.
The sum of recorded child simulation wall times is 307.70 seconds; the campaign
clock excludes the earlier execution of the reused pilot and includes new
process overhead. The full declared campaign remained within its 600-second
cap. No paid compute, full published ensemble or new 80-minute source-default
trajectory was launched in this block.

Generation 21 denotes **inherited 1D SMC positions after twenty generations**.
Every 3D run starts from a freshly generated polymer conformation. It does not
represent twenty generations of inherited 3D chromosome geometry. The original
source model has soft excluded volume that permits crossings and contains no
explicit DNA twist, conserved linking variable or molecular GapR state.

## Descriptive distance results

For every saved frame, the analysis calculates the Euclidean endpoint distance
for each circular genomic midpoint on copy 0 and then takes its arithmetic
mean. Genomic separations 20, 40 and 80 kb use midpoint offsets ±4, ±8 and ±16
beads. The norm is taken before averaging; RMS distances and distances between
mean positions are not substituted.

At the last saved nominal time, 0.95 minutes, the means across the four
twenty-step lineage realizations are:

| Genomic separation | Generation 1 (nm) | Generation 21 (nm) |
| --- | ---: | ---: |
| 20 kb | 230.21 | 223.27 |
| 40 kb | 319.10 | 303.67 |
| 80 kb | 411.04 | 377.16 |

For the 40-kb quantity, individual lineage values span 303.65–327.47 nm in
generation 1 and 300.44–307.33 nm in generation 21. These are observed ranges
among four realized trajectories, not confidence intervals. The roughly
15.43-nm difference between the four-lineage means is descriptive only.

### Fivefold relaxation sensitivity

The same predeclared lineage-1 pair gives:

| Steps per source tick | Generation 1, last-frame mean 40-kb distance (nm) | Generation 21 (nm) | Generation 21 minus 1 (nm) |
| --- | ---: | ---: | ---: |
| 20 | 327.47 | 307.33 | −20.14 |
| 100 | 310.10 | 310.31 | +0.21 |

The generation difference changes markedly with the chosen relaxation
schedule. This is evidence that the short-control result is **not robust to
that numerical/physical timescale choice**. It does not prove that SMC
inheritance has no effect: both schedules are short compared with the source
default, and the fivefold sensitivity check has only one lineage per generation.
The same seed does not turn the different force histories into a biological
intervention or make the subsequent adaptive MD trajectories identical.

Increasing steps per tick changes both initial relaxation and polymer response
between 1D SMC/fork updates. It is not integrator-timestep convergence: the
variable Langevin tolerance remains 0.001 and the total MD time increases. The
twenty-step runs end at engine times 436.31–439.91 ps; the one-hundred-step
lineage-1 pair ends at 2149.11 and 2145.28 ps. Those are raw OpenMM clock readings
including initial relaxation, with no experimental biological-time conversion.

## What was verified

All 120 saved configurations and their saved potential/kinetic energies are
finite. The analyzer checks raw NPZ and receipt hashes, frozen wrapper and
author-source hashes, input-reference receipt hashes, the exact declared
ten-run plan, metadata agreement, source saved-frame schedule, fork indexing
and increasing engine clocks.

An additional independent check authenticates each native 1D NPZ and uses an
explicit `ts < requested_time` mask to recover the source's strictly preceding
record. Native timestamps and sorted native forks agree with all 120 saved
frames. None of the saved frames needs the source's first-record fallback.

Within each of the four lineages, the generation-1 and generation-21 runs have
byte-identical **pre-minimization starting lattices**. Lineage 1 also has
identical starting lattices between twenty and one hundred steps for each
generation. This equality is recorded with hashes. It concerns the input to
Polychrom's `set_data`, before its random position offsets and energy
minimization; it does not assert equal minimized or evolved polymer states.

Five focused analysis tests pass: exact circular chord lengths and rigid-motion
invariance; the mean-norm observation operator; source saved-schedule edge
counts; invalid requests; and raw-byte corruption/metadata-mismatch rejection.
The charts and 3D geometry images were rendered and inspected. Synthetic
rendering fixtures remain outside the scientific result directories.

## Visual and raw outputs

- [Actual-frame 3D movie](../Supercoiling/results/source3d_inheritance_cpu_analysis_20261110/chromosome_pair.gif): lineage 1 at twenty steps, both generations, all twelve saved configurations; arbitrary playback speed and no interpolation.
- [First/last 3D geometries](../Supercoiling/results/source3d_inheritance_cpu_analysis_20261110/chromosome_geometry.png): predeclared lineage 1; primary chromosome plus represented replicated daughter arcs, with ghost beads omitted.
- [All 20/40/80-kb traces](../Supercoiling/results/source3d_inheritance_cpu_analysis_20261110/distance_traces.png): every realized curve, including the one-hundred-step sensitivity pair.
- [Unsmoothed 40-kb genomic profiles](../Supercoiling/results/source3d_inheritance_cpu_analysis_20261110/genomic_40kb_profiles.png): first and last lineage-1 saved frames.
- [Per-frame observables](../Supercoiling/results/source3d_inheritance_cpu_analysis_20261110/frame_observables.csv) and [descriptive group means](../Supercoiling/results/source3d_inheritance_cpu_analysis_20261110/descriptive_group_means.csv).
- [Raw campaign directory](../Supercoiling/results/source3d_inheritance_cpu_20261110): full-precision frame arrays, run receipts, native-input reference, logs and frozen source snapshots.

These outputs establish actual source-force 3D execution and expose sensitivity
that a mechanistic improvement must resolve. They do not establish an
equilibrium ensemble, calibrated chromosome dynamics, a GapR mechanism, a
matched local fork-relative published observable or a full Figure 5
reproduction. Frames and genomic windows are correlated and are never counted
as independent biological replicates. The first saved frame is not a zero-time
reference ensemble, and the 50-nm spatial convention still requires reconciliation
with published per-panel calibration before quantitative biological fitting.
