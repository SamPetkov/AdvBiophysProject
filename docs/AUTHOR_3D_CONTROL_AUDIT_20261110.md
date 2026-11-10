# Bounded 3D inheritance control: numerical and observable audit

Audit date: 10 November 2026. This note concerns the source-force CPU controls
implemented in `Supercoiling/author_baseline/run_3d_inheritance_control.py` and
their independent analysis in `analyze_3d_comparison.py`. Completion and timing
are established by the run receipts, not by this design audit.

The author source is pinned to
[`dc4a0d00986ea15470a25f90b1d5ffd99da72902`](https://github.com/PLSysGitHub/loop-extrusion_with_replication/tree/dc4a0d00986ea15470a25f90b1d5ffd99da72902).
The checked Polychrom implementation is pinned to
[`11a870cac8a3b168a2e0e11995d2e899c3ceb657`](https://github.com/open2c/polychrom/tree/11a870cac8a3b168a2e0e11995d2e899c3ceb657).
This audit reads the executable source; it does not resolve which revision or
per-panel command produced the published data.

## What the comparison changes

Generation 1 versus generation 21 selects different inherited **1D SMC
positions** from the same lineage. Generation 21 has passed the prescribed
twenty-generation 1D warm-up. The author 3D routine initializes a fresh cubic
polymer for every trajectory. It does not inherit three-dimensional positions
or velocities across twenty cell cycles.

The source chromosome has 1620 beads per copy, 2.5 kb per bead, and two copies
represented in an array of 3240 positions. The first copy is physical throughout.
Inactive regions of the second copy are represented by ghost particles. The
original factor-one control retains the source springs, soft repulsion,
rounded-cell confinement, tethers, replication updater and SMC bonds. This is an
effective chromosome model that permits crossings and has no material twist
frame, DNA linking-number ledger or molecular GapR state.

Shared explicit seeds fix the NumPy/Python start-generation streams, Langevin
seed and initial-velocity seed within a generation pair. The overridden
Polychrom velocity initializer preserves its original Maxwell distribution:
`Context.setVelocitiesToTemperature(temperature)` gains a seed argument only.
Existing explicitly supplied velocities still take precedence. Different SMC
forces make subsequent states and adaptive timesteps diverge, so shared seeds
do not create a controlled biological intervention or guarantee bitwise pairing.

## Two clocks and a shortened relaxation schedule

The source queries the 1D history at nominal times `j/60` minutes. It selects the
last native timestamp **strictly less than** the requested time. If no such
timestamp exists, it uses the first record even when that record is in the
future. The equivalent array lookup is
`max(0, searchsorted(ts, t, side="left") - 1)`. The wrapper preserves this source
rule, records both clocks, and checks each saved fork against the selected
native record. It does not interpolate the irregular native timestamps.

After local energy minimization, the source advances to updater index one,
then integrates `500 * steps_per_sample` numerical steps while that first
updated 1D state is held fixed. The saved simulation starts at index two.
For `input_frames=F` and saving interval `s`, the saved nominal times are

\[
t_k=(2+ks)/60,\qquad ks<F-2.
\]

The saved count is `ceil((F-2)/s)`, which is not generally the source's printed
estimate `F//s`. With 62 input frames and save interval five, there are twelve
saved configurations from 0.0333 to 0.9500 nominal minutes; unsaved integration
continues to updater index 61 (1.0167 nominal minutes).

Reducing the original 3500 steps per source tick reduces **both** this initial
relaxation and the MD evolution between SMC/fork updates. It changes the
competition of relaxation and driving; it is not merely a computational speed-up
of the same physical trajectory. Doubling steps per tick is a useful sensitivity
to that competition, but it is not integrator-timestep convergence: the variable
Langevin error tolerance remains fixed and the elapsed engine time increases.
The recorded OpenMM time is in engine picoseconds; its relation to biological
minutes has not been calibrated here.

The original ahead-fork spring perturbation starts only after nominal five
minutes and also requires a nontrivial decay length. A one-minute factor-one
control cannot test that perturbation. The source's factor-one mechanics are
appropriate for this execution and inherited-input control.

## Exact distance operator and visual selection

For primary-copy positions in source units, genomic midpoint index `g`, bead
size 2.5 kb and declared spatial conversion 50 nm/unit, the analysis computes

\[
d_\ell(g,t)=50\,\|\mathbf r_{g+m}(t)-\mathbf r_{g-m}(t)\|\;\mathrm{nm},
\qquad m=\ell/(2\times2.5\;\mathrm{kb}).
\]

Thus 20, 40 and 80 kb use half-offsets four, eight and sixteen, with circular
genomic indexing and no spatial periodic wrapping. The arithmetic mean is taken
**after** each Euclidean norm. RMS distance and distance between averaged
positions are different observables. Full-precision context coordinates are
saved separately from Polychrom's rounded float32 HDF5 positions.

Global copy-0 averages and unsmoothed genomic profiles are descriptive execution
diagnostics. They are not automatically the paper's active-DNA ensemble average,
fork-relative local comparison or microscopy projection. The first saved frame
is not a zero-time ensemble. The 50-nm conversion is an explicit driver input;
the manuscript's per-panel spatial calibration remains unresolved.

Plots predeclare lineage 1, the lower steps-per-sample setting, and first/last
saved configurations for both generations. Secondary-copy curves contain only
the represented replicated arcs outside the sorted fork interval; ghost-bead
positions are omitted. The movie shows actual saved configurations at arbitrary
playback speed, without interpolating or inventing intermediate conformations.

## Verification and interpretation limits

The analysis authenticates raw NPZ and available receipt hashes, enforces the
pinned author revision, checks metadata agreement, finite coordinates, exact
saved-time schedule, sorted fork layout and native lookup timestamps. Four
independent mathematical tests cover circular chord lengths and rigid motions,
mean-norm versus norm-mean/RMS distinctions, the saved-schedule edge count, and
invalid geometric requests. A fifth test requires rejection of altered raw bytes
and inconsistent lineage metadata. A synthetic end-to-end run checks output generation;
synthetic results are kept outside scientific result directories.

The bounded comparison can establish successful execution, faithful input
selection, sensitivity to the number of relaxation steps, and the size of
variation among the realized trajectories. It cannot establish chromosome
equilibrium, a calibrated replication-time response, an effect of GapR, or
causal biological significance from a few lineages. Time frames and genomic
windows are correlated and are not counted as independent replicates. The
analysis deliberately provides no biological confidence intervals.

## Completed-result checkpoint

The ten completed controls, actual timings, distance tables and fivefold
relaxation sensitivity are recorded in
[AUTHOR_3D_CONTROL_RESULTS_20261110.md](AUTHOR_3D_CONTROL_RESULTS_20261110.md).
