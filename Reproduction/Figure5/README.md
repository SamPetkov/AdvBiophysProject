# Figure 5 — mechanistic polymer simulation

**9 November:** the original CUDA 3D routine completed a short control and one
approximately 80-minute source schedule. The latter took 3143.82 seconds and
saved 80 finite configurations. This is one first-generation realization,
without the published 20-generation SMC warm-up or 200-trajectory ensemble.
It is a source-code execution control; **full Figure 5 reproduction remains
unfinished**. [Source details](../../Supercoiling/author_baseline/README.md).

The subsequent [Procida inheritance control](../../docs/PROCIDA_INHERITANCE_RESULTS_20261109.md)
completed all four lineages × 26 generations. Eight source-compatible inputs
at generations 1/21 are prepared for future 3D comparisons. Initial head
separation changes, but residual variation remains; this does not upgrade
the existing first-generation 3D trajectory or establish equilibration.

[Pinned author source](https://github.com/PLSysGitHub/loop-extrusion_with_replication/tree/dc4a0d00986ea15470a25f90b1d5ffd99da72902) ·
[Completion/provenance receipt](results/20261109/source3d_fullcycle_persistent_20261109_receipt.json) ·
[Movie](results/20261109/single_source_80min_trajectory.mp4) ·
[Compact replay data](results/20261109/single_source_80min_trajectory.npz).

The source 1D process supplies loop/head/fork snapshots to OpenMM/Polychrom.
Its soft repulsion allows strand crossings; it has no explicit DNA material
frame, twist, geometric writhe or GapR law. Current controls use a declared
50-nm source-default scale and 2.5 kb/bead. The supplement's length/time
calibration is not independently reproduced; see the [methods audit](../../docs/SOURCE_METHODS_AUDIT_20261109.md).
The pinned 2026 code postdates the 2025 deposit; it is not authenticated as
that deposit's generating revision.

The approximately 80-minute schedule ends before the nominal 85-minute
replication time. Saved frames cover source times 0.033–79.033 min; the last
unsaved update is at 79.983 min. These labels retain the source schedule,
including its preceding-sample lookup on irregular 1D event timestamps.
They do not certify biological replication completion or a new MSD calibration.

## Replay without another simulation

The committed NPZ stores coordinates, forks, ragged SMC contacts, energies and
both clocks without pickle. PNG/movie replay was tested and gives an identical
snapshot PNG. The MP4 contains 80 frames at 5 fps (16 seconds).

```bash
python Reproduction/Figure5/analyze_new_3d.py --input Reproduction/Figure5/results/20261109/single_source_80min_trajectory.npz --movie
```

The exact logical 1D input arrays and dtypes are also retained. Rebuild an HDF5
input into a new path with:

```bash
python Reproduction/Figure5/rebuild_1d_input.py --receipt Reproduction/Figure5/results/20261109/source3d_fullcycle_persistent_20261109_receipt.json --output .cache/rebuilt_input.h5
```

The HDF5 container bytes and automatic source RNG streams are not claimed
bitwise reproducible. Actual observed outputs, array hashes and source pins
make downstream calculations and figures auditable.

## Persistence and remaining work

The first long process stopped without a traceback; its buffered output did
not survive. The successful restart flushed each saved configuration and
wrote OpenMM checkpoints, without changing force laws or integrator calls.
The raw progress counter/short-run template mistakes are preserved and
explicitly corrected in the final receipt. A checkpoint does not include a
ready-to-resume Python bond updater; no exact resume implementation is claimed.

Linear scaling gives 7.28 GPU-days per 200-trajectory setting on this laptop,
excluding additional controls and convergence. Production was not launched.
Published initial-condition sampling, exact per-panel calibration, source
ensembles and numerical checks remain required. The new
[closed-domain mechanics](../../Supercoiling/CLOSED_DOMAIN.md) is a separate
geometry/energy control whose sampling still fails convergence; it has not
been coupled to a calibrated chromosome GapR model.

![Actual single source trajectory](results/20261109/single_source_80min_trajectory_snapshots.png)
