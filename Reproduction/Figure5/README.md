# Figure 5 — mechanistic polymer simulation

**Status:** one actual deposited1D trajectory acquired/audited; two unchanged
pinned author1D kernels run locally. **3D/Figure5 remains unreproduced**.
See [source/data receipts](../../Supercoiling/author_baseline/README.md).
Do not confuse either1D control or the new GapR reduced mechanics with a
source Figure5 polymer reproduction. The pinned2026 code is later than the
2025 deposited realization and matching source/configuration is not proved.

Source: [PLSysGitHub/loop-extrusion_with_replication](https://github.com/PLSysGitHub/loop-extrusion_with_replication/tree/dc4a0d00986ea15470a25f90b1d5ffd99da72902).

- `src/simulations_1D/replicating_bacterial_fork_bypass.py` generates HDF5
  snapshots with `l_sites`, `r_sites`, `forks`, `ts`.
- `src/simulations_3D/replicating_smcs_edit_springs.py` uses those loop/head
  trajectories as inputs to **OpenMM/Polychrom** polymer dynamics.
- The phenomenological spring updates ahead/behind the forks are **not** an
  explicit DNA twist, writhe, positive-supercoiling or GapR law.

Full upstream defaults take ~one day for a replicating GPU simulation
according to the authors' README. Actual1D timestamps/indexing have now been
checked using [Zenodo15099820](https://doi.org/10.5281/zenodo.15099820).
The next milestone is the original3D baseline with matching conditions,
followed by a topology-specified force/torque extension with independent
conservation and numerical refinement controls. SMC columns are reusable
slots; an observed path does not establish one binding episode.
