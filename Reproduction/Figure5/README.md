# Figure 5 — mechanistic polymer simulation

**Status:** original released 1D/3D code identified and pinned, not rerun.
Do not confuse the new `Supercoiling/` pilot with a source Figure 5 reproduction.

Source: [PLSysGitHub/loop-extrusion_with_replication](https://github.com/PLSysGitHub/loop-extrusion_with_replication/tree/dc4a0d00986ea15470a25f90b1d5ffd99da72902).

- `src/simulations_1D/replicating_bacterial_fork_bypass.py` generates HDF5
  snapshots with `l_sites`, `r_sites`, `forks`, `ts`.
- `src/simulations_3D/replicating_smcs_edit_springs.py` uses those loop/head
  trajectories as inputs to **OpenMM/Polychrom** polymer dynamics.
- The phenomenological spring updates ahead/behind the forks are **not** an
  explicit DNA twist, writhe, positive-supercoiling or GapR law.

Full upstream defaults take ~one day for a replicating GPU simulation
according to the authors' README. Next milestone: download their released
trajectories from [Zenodo 15099820](https://doi.org/10.5281/zenodo.15099820),
check metadata and chromosome indexing, rerun a reduced resolution baseline,
then add a topology-specified force/torque model with independent conservation
and numerical refinement controls.
