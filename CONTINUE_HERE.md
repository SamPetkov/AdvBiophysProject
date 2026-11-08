# Harju project — durable handoff for the next conversation

**Updated:** 8 November 2026. **Canonical project:**
[`SamPetkov/AdvBiophysProject`](https://github.com/SamPetkov/AdvBiophysProject),
branch `main`. Read this document, then
[`Reproduction/README.md`](Reproduction/README.md) and
[`Supercoiling/README.md`](Supercoiling/README.md). Work directly against
the current GitHub `main`, **inspect its latest commit before making edits**,
and commit verified changes back to the same repository. The separate
`PLSysGitHub` repositories below are the authors' source, not our project.

## Scientific objective agreed with the user

The active research direction is **supercoiling, SMC loop-extrusion/pushing,
and GapR/topoisomerase coupling**, motivated by Harju et al.'s fork-associated
changes in *Caulobacter crescentus* chromosome extension. Emphasize a
**physical loop hypothesis backed by original literature/data and hard
numerical tests**, not another unconstrained fitting gain or a simple story.

Also **reproduce the paper systematically, organized figure by figure**,
with code for each figure, separate `Extensions/` controls and the main
`Supercoiling/` implementation. Provide a genuine GapR/SMC visualization,
and ultimately adapt the authors' released 1D/3D code. Keep clear which
results are reproductions versus exploratory hypotheses.

## Current verified checkpoint

### Reproduction

- `Reproduction/Figure4C/run.py` independently reruns the existing exact
  integral estimator on checksum-checked inferred-model exports:
  **15.963204046922463 min** versus the retained source **15.96320404692256**.
  This is not a new raw-Hi-C/MaxEnt inversion. The separate PDF vector-marker
  result is **approximately 15.963191 min**.
- `Reproduction/Figure4D/run.py` gives **−5.3844468997%** for `t>10 min`
  versus **−3.8832269273%** for `t>=10 min` using recovered 100-kb
  ahead-of-fork exports. Overlap of t=75 windows matters.
- `Reproduction/SupplementaryTableS2/run.py` reruns **all 58 entries**
  including three negative fit times; maximum difference
  `1.7195e−12 min` using the retained-export file hashes. An interrupted
  later session obtained `8.3e−13 min` from a fresh copy of the authors'
  released summaries but that fresh source archive is not in this repo.
- Figure 1, Figure 2, Figure 3 and the original Figure 5 polymer simulation
  have **honest pending-state folders**. A previously mentioned 336-entry
  Figure 2B coordinate check was not committed as runnable code and should
  not be advertised as a fresh reproduced result.

### New mechanistic pilot

- `Supercoiling/model.py`: conservative 1D excess-turn field in a 320-kb
  fixed, fork-comoving domain; diffusive flux, explicitly hypothetical
  moving SMC pushing/permeability, saturable positive-torsion GapR binding,
  topoisomerase removal, a convex equilibrium plectoneme proxy and an exact
  turn-equivalent source/removal ledger. This is **not** exact Lk conservation
  on a branched replicating chromosome and contains no explicit 3D writhe.
- `Supercoiling/geometry.py`: optional SMC + *hypothetical* plectoneme
  Gaussian-polymer contacts, giving **exact mean Euclidean distance** from
  resistance in the graph Laplacian. This is a conditional observation law,
  **not** an empirically established GapR crosslink mechanism or genuine MD.
- `Supercoiling/run.py`: frozen five scenarios (no SMC, open SMC, SMC
  pushing, passive GapR binding, GapR-enabled topo stimulation), plus
  machine-readable results and a short animated
  [`MP4`](Supercoiling/results/gapr_smc_supercoiling.mp4). The plotted DNA
  arc in the movie is deliberately labeled schematic.
- `Supercoiling/sensitivity.py`: 48-row source/SMC/chemistry/contact ablation
  without fitting the paper. `Supercoiling/refinement.py`: 80/160/320-cell
  torsion-field checks; the moving interface converges more slowly.
- `Supercoiling/author_adapter.py`: strict parser for the authors' released
  `l_sites`, `r_sites`, `forks`, `ts` HDF5 format, selecting a single
  continuously bound parental SMC leg. Tested only on synthetic format
  fixtures; **the actual HDF5 has not been acquired or run**. The source
  `ts` units/indices and continuity need checking on real data.
- **32 local unit tests passed** with RuntimeWarnings treated as errors;
  three figure-specific rerunners executed successfully. Tests also check
  source/turn units, null conditions, mass accounting, time/spatial
  refinement and the Gaussian mean norm, but do not validate the biology.

## Reproduce this checkpoint

```bash
python -m pip install -r Supercoiling/requirements.txt
python -m pip install -r analysis/reproduction_bridge_tests/requirements.txt
OPENBLAS_NUM_THREADS=1 python -W error::RuntimeWarning -m unittest discover -s Supercoiling -p 'test*.py' -v
OPENBLAS_NUM_THREADS=1 python Supercoiling/run.py
OPENBLAS_NUM_THREADS=1 python Supercoiling/sensitivity.py
OPENBLAS_NUM_THREADS=1 python Supercoiling/refinement.py
python Reproduction/Figure4C/run.py
python Reproduction/Figure4D/run.py
python Reproduction/SupplementaryTableS2/run.py
python Supercoiling/animate.py
```

The repo has `.github/workflows/harju-supercoiling.yml`, but GitHub Actions
reported failure **before supplying any step information or job log**, the
same symptom as older workflows on this private repository. The available
evidence does not identify whether runner allocation/billing or something
else prevented execution. Do **not** claim hosted CI has passed. Local tests
and source reruns above did pass.

## Authors' pinned starting points

- [Harju et al., bioRxiv v2 landing page](https://www.biorxiv.org/content/10.1101/2025.04.03.647011v2),
  DOI `10.1101/2025.04.03.647011`. The *supplied April 8, 2025 main PDF*
  and this v2 have **not** been reconciled. Retain version and hashes.
- [Source 4D-MaxEnt analysis](https://github.com/PLSysGitHub/4D_MaxEnt_analysis/tree/65451b795a580943b25b64ca4b839de5ad0ebd6e):
  `src/Analyze_ME.jl`, `src/Plots.jl` and original HDF5 summary outputs.
- [Source 1D SMC + 3D OpenMM/Polychrom](https://github.com/PLSysGitHub/loop-extrusion_with_replication/tree/dc4a0d00986ea15470a25f90b1d5ffd99da72902):
  `src/simulations_1D/replicating_bacterial_fork_bypass.py`,
  `src/simulations_3D/replicating_smcs_edit_springs.py`. Released Fig. 5
  spring factors are **phenomenological** and do not integrate torsion.
- [Zenodo simulation data](https://doi.org/10.5281/zenodo.15099820),
  record `15099820`, concept `15099819`; no original HDF5 downloaded here.
- GapR positive-torsion sensing/Topo IV and gyrase stimulation:
  [Guo et al. 2018](https://doi.org/10.1016/j.cell.2018.08.029).
- GapR single-DNA overtwist, bending/twist stiffness and force-dependent
  buckling: [Wei et al. 2026](https://doi.org/10.1093/nar/gkag729).
- Condensin/plectoneme collection is shown in a *different system*:
  [Kim et al. 2022](https://doi.org/10.1038/s41594-022-00802-x).

## Next research tasks, in priority order

1. **Recover/authenticate original inputs:** get Zenodo HDF5 and paper v2
   source, verify SHA-256/provenance, inspect frame timestamps and 1620-bead
   indexing, recover full Figure 2 coordinate validation and all Figure 3/4
   panels. Avoid interpreting a summary-export rerun as new inference.
2. **Run the authors' actual simulation baseline** at reduced CPU/GPU
   resolution; reproduce the published loop-extruder/Figure 5 behavior with
   unchanged mechanics before modifying it. The full default can take a day
   on a GPU; no such run is completed in this checkpoint.
3. **Mechanistic extension that can fail:** implement true torsional degrees
   of freedom, linking and writhe on closed/branched parent/daughters,
   two moving replication forks, topo strand passage, and torque-dependent
   SMC loop dynamics. The current imposed SMC pushing velocity is a control
   hypothesis, **not** yet the microscopic law.
4. **Couple measured GapR behavior carefully:** separate 2018 catalytic
   stimulation from 2026 overwinding/stiffening and sequence binding;
   integrate the repo's existing finite-pool NAP kinetics. Do not turn GapR
   into a crosslinker by assumption.
5. **One structural target and falsification:** calculate 40-kb mean
   Euclidean segment distance with identical endpoints and baseline,
   discriminate stationary genomic versus fork-attached effects, compare
   spatial range/sign, test independent scales/conditions not already used
   in 45/60-min retrospective checks. Report parameter and uncertainty
   identifiability rather than unconstrained matching gains.

## Collaboration/admin not completed

The user also asked to add project people to GitHub. The connected GitHub
API available during this checkpoint did **not** provide a collaborator-
invitation operation, and the exact intended GitHub usernames/permissions
were not recovered. **No invitations were sent.** Do not silently guess a
recipient or claim teammates were added.
