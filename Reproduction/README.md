# Harju figure-by-figure reproduction registry

This is the entry point for **source reproduction**, deliberately separate from
our new [Supercoiling model](../Supercoiling/README.md) and older
[mechanistic extensions](../Extensions/README.md).

The pinned upstream source is Harju et al., *Learning the dynamic organization
of a replicating bacterial chromosome from time-course Hi-C data*, DOI
`10.1101/2025.04.03.647011`; author analysis commit
[`65451b7`](https://github.com/PLSysGitHub/4D_MaxEnt_analysis/tree/65451b795a580943b25b64ca4b839de5ad0ebd6e),
and MD source commit
[`dc4a0d0`](https://github.com/PLSysGitHub/loop-extrusion_with_replication/tree/dc4a0d00986ea15470a25f90b1d5ffd99da72902).
The uploaded April 2025 PDF and the authors' linked v2 are **not yet
version-reconciled**; do not claim numerical equivalence across versions.

| Manuscript figure | Executable source/result | What is still missing |
| --- | --- | --- |
| [Figure 1](Figure1/README.md) | Mapping to author inference scripts | Original Hi-C/MaxEnt inference and source-version audit |
| [Figure 2](Figure2/README.md) | Retained validation audit identified | Reproducible validation from author ensemble and microscopy raw input |
| [Figure 3](Figure3/README.md) | Existing profile audits linked | Full paper panel/scale reconstruction from authentic HDF5 configurations |
| [Figure 4](Figure4/README.md) | **Figure 4C, 4D** export-based calculations below | Full local-distance profiles and source uncertainty from original ensemble |
| [Figure 5](Figure5/README.md) | Original 1D extruders/3D Polychrom source pinned | Reproduce full stochastic 3D trajectories with released inputs and baseline |
| [Supplementary Table S2](SupplementaryTableS2/README.md) | **58/58** entry computation already executable | Re-download/authenticate original HDF5/author runtime |

Important provenance levels:

1. **Recovered inferred-model exports** (not raw Hi-C) support the 58-entry
   Table S2 check and the 15.963204-minute Figure 4C calculation.
2. **PDF vector marker coordinates** independently give 15.963191 minutes,
   reflecting source rounding/plot precision; the two numbers are not
   independent biological estimates.
3. The reported **336 Figure 2B coordinate-validation summaries** were checked
   in an earlier local session but the underlying runnable audit was *not*
   present at this repo revision. It remains pending, not a new verification.
4. **No full original MaxEnt estimation or 3D Polychrom reconstruction** has
   been performed by these wrappers.

Run the available checks from repository root:

```bash
python -m pip install -r analysis/reproduction_bridge_tests/requirements.txt
python Reproduction/Figure4C/run.py
python Reproduction/Figure4D/run.py
python Reproduction/SupplementaryTableS2/run.py
python -W error::RuntimeWarning -m unittest discover -s analysis/reproduction_bridge_tests -p 'test*.py' -v
```

Output files go into the corresponding `Reproduction/.../results/` directories.
These wrappers **reuse** historically verified analysis routines instead of
moving or duplicating implementation and breaking CI/import paths.
The status table is the work queue for reproducing every panel, not a claim
that incomplete panels have been reproduced.
