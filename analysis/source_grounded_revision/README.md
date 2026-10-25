# Source-grounded RE history and mechanics controls

Read the [source review](../../docs/uploaded_sources_revision_20261025.md) before interpreting the outputs.

```sh
python -m pip install numpy
python -m unittest discover -s analysis/source_grounded_revision -p 'test*.py' -v
python analysis/source_grounded_revision/run.py
```

`model.py` is an independent first-moment discretisation of the assumptions in Arias-Cartin et al. (2017), main pp.12–13,16. It is not their Code EV2. `source_values.json` contains selected numerical facts from the user's supplied Wei Table S1, with row/range provenance and the workbook hash. No original PDF, full workbook or original text is included. Source materials are not relicensed as project code.

`results/wei_mechanics_audit.csv` keeps listed-replicate averages, conventional sample SEM, population-SD/sqrt(n), and supplied values separately. The two 1400-nM summary discrepancies are unresolved. `results/conditional_mechanics.csv` is a limiting free-chain calculation, NOT experimental chromosome deformation. Unknown experiment pairing and parameter covariance preclude treating plug-in ratios as confidence intervals.

The history experiment compares two still-unreplicated windows at half replication (genomic 0.5–0.6 versus 0.8–0.9), normalised by mean birth density. It reveals inherited gradients, not a uniquely identified narrow fork-localised boundary layer. Exchange rates are per normalized cell cycle and illustrative. The optional erasure resets only the profile shape at birth, preserving total protein. Five cycles are tested, not certified periodic convergence.

14 local tests passed in the present pass. Prior project test suites and hosted CI were not claimed rerun. Standard plotting dependencies are optional (`numpy`, `matplotlib`); `make_figures.py` reads saved results. Source extraction used artifact_tool; ordinary reproduction from the versioned numeric input does not require it.
