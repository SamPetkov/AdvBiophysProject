# Matched-affinity kinetic-channel controls

Read [the scientific note](../../docs/kinetic_channels_20261029.md) or the typeset [paper source](../../paper/kinetic_channels.tex).

This extends the pinned 28 October finite-pool chromosome model. It does not contain structural-arch/FEM code, a polymer-distance fit, or explicit DNA twist/writhe. It compares association enhancement and dissociation suppression at the same hypothetical equilibrium affinity.

```sh
python -m pip install -r analysis/kinetic_channels/requirements.txt
python -m unittest discover -s analysis/kinetic_channels -p 'test*.py' -v
python analysis/kinetic_channels/run.py
python analysis/kinetic_channels/expand.py
python analysis/kinetic_channels/make_figures.py
cd paper && pdflatex -interaction=nonstopmode kinetic_channels.tex
```

`run.py` must precede `expand.py`; together they regenerate the result tables. The finer calculations use optional Numba acceleration and are compared with the reference SciPy implementation. `Parameters(fast=False)` is the default reference path. The production runners explicitly set `fast=True`. Compiled code implements the same equations and has no parallel reduction.

## Files

- `channels.py`: rate family, finite-pool equilibrium, exact pulse, conservative update and multicycle model.
- `fast_step.py`: checked compiled split-step acceleration.
- `test_channels.py`: 27 tests, including independently integrated pulse and finite-pool controls.
- `run.py`, `expand.py`: complete declared case sets and independent refinement experiments.
- `make_figures.py`: dark Okabe-Ito output, no grids, labels distinguish occupancy and geometry.
- `results/summary.json`: compact machine-readable results; other CSV/JSON files retain individual cases.
- `EXECUTION.json`: execution environment, source hashes and exact scope of checks.

The baseline import is `../chromosome_progress_20261028/kinetics.py`, checked against GitHub blob `f505fdc104cc43373ca8c592e70671713e8b7171`. No mutation of that module is needed. Raw tables and logs are preserved in the release ZIP on Drive; not all plots are stored as repository binaries. Generate PNG/PDF/SVG locally with the command above.

## Reading the result

The clamped-field equilibria are exactly alpha-independent. Transients are not. The finite-pool moving-fork calculation preserves enrichment under both extreme routes, but its amplitude differs. With removal feedback, the finest tested contrasts are 0.70421 and 0.84044 occupancy percentage points. These are NOT Harju distance changes, experimental observations, or calibrated GapR rates. The rate-scale comparison subtracts its own no-recognition baseline to avoid conflating inherited gradients with recognition.

Code: Apache-2.0; original writing/figures: CC BY 4.0. Third-party sources retain their own licensing.
