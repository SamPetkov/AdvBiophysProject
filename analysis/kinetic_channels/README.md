# Matched-affinity kinetic-channel controls

## Reliability update — 30 October 2026

Read [the current numerical and scientific assessment](../../docs/kinetic_reliability_20261030.md)
and [the focused presentation storyboard](../../presentation/focused_story_20261030.md).

The binding and equilibrium roots now use a dimensionless free-pool fraction,
preventing an absolute-tolerance failure when protein/volume units change.
The accelerated solver is checked independently; periodic-state iteration now
fails explicitly when it has not converged (diagnostics can opt out).
The physical equations and declared parameters are unchanged.

```sh
python -m unittest discover -s analysis/kinetic_channels -p 'test*.py' -v
python analysis/kinetic_channels/verify_release.py
python analysis/kinetic_channels/make_design_figure.py
```

`results/reliability_20261030/` contains the NEW execution record. Older October
29 tables and hashes below remain historical records, not falsely relabelled
outputs from the corrected solver. Two production cases were rerun and agree
to rounding precision. No hosted CI or full repository run is claimed.

`observation_design.py` shows an exact limitation of the preceding pulse
comparison: with an unknown basal rate, the entire rising curve can be matched
by every channel. Post-release recovery separates the declared candidates.
This is an illustrative clamped-pool measurement test, not a fit to GapR data
or an inference formula for the full time-varying finite pool.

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
