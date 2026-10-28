# Source robustness and finite-pool NAP–load kinetics

Executed 28 October 2026. Read [the scientific report](../../docs/chromosome_progress_20261028.md) for derivations, results, assumptions and the whole-project status.

```sh
python -m pip install numpy scipy matplotlib
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s analysis/chromosome_progress_20261028 -p 'test*.py' -v
python analysis/chromosome_progress_20261028/profile_robustness.py
OPENBLAS_NUM_THREADS=1 python analysis/chromosome_progress_20261028/kinetics.py
OPENBLAS_NUM_THREADS=1 python analysis/chromosome_progress_20261028/run_controls.py --group refinement
OPENBLAS_NUM_THREADS=1 python analysis/chromosome_progress_20261028/run_controls.py --group scan
python analysis/chromosome_progress_20261028/make_figures.py
```

The source-profile input is the existing `../chromosome_profile_audit/inputs/fork_profiles.csv`; its exact SHA-256 is checked before analysis. Do not substitute sampled configurations or newly processed source data without documenting a new input version.

- `profile_robustness.py`: the complete declared averaging/registration grid, with stricter full-segment eligibility. At 45–60 min the contrast is negative throughout this grid; the 30-min right arm changes sign for some choices. No biological CI or significance test is computed.
- `kinetics.py`: explicit free/bound protein counts, finite capacities, event-driven DNA duplication/eviction, synthesis, volume growth, inherited birth state, effective-load transport and recognition/removal feedback. No polymer springs, target strain or imposed broad affinity profile.
- `run_controls.py`: independent time and space refinements and a declared nine-case gain/feedback grid. The intermediate cache is bound to the exact kinetics source hash. Remove `results/control_cache/` to rerun rather than reuse the retained computations.
- `test_progress.py`: 31 tests, including independent ODE and matrix comparisons. A separate run of the earlier profile module adds ten retained tests.
- `make_figures.py`: three separate dark Okabe–Ito charts, no chart gridlines. Range bars are specification ranges, NOT error bars. Occupancy and geometric extension are kept separate.

All kinetic coefficients are illustrative. The effective load is not linking number, twist or writhe. Load leaving the parent interval is explicitly counted as transferred, but daughter topology is unresolved. The kinetic peak is a conditional prediction of assumed local recognition and transport laws; it is not a fitted biological mechanism. Spatial refinement still changes its amplitude.

Numerical summaries and code are versioned. Large profile/grid tables and vector/raster figures regenerate with the commands above and are included in the companion Drive ZIP. No raw source-paper PDFs are included. Apache-2.0 for code; original documentation/figures under repository CC BY 4.0; existing source-data attribution remains unchanged.
