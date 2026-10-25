# Source reproduction and finite 3D bridge-release tests

This module recovers a real source-result reproduction and adds a new mechanical experiment. Read [the detailed report](../../docs/reproduction_and_bridge_results_20261025.md) for derivations, assumptions and results.

## Run

```sh
python -m pip install -r analysis/reproduction_bridge_tests/requirements.txt
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s analysis/reproduction_bridge_tests -p 'test*.py' -v
OPENBLAS_NUM_THREADS=1 python analysis/reproduction_bridge_tests/reproduce.py
OPENBLAS_NUM_THREADS=1 python analysis/reproduction_bridge_tests/run_bridge.py
python analysis/reproduction_bridge_tests/plot_results.py
```

35 new tests pass locally. In addition, 14 retained source-update tests and 13 retained adversarial-control tests were rerun from their supplied archives. This is not a claim of a complete current-repository CI run.

## Reproduction

All 58 Table S2 entries reproduce within 1.72e-12 minutes from recovered inferred-model exports. The original HDF5 was not re-downloaded. The supplied SI table was independently read and compared with the saved values. Inputs and hashes are documented in `inputs/provenance.json`. The recovered ahead-window means give -5.3844% for the 100-kb intervals averaged over both arms at 30-75 min. These are inferred ensemble means, not biological replicates. The t=75 windows overlap.

## Mechanical result

An 80-bond 3D ideal Gaussian network with fixed endpoints and one removable bridge is solved exactly for means and covariances. Mean Euclidean segment distances are computed by stable 1D quadrature, checked against a closed formula and independent samples. At a representative, uncalibrated setting, removal gives +10.0068% inside the released span and -1.5507% outside under tension. Zero prestretch removes the compression. Outside compensation is broad on BOTH sides, so this simplest model fails the localised-ahead-pattern test.

A balanced-force comparator matches one mean distance but predicts unchanged centred covariance; bridge removal increases its trace by 12.8% at that scale. Other-scale mean differences are below one percentage point. This is a synthetic discrimination test, not evidence of biological identifiability. Exact OU release/rebinding moments use reduced time, not minutes.

## Files

- `reproduce.py`: source masks, pinned integral estimator, direct-fit controls.
- `bridge_model.py`: equilibrium network, Euclidean-distance quadrature, independent closed form, rank-one removal, balanced forces and exact OU moments.
- `run_bridge.py`: declared 30-case grid, confinement/boundary controls, synthetic held-out scales and numerical receipt.
- `test_results.py`: 35 checks.
- `plot_results.py`: dark, grid-free Okabe-Ito PNG/PDF/SVG figures.
- `inputs/`: compact recovered model-mean exports and provenance, not publisher PDFs.
- `results/`: selected numerical results and execution receipts. Large profile tables/figures are regenerable with the commands above and included in the downloadable package.

No code or output in older NAP, topology, inference or presentation modules is overwritten. No source is identified from matching signs alone. The bridge is a generic hypothesis, not an assertion that GapR bridges DNA in vivo.
