# Moving-deformation null and literature-driven validity checks

This adds the previously local 25 October alternative to the repository. It does not replace `analysis/mechanism_discrimination`, `analysis/coupled_front` or the checked NAP models.

Read [the literature review](../../docs/literature_review_wake_20261025.md) before interpreting the figures. **The scalar model is a falsifiable null, not a fitted biological mechanism.** Opposite speed trends in its two tails do not identify two molecular mechanisms. The zero-crossing law requires same-sign tails, source-straddling endpoints and the declared aligned observation model.

## Files

- `model.py`: original analytical displacement, segment-distance readout, compact positive sources, memory filter and independently assembled finite-difference BVP.
- `test_model.py`: 13 retained tests of those calculations.
- `literature_checks.py`: mean-norm orientation averages, signed sources/reaction balance and kinematic diagnostics.
- `test_literature_checks.py`: 13 new tests, including a correlated affine-strain counterexample to overinterpreting the independent-shift theorem.
- `run_checks.py`: regenerate illustrative profile, tail, refinement and held-out-scale tables in this module's `results/`.
- `make_figures.py`: optional dark, grid-free Okabe–Ito figures in this module's `figures/`. These remain model calculations, not fitted chromosome data.
- `literature_results/`: executed checks, numeric orientation/source examples and environment metadata.

## Run from the repository root

```sh
python -m pip install -r analysis/wake_null_model/requirements.txt
python -m unittest discover -s analysis/wake_null_model -p 'test*.py' -v
python analysis/wake_null_model/run_checks.py
python analysis/wake_null_model/literature_checks.py
python analysis/wake_null_model/make_figures.py
```

**26 tests passed locally (13 retained + 13 new).** Hosted CI success is not claimed. The independently assembled BVP checks the closed-form displacement, but is not a full chromosome simulator. The original scripts were imported from `Harju_Adversarial_Selection_2026-10-25.zip`; output paths were made module-local and the run record now identifies the revision basis. The equations and illustrative parameter values were not retuned to biological data.

## New restrictions

A uniform restoring term requires an environmental reaction/reference; internal chain elasticity alone is not enough to justify it. For a centrally symmetric 3D segment ensemble, an **independent additive vector shift** cannot lower mean distance. Correlated affine strain can compress the same ensemble: this restriction is not a rejection of mechanical compression. A simple equal/opposite force pair can have opposite-sign far-field amplitudes, outside the previous compact positive-source crossing theorem.

The next scientific gate is a finite, force-balanced vector model with the same mean Euclidean distance statistic, compared with local preferred-strain/modulus changes. NAPs can generate either mechanical response or local remodelling. No processed Harju profile, sampled 3D ensemble or experimental parameter was fitted here.
