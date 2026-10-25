# Adversarial presentation controls

Two independent, explicitly conditional calculations added on 25 October 2026. No Harju profile is fitted; no claim of a new general physical principle is made.

## Reproduce

```sh
python -m pip install -r analysis/presentation_adversarial_controls/requirements.txt
python -m unittest discover -s analysis/presentation_adversarial_controls -p 'test*.py' -v
python analysis/presentation_adversarial_controls/run.py
python analysis/presentation_adversarial_controls/make_figures.py
```

The runner regenerates numerical tables in `results/`; the figure builder writes two dark, grid-free charts to `figures/` as PNG, PDF and SVG. Thirteen tests pass locally. Their log is retained. The 14 tests in the previously uploaded source-update archive were separately rerun; this is not a rerun or certification of every live repository suite. Hosted CI status is not asserted.

## 1. Finite WLC under load

The output is mean axial projection at a prescribed external force. It is **not** the mean norm of a segment vector in a confined chromosome, and not the RMS distance. Tangents at both chain ends are free. The model omits torsion, excluded volume, bridges, a stretch modulus and cell boundaries.

For dimensionless contour `t=L/lp` and force `h=f lp/(kBT)`, the m=0 Legendre operator has diagonal `-l(l+1)/2` and nearest off-diagonal `h(l+1)/sqrt((2l+1)(2l+3))`. The normalized partition function is `Z=<0|exp(t A)|0>`, and mean extension is `L partial_h(log Z)/t`. The spectral Frechet derivative evaluates the derivative without differencing force curves; eigenvalues are shifted to prevent overflow.

Tests check force reversal, zero force, the exact finite-chain weak-force susceptibility `<R^2>/(3kBT)`, an independent finite-difference derivative, bounds/monotonicity, the long-contour limit, and 32-versus-64 angular-mode convergence. Numerical convergence does not validate the biological model.

### Source inputs

`wei_group_means.csv` is the unchanged prior extraction of Wei et al. (2026), DOI 10.1093/nar/gkag729, Table S1 Fig. 3. Its SHA256 is `dd1a69955fbca8ed435d82a087d44938eb52aa60be61d4b3d05e24bf63f094ef`. It contains arithmetic means/SEMs of listed values and the source's separately reported means; discrepancies remain visible. Raw means are not unprocessed force-extension traces. The bare and high-concentration groups are not assumed to contain paired tethers.

We compare the 0 and 1400 nM groups. `kBT=4.114 pN nm` is a declared assumption, not an additional experimental measurement. At 0.1 pN the representative modified/bare projected ratio is 1.1874; at 1 pN it is 0.9587. The raw-mean crossover is about 0.371 pN; summary means give 0.429 pN. An independent +/- one-SEM corner scan is **sensitivity analysis, not a confidence interval**. Four of 16 corners have no crossing in the scanned interval. Do not call the representative crossover a measured threshold or apply it to the cell.

The source's free long-chain norm estimate (~1.288) and this load-conditioned projection estimate are different statistical quantities. Their difference is the point of the control, not a contradiction in the source data.

## 2. Matching mean norms does not specify the informative fluctuation

For the stipulated vector `R~N(mu e_z,sigma^2 I)`, `gaussian_mean_norm` evaluates the noncentral three-dimensional Gaussian mean norm analytically. The formula is independently checked by radial quadrature.

A deterministic mean shift with sigma=1 and an isotropic variance increase with mu=0 are chosen to give the same 10% increase in mean norm. The corresponding centered vector variances differ by 21%, while the scalar-distance variances differ by only about 2.18%. This distinguishes two precisely declared Gaussian controls. It does not imply that any arbitrary force model and stiffness change are identifiable in vivo.

In particular, a prescribed preferred-link shift and an appropriate balanced force can be exactly equivalent at fixed stiffness, noise and boundaries; see `analysis/linear_source_equivalence/`. Active noise and fluctuating driving can change covariance without changing stiffness. No experimental precision or sample-size calculation is claimed here.

## Files and evidence

- `model.py`: finite WLC and Gaussian observation formulas.
- `test_model.py`: thirteen independent/limiting checks.
- `run.py`: source-input conventions, force sweep and uncertainty sensitivity.
- `results/summary.json`: retained numerical outputs and software versions.
- `make_figures.py`: Okabe-Ito diagrams with no chart gridlines.
- `../../docs/adversarial_review_20261025.md`: scientific/novelty verdict.
- `../../presentation/adversarial_storyboard_20261025.md`: eight-minute revised talk structure.

Code follows the repository Apache-2.0 license. Original prose/plots follow its documentation license. Source-derived factual numbers retain attribution; the full workbook and publisher PDFs are not redistributed or relicensed.
