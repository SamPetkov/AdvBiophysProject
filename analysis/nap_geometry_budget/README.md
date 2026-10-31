# From finite NAP counts to mean segment distances

The code is a conditional free persistent-chain comparison, not a chromosome fit. It calculates the mean Euclidean endpoint distance of a 40-kb segment. Effective-site occupancy, physical protein counts, DNA footprint coverage and geometric extension are different quantities.

```sh
python -m pip install -r analysis/nap_geometry_budget/requirements.txt
python -W error::RuntimeWarning -m unittest discover -s analysis/nap_geometry_budget -p 'test*.py' -v
python analysis/nap_geometry_budget/finite_bends.py
python analysis/nap_geometry_budget/run.py
```

The first production runner uses four seeds and 16,000 paired chains per finite-angle case. The second regenerates the retained 200,000-chain local-material/fully-flexible-hinge cases and is more expensive. All 40 tests in this directory passed locally on 31 October. The 200,000-chain baseline statistics were recomputed from retained samples this round, not resimulated; finite-angle cases were newly sampled.

## Hypotheses and sources

- Harju et al., DOI 10.1101/2025.04.03.647011, supplied April 2025 text, Eqs. 3-4 and Fig. 4: mean Euclidean distance at 40-kb endpoint separation is the target statistic. This calculation reproduces the form of the statistic, not the chromosome ensemble.
- Wei et al., DOI 10.1093/nar/gkag729, Methods and Fig. 3/Table S1: nicked-tether force-extension fits motivate contour shortening and increased persistence length. The supplied CSV preserves listed-replicate means separately from reported summaries. The groups are not established paired measurements. Applying those bulk values to individual occupied 10-bp footprints is a declared assumption.
- Wei's Discussion estimates about 500 tetramers covering about 5 kb. Assigning all 500 to two 100-kb regions is our concentrated illustrative allocation, not a measured profile or universal bound. A 750-complex case is an explicit sensitivity, not a pooled experimental error bar.
- Guo et al., DOI 10.1016/j.cell.2018.08.029, Fig. 5 and Discussion: approximate 10-bp footprint and topology/topoisomerase role. A fixed bend is NOT a measured GapR law.

No confinement, force, self-avoidance, crosslinks or explicit topology is included. Thermal steps converge to rotational diffusion, but the finite-step kernel is not the exact WLC heat kernel. The exact discrete second moment is a control variate; mean distance is sampled, not replaced with RMS distance.

## Finite-angle extension

The old fully flexible hinge was an extreme control. The new `finite_bends.py` applies a fixed angle with uniform azimuth after each thermal step. Its first angular moment multiplies the thermal correlation by cos(beta). At 100 dispersed sites in 40 kb, 60-degree bends reduce mean distance by 7.401% (Monte Carlo SE 0.110 percentage points). Removing those bends increases distance by 7.993% relative to the bent state. The angle is hypothetical, not fitted to Harju or measured for a named protein.

The 67.1445-degree case was SELECTED to produce 10% RMS removal in this model. It is explicitly an inverse design check, not a prediction; do not use it as an inferred biological angle. A fixed 90-degree bend has zero first angular moment but is not the same distribution as a freely resetting hinge.

Three separate 2,000-sample refinements at 10/5/2.5 bp give changes -7.195/-7.127/-7.027%, each with approximately 0.31 percentage-point Monte Carlo SE. These support the sign, not certified high-precision convergence. The complete sample arrays, larger tables, plotting and deck-building sources are retained in the accompanying Drive release.

Code Apache-2.0; original text/figures CC BY 4.0; third-party evidence retains its own terms.
