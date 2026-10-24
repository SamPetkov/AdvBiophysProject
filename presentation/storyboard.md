# Eight-minute presentation: one minute on the paper

Updated 24 October 2026. Six main slides; derivations and parameter tables go in backup.
This supersedes the earlier nearly two-minute paper introduction.

| Slide | Purpose | Seconds |
|---|---|---:|
| 1 | Paper: time-course Hi-C + microscopy -> MaxEnt ensembles -> fork wake | 60 |
| 2 | Our question and the occupancy-versus-geometry distinction | 60 |
| 3 | Conserved protein pool, fork reset and localized effective-load source | 80 |
| 4 | Results: affinity localizes occupancy; removal feedback weakens it | 90 |
| 5 | Mechanical sign sensitivity and the one missing data comparison | 110 |
| 6 | What we established, what remains conditional, discriminating measurement | 80 |
| | Total | 480 |

## Slide 1 spoken script (about one minute; rehearse)

Harju and colleagues combine time-course Hi-C with microscopy to infer distributions
of chromosome configurations during bacterial replication. Hi-C mixes contacts within
and between replicated DNA copies, so they add the separation between replication
origins as a constraint. Their model predicts extension behind the replication fork
and compaction ahead. Origin pulling and loop extrusion explain important global
features, but do not generate this local pattern. The authors suggest protein eviction
behind the fork and supercoiling ahead. In their polymer simulations these effects
are represented by prescribed spring changes, not explicit binding and torsional
dynamics. Our question is whether a conservative model coupling these mechanisms
can generate a localized response, and what additional assumptions are needed to
turn protein occupancy into chromosome extension.

Source: Harju Fig. 4, Eqs. (3)-(5), Discussion; SI 7.1-7.4. Use at most one cropped
paper figure, attributed. Do not spend time listing every global chromosome result.

## Figures for slides 4-5

Run `python analysis/coupled_front/run_experiments.py`.
- `results/occupancy_controls.png`: label as illustrative occupancy, not strain.
- `results/load_controls.png`: effective load, not directly measured supercoiling.
- `results/mechanical_sign_sensitivity.png`: conditional constitutive response.

The processed-data comparison is NOT completed. Until the HDF5 is imported and the
statistic reproduced, slide 5 must show the limitation/data requirement rather than
an invented fitted-data overlay. A negative or conditional result is acceptable.

## Backup

Protein conservation and site doubling; why well-mixed identical sites cannot localize;
implicit solver and tests; three refinements; parameter provenance; load-clearing
assumption; gain-ratio criterion; exact definition of E_n; the HDF5 request.

## Likely questions

- Does a ten-minute binding parameter explain a ten-minute geometric relaxation?
  No: it is illustrative, and finite-pool kinetics plus mechanics introduce other times.
- Is this explicit supercoiling? No: it is an effective-load model with stated source,
  removal and fork-loss laws, not a linking-number-conserving polymer.
- Did the coupled model quantitatively validate Harju's mechanism? No. It tests
  localization and conditional mechanical signs; a data comparison remains pending.
- Why not MD? It is not needed for these checks. A polymer simulation would be a
  separate test of the mechanical map, not an automatic independent validation.
