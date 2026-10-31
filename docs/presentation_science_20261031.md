# Replication, protein redistribution and chromosome shape

## Scientific release: 31 October 2026

The presentation now follows a single source-grounded argument: reproduce the inferred structural response, compute conservative protein recruitment, and test the physical link from protein counts to the same mean-distance observable. It does not present the collection of toy models as a completed biological mechanism.

### Source-paper result and reproduction

Harju's supplied main paper (8 April 2025, DOI 10.1101/2025.04.03.647011) combines time-course Hi-C and mean origin separation to select chromosome configuration ensembles. Independent tagged-locus microscopy tests selected predictions. The paper's local statistic is the baseline-normalised mean Euclidean distance between genomic endpoints, usually 40 kb apart. Fig. 4 reports extension behind and compression ahead of the forks and proposes NAP eviction/rebinding and supercoiling. These mechanisms and their possible coupling are already in the source, not our novelty claim.

We freshly re-extracted all six Fig. 4C vector markers from the supplied PDF and reran the reconstructed CurveFit.jl 0.6.1 procedure. The post-replication fit returns 15.963191 minutes, agreeing with the source's rounded 16 minutes. The displayed graph includes the negative 10-minute observation and distinguishes the four points used for the fit. This is figure-level reproduction, not raw Hi-C processing or MaxEnt re-optimisation. Direct nonlinear fits with a free versus zero offset give 14.30 and 19.70 minutes; these are alternative procedures, not corrected versions of the published estimator.

### Conservative kinetic extension

Three 320-cell, dt=0.025-minute moving-fork cases were rerun at 45 minutes. The inherited-cycle residual is approximately 7.1e-9. Near-minus-far occupancy contrasts are 0.025409, 1.359146 and 0.782466 percentage points for recognition disabled, recognition without removal feedback, and full feedback. The protein accounting, duplication, synthesis and eviction are explicit. The effective load source and affinity law are assumptions, not explicit twist/writhe. These outputs are protein occupancy, not chromosome extension. This new common-resolution comparison does not replace the older finest-resolution records.

Arias-Cartin (10.15252/embj.201695513) motivates replication–eviction and inherited distributions. Guo (10.1016/j.cell.2018.08.029) motivates recognition and topoisomerase coupling, not our numerical rates. The 110-minute FRAP result is not a rebinding time.

### New finite-angle mechanical test

The previous count-respecting free-chain controls applied experimental bulk stiffening/shortening to occupied footprints or inserted fully flexible hinges. The latter was deliberately extreme. We now insert fixed bends with uniformly random azimuth, preserving the same count and footprint locations. The angle is a hypothetical architectural parameter, not a measured GapR or HU law.

For 100 dispersed occupied sites on a 40-kb segment, 16,000 new paired samples per case give:

| Angle | Mean-distance change | Monte Carlo SE (percentage points) | Extension upon removal |
|---:|---:|---:|---:|
| 30 degrees | -2.232% | 0.119 | +2.283% |
| 60 degrees | -7.401% | 0.110 | +7.993% |
| 90 degrees | -15.122% | 0.101 | +17.815% |

Removing moderate finite bends can therefore extend this particular free-chain model substantially; the sign is not contingent on a fully random hinge. This is not an explanation of the chromosome wake. No confinement, self-avoidance, external force, crosslinks or topology is included.

At each bend the first angular moment is multiplied by cos(beta). Exact discrete two-point correlations give the second moment, which is checked independently and used as a deterministic control variate. The mean norm is sampled directly. Separate 2,000-sample discretisation checks at 10/5/2.5 bp agree qualitatively but have approximately 0.31 percentage-point errors. A 67.1445-degree case selected for 10% RMS removal is retained as an inverse-design check, not an independent prediction.

The retained 200,000-chain local-material result, +0.413953% for dispersed footprints, was recomputed from saved sample arrays with zero change in its numerical summary. Those trajectories were not generated again in this round. Wei (10.1093/nar/gkag729), Fig. 3/Table S1, motivates the material parameters, but transferring bulk nicked-tether parameters to individual footprints is our assumption. Unpaired source measurements do not supply a paired confidence interval. All 500 complexes assigned to two 100-kb zones is a concentrated scenario, not a measured allocation or an allocation-independent upper bound.

### Measurement protocol result

The retained exact finite-pool kinetic comparison shows that identical recruitment can survive refitting a basal rate. Protein washout at unchanged affinity then remains identical, whereas resetting affinity with the pool retained can separate the stipulated candidates. Wei's actual washout is not the ideal affinity reset. The talk labels this as experimental-design logic, not a proposed biological sampling time or a universal identifiability theorem.

## Presentation and what was improved

A new native editable deck contains 9 main slides allocated 480 seconds and 11 backups. Timing is a plan, not a rehearsed guarantee. It uses a dark Okabe–Ito design, no grey grids and no generated title art. Main text separates source inference, our calculations and unresolved biological interpretation. The original deck is retained as historical material rather than overwritten.

- 15 s title; 45 s source paper; 65 s reproduction; 55 s protein accounting; 65 s kinetic controls; 60 s count/coverage; 85 s mechanical action; 60 s measurement protocol; 30 s conclusion.
- Backups cover MaxEnt, validation, source spatial contrast, fitting method, inherited history, finite angles, polymer mathematics, kinetic equivalence, washout, numerical scope and references.
- Stale claims that opposite fork-speed trends uniquely identify mechanisms are absent. Generic DNA-crosslink and force experiments are not headline explanations.

[New native Google Slides](https://docs.google.com/presentation/d/1g_b5EhHpnRHVTFhJcXIcbZ6FzvvFp6UPpYzgFHfrehk/edit) · [Editable PowerPoint on Drive](https://docs.google.com/presentation/d/1UM41INmAmVjLdkmofZIteYBl290Kxjkd/edit?rtpof=true) · [Results folder](https://drive.google.com/drive/folders/1U1sLobzYpQ2zij317rJi1K4bRUpa2M3T).

## Execution scope and remaining gaps

161 local tests passed with RuntimeWarnings as errors: 10 source-profile, 31 earlier kinetics/robustness, 72 kinetic-channel/protocol, 40 geometry (12 new finite-angle), and 8 figure-reproduction tests. This is not the full repository, a hosted CI result or biological validation. The source and figures used for the deck are retained in the release archive. Both local and Google Slides PDF renders were inspected; conversion glyph issues and a plot-label clipping issue were repaired.

The exact linked v2 has not been reconciled with the supplied April 2025 main text. The raw HDF5 was not newly acquired. No new confined-chromosome simulation, complete source inference, quantitative structural fit, universal no-go result or novelty certification is claimed. The most consequential next comparison is still a physically constrained geometric response to the source-derived profile, not additional unrelated controls.
