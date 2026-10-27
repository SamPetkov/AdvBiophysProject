# Chromosome biophysics: scope and evidence reset

Updated 27 October 2026. Source/code audit baseline: commit `725d752be9924688d741caa4d6c2cf1f8edf7113`.

## This is the Harju chromosome project

The subject is replication-associated chromosome organisation in *Caulobacter crescentus*: time-course Hi-C/MaxEnt inference, nucleoid-associated protein (NAP) redistribution, DNA supercoiling, and the mean distance between genomic loci. This is separate from the author's nonlinear structural-arch/FEM uncertainty-quantification project. No assumptions or numerical successes from that project establish anything about chromosomes.

In retained `bridge_*` modules, **bridge means a hypothetical DNA-protein crosslink between two genomic segments**. Use “DNA crosslink” in prose to avoid ambiguity. These calculations use harmonic polymer networks and Gaussian configuration statistics, not a structural-arch finite-element model.

## What was checked

The nine Python files in the supplied `Harju_Synced_Results_2026-10-26.zip` were inspected as part of a 24-text-file archive scan. No matches were found for the specific project/code indicators `GATE`, `NonlinearUQ`, `Krawczyk`, `corotational`, `pseudo-arclength`, `shallow arch`, or `fold-pitchfork`. The two active model files were read live from GitHub and their Git blob hashes match the archive:

- `analysis/bridge_mechanics/model.py`: `5c9ae2204aee0dd6a603480c5512d277e26d640d`.
- `analysis/conservative_localisation/localisation.py`: `bc19c00c21c01bef59f54f7a8edc149f25ebf212`.

Those files and imports provide no evidence of arch/FEM code reuse. This is a scoped check, not a claim to have audited every historical commit or every other project.

## The actual correction

The problem was scientific emphasis: generic DNA-crosslink examples and assumed recruitment profiles became more prominent than comparisons with the source observable. Numerical correctness and protein conservation do not establish a biological mechanism.

1. **Preserve the source reproductions.** The recovered export calculations and Figure 4C reconstruction are useful. Keep their source levels separate: inferred-model means, PDF-extracted figure markers, and raw experiments are different evidence.
2. **Demote DNA-crosslink mechanics to a conditional comparator.** No retained calculation establishes that GapR has the chosen crosslink span, stiffness law or in-vivo occupancy-to-crosslink conversion. No explicit DNA twist/writhe exists in the Gaussian network.
3. **Demote the recruitment experiment to sensitivity analysis.** `drive()` explicitly constructs a decaying ahead-of-fork preference, then redistributes an assumed fraction of bound protein. It does not derive recruitment from fork-generated torsion, binding kinetics or topoisomerases. Calculating geometry downstream does not make that assumed source a predicted source.
4. **Use one empirical target before adding mechanisms.** The new `analysis/chromosome_profile_audit` compares near and more distant unreplicated regions using recovered source profiles, with no mechanical model fitted.
5. **Keep the source paper's biological framing.** The main extension remains NAP redistribution coupled to topology-dependent binding/topoisomerase action. A generic crosslink model is optional, not the default identity of GapR or the entire NAP class.

## Source constraints

- Harju et al., DOI 10.1101/2025.04.03.647011, supplied 8 April 2025 main text: Eqs. (3)-(4) define mean Euclidean segment distance; Fig. 4 proposes NAP unbinding behind and supercoiling ahead; the Discussion explicitly allows their coupling. Fig. 5 represents unresolved mechanisms through changed spring properties, not explicit molecular simulation. The linked v2 has not been reconciled with this supplied text.
- Arias-Cartin et al., DOI 10.15252/embj.201695513, Fig. 8 and Model simulations: eviction, uniform rebinding over DNA copies, synthesis and inherited distribution. This is protein redistribution, not a specified geometric constitutive law.
- Guo et al., DOI 10.1016/j.cell.2018.08.029, Fig. 5C / printed p. 8: the mixed-length EMSA did not detect DNA bridging under the conditions tested. The paper's topology recognition and topoisomerase stimulation motivate a coupling hypothesis, not a crosslink spring constant.
- Lourenco et al., DOI 10.1128/mBio.00448-20: in-vitro DNA bridging is reported using different assays. Retain both results and their conditions; neither alone settles an in-vivo crosslink law.
- Wei et al., DOI 10.1093/nar/gkag729, Methods and Fig. 3: contour and bending parameters were measured on nicked, tensioned DNA. Those numbers cannot be treated as a direct chromosome-compaction calibration.

## New source-based target

The diagnostic compares means of the existing inferred local-distance statistic at centres 30-100 kb ahead of each fork against 200-300 kb ahead, on the 10-kb source grid. Each local distance spans 40 kb. Full bands and their segment endpoints must fit inside the assigned half of the unreplicated region.

| Time (min) | Arm | Near (%) | Far (%) | Near minus far (percentage points) |
|---:|---|---:|---:|---:|
| 30 | Right | -4.959 | -3.930 | -1.029 |
| 30 | Left | -5.068 | -1.749 | -3.318 |
| 45 | Right | -7.625 | -0.241 | -7.384 |
| 45 | Left | -7.478 | -3.743 | -3.735 |
| 60 | Right | -5.118 | +1.482 | -6.599 |
| 60 | Left | -5.494 | -2.302 | -3.192 |

All six nominal comparisons have a negative contrast. The sign remains negative for the declared fork-registration offsets -20, -10, 0, +10 and +20 kb (30 related sensitivity cases, not 30 independent experiments). At 10 min the contrast has the opposite sign. At 75 min the unreplicated interval is too short for the comparison and is excluded, not silently truncated.

The bands and offsets are exploratory choices, not preregistered analyses or estimates of fork-position uncertainty. No biological confidence interval or significance level is available from these model means. The original HDF5 was not freshly retrieved; inputs were extracted from the existing notebook with its embedded CSV hashes checked.

## Next scientific decision

A candidate model should predict this local contrast, a behind-fork recovery curve, and at least one unused time or scale with one consistent observation operator. A declared free pool, bound counts per DNA copy, synthesis and eviction belong in a kinetic model. A candidate topology variable must be distinguished from twist, writhe and linking number unless these are actually resolved. Any relation to geometry remains a separate, stated physical hypothesis.

Do not claim that preserving protein, passing tests, or making an ahead peak by an assumed preference has identified the mechanism. For the eight-minute presentation retain: a short source explanation, an identifiable reproduction, one genuinely tested extension, and its limitations. Do not use the outdated claim that opposite speed trends uniquely distinguish mechanisms.
