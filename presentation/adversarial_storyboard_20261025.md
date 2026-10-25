# Eight-minute scientific storyboard after adversarial review

25 October 2026. Proposed content revision, not a claim that the live Slides/PPTX has been rebuilt. The project remains broad; the talk contains one connected argument. Use the existing dark Okabe-Ito style, no decorative images or grey chart grids. References go on the relevant slide, not only an end bibliography. Each result must be visibly labelled source result, reproduced control, new calculation or proposed test.

## Core question

**What mechanical link turns replication-induced protein redistribution into chromosome deformation?**

Main conclusion: a binding profile is not yet a structural prediction. Replication history sets the baseline; mechanics and the observation model determine the sign. The current work constrains explanations, not identifies a unique molecular cause.

## Seven main slides, 480 seconds total

| Slide | Time | Scientific content | One visual / claim boundary |
|---|---:|---|---|
| 1. From protein redistribution to chromosome deformation | 15 s | Name the question and the target fork-associated pattern. | Plain typographic title; no decorative image. |
| 2. What Harju infers | 45 s | Time-course Hi-C + origin microscopy -> configuration ensembles; local extension behind and compression ahead; molecular explanation remains proposed. | Source Fig. 4 excerpt or faithful schematic with citation. State “inferred geometry,” not direct observation of NAPs. Together slides 1–2 take one minute. |
| 3. The missing step | 60 s | Separate protein occupancy from local mechanics from the mean-distance observable. Introduce E_n; endpoints span 2n. GapR is a candidate, not every NAP. | One equation and one causal diagram; no full kinetic model. |
| 4. Baseline result: replication remembers previous cycles | 90 s | RE baseline needs synthesis, duplication and inherited occupancy; show one-cycle vs periodic profile. State reproduction of Arias-Cartin's mechanism and our independent continuum control. | Existing source-grounded history figure. Do not present broad gradient as a new local enrichment mechanism. |
| 5. Mechanical result: occupancy does not fix the sign | 120 s | Measured contour shortening competes with stiffening. Free-chain norm scaling is conditional; the force-conditioned control illustrates why load/readout matters. | Prefer measured-input plot plus a clear limit caption. Show force curve only if the audience can be told explicitly that its vertical axis is projected extension, not Harju's observable. Do not label crossover as measured. |
| 6. Which extra observation would be decisive? | 90 s | Compare predictions using the same geometry and readout; choose occupancy/progress plus vector geometry or a held-out scale. The matched-mean Gaussian control distinguishes vector covariance from distance variance. | One small exact-control figure or a model-comparison table, not a list of proposed experiments. State covariance discriminator's fixed-noise assumptions. |
| 7. Conclusion and bounded next step | 60 s | Baseline history matters; a constitutive map is essential; next empirical step is reproduce one Harju profile then test an unused scale. | Three sentences. If no data have been fitted, say so directly. No promise of a solved mechanism. |

Total: 15+45+60+90+120+90+60=480 seconds. These are speaking allocations, not a prediction of actual delivery time; rehearsal remains necessary.

## Surgical changes to the supplied deck

- Slide 2: replace “validated framework” by “independent locus-imaging tests support the inference,” or specify which predictions were tested. Do not imply the local wake was directly imaged.
- Slide 3: preserve the three-layer separation; set the numerator's ensemble subscript to `t`. Define n and 2n clearly.
- Slide 4: remove “Fork speed separates recovery from transport.” Alternative backup title: “Opposite speed trends are not unique to two mechanisms.” Include the single-field rival.
- Slide 5: move load-length sweep/refinement to backup. Its output is not fitted structural distance.
- Slide 6: update hypothetical shortening to traceable source inputs, but do not present the free-chain sign as a cell prediction. Keep its ensemble limitations on the slide.
- Slide 7: feedback loop goes to backup unless a particular completed prediction makes it indispensable. The coupling itself was already proposed by Harju and is motivated by Guo.
- Slide 8: replace “distinct signatures” with an actual restricted comparison and a specified observable. A variance is not automatically a useful variance.
- Slide 9: remove “Speed distinguishes processes.” Replace by “Geometry constrains mechanisms only together with the mechanical readout and source assumptions.”

## Backup material for 5–8 minutes of questions

1. Source details: cis/trans ambiguity, independent microscopy and resolution correction, Hi-C-only ablation, sparse relaxation fits.
2. Conservation at the fork and derivation of the history-aware RE baseline.
3. Finite WLC operator, parameter provenance, group mismatch and sensitivity scan.
4. One moving field's two tails and limits of the zero-crossing test.
5. Force/preferred-strain equivalence; centered covariance versus distance variance.
6. Coupled NAP-topoisomerase model, feedback controls, tests and exact execution status.

## Answers to likely objections

**What is yours?** Independent quantitative controls and their application to the proposed causal interpretation. RE gradients, NAP stiffening/bending, WLC physics and identifiability are prior concepts. No new biological mechanism has been demonstrated.

**Does the GapR sign reject the paper's NAP explanation?** No. Harju invokes generic NAP mechanisms, and in-vivo collective effects need not match a free-chain GapR control. The test exposes a missing mapping for this candidate.

**Isn't a force simply another preferred-strain change?** At fixed linear stiffness and matched boundary/noise terms, it can be exactly equivalent. Compare restricted biological source families or measure a variable that is not invariant under that equivalence.

**Does a change in covariance prove a change in stiffness?** Only under a specified noise/dynamical model; random active forces and measurement errors can also change it. The new example is a conditional design calculation.

**Why not full MD?** A targeted vector-polymer control may be useful. A whole-chromosome simulation with unconstrained attractions would increase model complexity before resolving the observation problem, and similar generic NAP-replication models already exist.

**Can you predict an experiment?** The current deliverable gives conditional predictions. A convincing biological prediction needs a calibrated observation map and a condition or scale not used to choose its parameters.

**Are the 65/50/33 kb lengths data?** No: simulated effective-load decay lengths. The source's ahead averaging interval is not a measured decay length.
