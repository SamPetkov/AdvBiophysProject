# Eight-minute presentation: from reproduction to a testable kinetic model

## Recommended title

**Replication reshapes the chromosome: testing protein redistribution**

This is a storyboard and speaking recommendation, not an updated visual deck.
Keep the dark Okabe-Ito style, no decorative imagery, no grey grids, and no
correspondence/administrative content. Rehearse rather than claiming a fixed
word count guarantees the timing.

| Slide | Time | One message and visual |
|---|---:|---|
| 1. The question | 0:15 | What reorganises DNA immediately around a replication fork? Plain title, names and chromosome-specific framing. |
| 2. Harju's contribution | 0:45 | Hi-C + origin microscopy -> MaxEnt ensembles; global organisation vs local wake. Use the paper's Fig. 4 with attribution. Inferred distances are not direct single-cell trajectories. |
| 3. We reproduce the structural result | 1:15 | Show the retained Fig. 4C reconstruction (15.963 min vs rounded 16 min). Add only a compact callout that late near-fork compression survives the declared window choices. State recovered-summary/figure source level, not raw Hi-C reproduction. |
| 4. From a hypothesis to conserved kinetics | 1:30 | Define bound protein, free pool and duplicated binding capacity; eviction releases proteins, synthesis supplies them. Add fork load -> recognition -> removal feedback. This is effective load, not explicit twist/writhe. |
| 5. What the model predicts | 1:30 | One occupancy-profile figure with recognition off, recognition on and removal feedback. Recruitment localises; feedback weakens it. Axis must say occupancy, not extension. |
| 6. What would distinguish the kinetics? | 2:00 | First explain same affinity/different transient at fixed basal rates. Show the finite-pool matched-rise/affinity-reset figure: recruitment can be ambiguous after fitting one basal rate; a controlled change in affinity separates the candidates. Explicitly contrast protein washout at unchanged affinity, which does not. All rates illustrative. |
| 7. Conclusion | 0:45 | Reproduced an inferred structural statistic; built and tested conservative recruitment; derived a kinetic measurement requirement. The geometry map remains the next physical obligation. |

Total: 480 seconds. Title and source-paper overview occupy the first minute.

## Best current result to defend

The model generates local protein enrichment without prescribing an extended
recruitment profile. That remains a conditional kinetic result, not an
explanation of chromosome compaction. Matching equilibrium affinity does not
fix the response during finite exposure. A controlled affinity reset can resolve the
specific basal-rate/channel ambiguity under the stated assumptions. Protein
washout at unchanged affinity cannot; do not label the two interventions alike.

## Backup material only

Independent ODE and mesh/time convergence; unit-invariant solver correction;
inherited RE gradient; force-conditioned WLC mechanics; mechanical null and
its limits; force/preferred-strain equivalence; source-version and data-provenance
ledger. Retain them for questions, not as six unrelated main results.

## Questions to prepare

**Does the model reproduce the chromosome wake?** Not yet quantitatively: it
predicts protein occupancy. The proper comparison is Harju's mean Euclidean
segment distance and requires justified mechanics.

**What did you actually reproduce?** A published relaxation fit from the retained
source values/figure extraction, plus a descriptive spatial comparison of
inferred-model profiles. Not the complete MaxEnt or raw Hi-C pipeline.

**Is the rate-channel distinction new physics?** No; it is a standard kinetic
principle made explicit in this candidate mechanism. Our contribution is the
conservative implementation, controls, source-specific interpretation and test.

**Is 7.2 min the proposed experimental delay?** No. It is the optimum separation
time for two declared noiseless synthetic candidates. Real assay rates, input
control, measurement error and available sampling constrain the design.

**Why not present the opposite speed trends as identification?** A single moving
mechanical field can already produce both trends. Speed can constrain a model,
but does not uniquely name the molecular mechanism.

## Protocol-specific correction

The main experimental-design figure is now
`analysis/kinetic_channels/figures/release_protocols_20261030/02_affinity_reset.png`.
The counterexample is `01_washout_same_affinity.png`; do not show all three
new figures as additional main slides. The heterogeneity scan belongs in backup.

**Does washout measure the missing basal rate?** Not necessarily. If DNA remains
in the same high-affinity state, all fitted candidates have the same effective
off rate. Wei's washout experiments remove protein and do not impose our ideal
affinity reset. The proposal requires measured/control of the DNA perturbation
and the free-protein conditions, and remains a two-state model test.
