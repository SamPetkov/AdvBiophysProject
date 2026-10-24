# Eight-minute presentation storyboard

## Working title

**What generates the chromosome wake behind a bacterial replication fork?**

Target: 7 main slides, 8 minutes, followed by 5--8 minutes of questions. Use large figures and keep equations to one per slide.

## Slide 1 -- The inference problem (0:00--0:50)

**Visual:** circular chromosome with two forks, growing cell, and a small Hi-C contact map.

**Message:** time-course Hi-C is population-averaged and does not distinguish cis from trans contacts after replication. Harju *et al.* use MaxEnt plus an ori-separation constraint to infer chromosome ensembles.

**Speaker line:** “The paper’s contribution is not one reconstructed chromosome, but a minimally constrained distribution of chromosome conformations at six replication stages.”

## Slide 2 -- What the paper explains, and what remains unexplained (0:50--1:50)

**Visual:** paper Fig. 3 on the left and a simplified mechanism table on the right.

- ori pulling: establishes linear order;
- loop extrusion: helps organize unreplicated regions;
- neither produces the local fork wake.

The paper explicitly reports that the local pattern is inferred from Hi-C, while the large-scale mechanisms do not generate it. The supplementary model also allows strand passing and does not conserve topology, so it cannot explicitly model supercoiling.

## Slide 3 -- The fork wake (1:50--2:45)

**Visual:** paper Fig. 4 kymograph with two annotations only:

- roughly 5% compaction ahead;
- roughly 10% extension behind, relaxing over 10--20 min.

**Question:** can NAP redistribution and fork-generated torsional stress produce both localization and magnitudes without prescribing the answer?

## Slide 4 -- What our checked NAP model actually establishes (2:45--3:55)

**Visual:** protein-accounting diagram and compact table of the four reproduced scenarios.

Key distinction:

\[
\text{site capacity}\rightarrow\text{protein occupancy}\not\equiv\text{chromosome extension}.
\]

A well-mixed eviction pulse enriches all equivalent unreplicated regions equally; it does not select “ahead of the fork.” Therefore the NAP-only baseline requires an additional spatial or affinity asymmetry.

## Slide 5 -- Our proposed coupled model (3:55--5:15)

**Visual:** moving fork, depleted sites behind, effective positive-load field ahead, GapR/topoisomerase feedback.

Show only:

\[
R=k_{\rm on}c e^{\gamma s}(S-b)-k_{\rm off}b,
\qquad
\partial_t s=D_s\partial_x^2s+j_{\rm fork}-(k_0+k_Gb)s.
\]

**Message:** stress can localize binding; binding can in turn accelerate stress removal. This feedback can be non-monotonic, so adding NAPs need not simply increase compaction.

## Slide 6 -- Tests that can falsify the mechanism (5:15--6:45)

**Visual:** four-panel phase diagram / controls.

1. no topology-sensitive affinity;
2. no occupancy-dependent stress removal;
3. finite versus replenished protein pool;
4. topological barriers versus free diffusion.

A successful parameter region must simultaneously reproduce:

- localized ahead response;
- depleted and relaxing behind response;
- correct width hierarchy;
- a held-out perturbation or genomic scale.

## Slide 7 -- Conclusion and next measurement (6:45--8:00)

**Three statements:**

1. The checked NAP model is legitimate as an occupancy model, not yet as a strain model.
2. The most direct extension is a coupled moving-front model, not a second imposed spring profile.
3. The discriminating experiment is joint time-resolved NAP occupancy and local chromosome geometry around fork passage, ideally under GapR and gyrase/topoisomerase perturbations.

End with one falsifiable signed prediction once the parameter scan is complete.

# Backup slides

1. MaxEnt derivation and cis/trans contact definition.
2. Protein conservation at replication.
3. Exact travelling-front threshold from Part 6.
4. Table S2 relaxation-time heterogeneity.
5. Two-clock identifiability calculation.
6. Why well-mixed redistribution cannot localize ahead.
7. GapR micromechanics: contour length, bending stiffness, twist stiffness.
8. Relation to the 2026 NAP-clustering replication model.
9. Parameter provenance and units.
10. Limitations: inferred geometry, synchronization, no explicit linking-number conservation.

# Expected questions

**Why GapR rather than a generic NAP?** GapR is directly connected to *Caulobacter* replication and topology-sensitive binding, but the mechanical closure must remain protein-specific.

**Does the paper already propose NAPs and supercoiling?** Yes. The new contribution is to model their coupling and localization explicitly, enforce conservation, and expose a falsifiable parameter regime.

**Why not full MD immediately?** The paper’s coarse-graining cannot resolve NAP binding or supercoiling explicitly. A reduced model first determines which couplings and signs a costly simulation must implement.

**Can the 10-minute decay identify a rebinding time?** Not necessarily. Occupancy recovery and mechanical relaxation can generate indistinguishable geometric tails without an additional observable.
