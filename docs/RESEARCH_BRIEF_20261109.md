# Advanced biophysics: Harju / GapR / supercoiling

Confirmed by the user — 9 November 2026. This checkpoint precedes a broad literature campaign, major implementation, external writes, or expensive simulation, as requested in the supplied AGENTS.md.

## Exact question and deliverables

Can a literature-constrained model of replication-generated DNA torsion, GapR and topoisomerase action, and SMC loops explain the replication-associated local chromosome-distance changes reported by Harju et al. in Caulobacter crescentus? Determine which mechanisms the available observations distinguish, including the possibility that none is sufficient or identifiable.

Deliver: (1) an audited figure-by-figure reproduction status; (2) a primary-paper and data evidence matrix, with a GitHub literature folder; (3) explicit competing physical hypotheses and equations; (4) runnable, versioned baseline and model comparisons; (5) calibration, independent validation, uncertainty and failure reports. Preserve Reproduction/, Supercoiling/, and Extensions/ as established in the repository.

## Recovered starting point (documentation inspected; computations not rerun here)

- Canonical repository: https://github.com/SamPetkov/AdvBiophysProject . Observed main head: 19d4e43cb766d7273a42a4aedfd56f0612d4f15c, 8 November 2026. CONTINUE_HERE.md is the active handover; LATEST_RESULTS.md is older, dated 29 October.
- Handover records runnable Figure 4C, Figure 4D summary, all 58 Table S2 entries, unchanged author 1D kernels, a deposited SMC trajectory, reduced GapR mechanics, and 80 local tests. These are recorded results, not checks repeated in this recovery session.
- Full MaxEnt inference, complete Figures 1–3, remaining Figure 4 panels, and Figure 5's full 3D simulation remain incomplete.
- Current force-clamp mechanics has no 3D chromosome centreline. Its axial extension is not the source chromosome-distance observable. An SMC torsional boundary is a hypothesis. A mechanistic resolution has not been established.
- Shared Drive: https://drive.google.com/drive/folders/1AEBeHSAHb-aeHWqXAqCNbd-jL-On-dMv . Latest folder: https://drive.google.com/drive/folders/1N3RedyAVqaEvztB77pKx34H2u7tWg70m . The latter currently lists one model-control video.
- Zotero local API is reachable. Title/metadata searches for Harju and GapR returned no items; no dedicated project collection was listed. Proposed collection: Physics / Advanced Biophysics — Harju, GapR and supercoiling. Zotero was subsequently dropped at the user’s request; use literature/supercoiling_20261109/ on GitHub instead.

## Definitions, inputs and assumptions

- Primary target: the source-defined ensemble mean Euclidean distance over a genomic separation Delta = 40 kb, d(g,t;Delta) = E[||r(g+Delta/2,t) - r(g-Delta/2,t)||], with exact indexing, normalisation, ensemble and source units recovered before comparison. It is not RMS distance or force-clamp extension.
- Genomic positions and lengths: bp or kb, explicitly converted; time: minutes for source comparisons, seconds where required by mechanics; force: pN; physical lengths: nm; energy: pN nm; torque: pN nm per radian. Do not assign a physical chromosome-length calibration without provenance.
- Linking differences are in turns. Define sigma relative to a declared reference Lk0. Distinguish the bare and GapR-conditioned natural reference. Use Lk = Tw + Wr only with a specified closed ribbon or auditable closure convention; a coarse torsional field alone is not geometric writhe.
- Recover fork positions, initial protein/material states, SMC loading and turnover, parent/daughter topology, fork rotation, and boundary conditions from each source configuration. Test transparent, leaky and closed torsional boundaries separately. Declare prescribed inputs and fitted quantities.
- Inputs: pinned author code and deposited trajectories; experimental Hi-C where accessible; released inferred ensembles/summaries; verified primary papers and supplements. Keep raw observations, inference outputs, digitisation and synthetic results distinct. Reconcile paper versions and code/deposit configurations.
- Candidate source seeds already in the handover: Harju DOI 10.1101/2025.04.03.647011; Wei 10.1093/nar/gkag729; Guo 10.1016/j.cell.2018.08.029; Marko 10.1103/PhysRevE.76.021926; Vanderlinden 10.1093/pnasnexus/pgac268. Verify sources directly and search for newer and contrary primary evidence after confirmation.

## Competing approaches and non-goals

1. Reproduce the authors' original baseline and its observation operator before changing its constitutive laws.
2. Use reduced free-energy and kinetic models to isolate GapR preferred-twist shifts, changes in bending/twist stiffness, and catalytic topoisomerase effects. Retain a finite-pool redistribution comparator and transparent-SMC control.
3. Compare passive SMC torsional insulation with active motor coupling in a justified spatial/3D model. Specify topology, discretisation and motor work before implementation. A coarse-grained polymer model needs a scale audit before being assigned DNA twist/writhe physics.

Do not assume a desired mechanism exists. Do not identify GapR with a DNA crosslink spring without supporting evidence, impose an ahead-of-fork enrichment and report it as a prediction, or fit a separate geometry gain at each time. A complete molecular simulation of every supporting paper is outside the first milestone. Retain all main-paper figure reproduction obligations in the registry.

## Evidence and acceptance criteria

- First milestone: restore an auditable local baseline; rerun the retained Figure 4C/4D/Table S2 checks and relevant existing tests; inventory the exact remaining figure gaps; produce the literature/data matrix and a feasible model-comparison specification.
- Obtain the authentic Wei concentration-resolved Table S1 if accessible, including uncertainties and assay conditions. If unavailable, identify precisely which parameters cannot be calibrated. Resolve or bracket the recorded factor-of-pi convention discrepancy without presuming an error in the authors' analysis.
- Each evidence-matrix entry records DOI/version, exact figure/table, species, assay, conditions, units, measured quantity, inferred quantity, supported model constraint, and limitations. Capture contradictions rather than choosing only supportive papers.
- Before fitting, declare the calibration set and reserve at least one observable, force, time or genomic scale for independent validation. Reproducing a calibration point does not count as validation. Use a common observation operator and shared parameters across conditions.
- Candidate chromosome models must confront spatial near/far contrasts, behind-fork recovery, and a held-out time or scale, with uncertainty appropriate to the data. Establish identifiability limits; inferred model means alone do not supply biological confidence intervals.
- Verify governing equations, dimensions and signs; limiting and null cases; topology/linking and protein accounting; energy dissipation or explicit work; initial/boundary consistency; timestep and mesh refinement; stochastic seed/replicate sensitivity; calibration uncertainty and parameter sensitivity. Compare a short original 3D baseline before any production run.
- Distinguish analytical identities/proofs, numerical convergence evidence, empirical agreement and untested biological hypotheses in every report. Never present numerical agreement as a proof or test success as biological validation.

## Cost and confirmation gates

Proposed first block: approximately 1–2 hours of source/literature recovery, environment inspection and bounded CPU checks; no paid compute. Estimate actual test cost from the environment. Produce intermediate evidence tables and reproduction logs.

Full 3D work may take hours to days and may require a GPU; its cost cannot be responsibly specified until code compatibility, hardware and a short baseline are checked. Return the measured pilot cost and concrete model specification before an expensive production campaign or major 3D rewrite. Obtain separate authorisation for paid services or contacting authors/collaborators.

The user confirmed this brief and authorised literature recovery, baseline reruns, GitHub checkpoints and progression to 3D. They subsequently explicitly dropped Zotero in favour of the GitHub literature folder. This draft proposes literature/evidence recovery first, baseline reproduction second, then the smallest model comparison capable of testing the physical hypotheses.
