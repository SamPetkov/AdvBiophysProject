# AdvBiophysProject

## New: whole-parent versus fork-local topology (1 Nov 2026)

**[Derivation and scope](docs/shrinking_parent_domains_20261101.md)** · **[Reproducible code and 17 new checks](analysis/shrinking_parent/README.md)** · **[Dark figures](analysis/shrinking_parent/figures/01_shrinking_vs_local.png)** · **[PDF and complete Drive release](https://drive.google.com/drive/folders/1_LVQP8OZfEb426yJdulPqj8kwI43-1Cj)**

We added a conservative **two-fork, shrinking parental-domain** model as an adversarial control on the previous constant-length torsional model. At constant hypothetical rates, a globally mixed shrinking parent gives a 60/30-min excess-density ratio of 2.15–2.55 for two export assumptions, whereas a separate fixed-length 10-kb fork-window comparator gives 1.05. Exact moving-volume identities and 39 scoped tests (17 new, 22 retained rerun) were checked. **This is not a fit or prediction of the inferred chromosome mean-distance plateau**: local topology, stress transfer, protein binding and nonlinear mechanics remain unmeasured. The 8-minute main talk should not be lengthened merely to include this result; use it in backup to explain why domain choice matters.


## Source-informed torsional-turnover control — 31 October 2026

**[Derivation and conditional results](docs/topological_turnover_20261031.md)** · **[Executable code and 22 tests](analysis/topological_turnover/README.md)** · **[Drive report and figures](https://drive.google.com/drive/folders/1Blxa5yIYK4wAXsbUBsiQG7iXR_rqsSaq)**

A fork progressing at 33 kb/min corresponds to about 52 potential helical turns per second, but the retained fraction, domain size, topoisomerase removal and export are distinct unknowns. At fixed domain and retained fraction, depletion increases steady retained stress only when clearance falls proportionally more than fork speed. The illustrative 12/33 speed ratio leads to *opposite* load changes for hypothetical twofold and fourfold reductions of total clearance. These are **conditional winding budgets**, not measured in-vivo supercoiling, chromosome extension, or a calibrated molecular mechanism. Source Guo 2018's enzyme stimulation factors cannot be equated with in-vivo total clearance factors. Tests and exact provenance are kept in the new module; the existing feedback and geometry calculations are unchanged.


Advanced biophysics project on the dynamic organisation of a replicating *Caulobacter crescentus* chromosome, based on Harju et al. and the accompanying supplementary material.

## Current presentation and executed work — 31 October 2026

**[Focused native Google Slides](https://docs.google.com/presentation/d/1g_b5EhHpnRHVTFhJcXIcbZ6FzvvFp6UPpYzgFHfrehk/edit)** · **[Scientific update](docs/presentation_science_20261031.md)** · **[New geometry code](analysis/nap_geometry_budget/README.md)** · **[Presentation index](presentation/focused_20261031/README.md)**

A rebuilt dark Okabe–Ito presentation contains nine main slides allocated eight minutes and eleven technical backups. It follows a single argument: reproduce an inferred structural result, calculate conservative recruitment, and test the mechanical link from finite protein counts to mean segment distance. The earlier deck is retained as a historical artifact, not silently overwritten.

This round freshly reconstructed the Fig. 4C fit (15.963 minutes), reran three common-resolution kinetic controls and extended the mechanical check from fully flexible hinges to fixed finite bends. In the declared free-chain model, 100 dispersed 60-degree bends in 40 kb reduce mean distance by 7.40%; removing them extends it by 7.99%. This is an architectural comparator, not a measured GapR/HU bending law or a chromosome fit. The existing local stiffening/shortening case gives +0.414%; its 200,000-chain statistics were recomputed from retained samples, not resimulated.

161 scoped local tests passed: 10 source-profile, 31 kinetics/robustness, 72 kinetic-channel/protocol, 40 geometry and eight figure-reproduction checks. These are not a full-repository or hosted CI success. The PDF figures, source matrices, sampled chains, deck builder and full logs are preserved in the matching Drive release. See the scientific report for exact execution and assumption boundaries.

## Scientific scope

**[Scope and evidence corrections](PROJECT_SCOPE.md)** · **[Nominal fork-profile comparison](analysis/chromosome_profile_audit/README.md)**

This is exclusively the bacterial-chromosome project. In older `bridge_*` modules, “bridge” means a hypothetical DNA-protein crosslink. Gaussian-network controls are not a demonstrated GapR mechanical law. A prescribed recruitment preference is a sensitivity experiment, not derived topology-dependent kinetics.

Can replication-induced NAP redistribution and topology-dependent interactions explain the local chromosome-distance response, including spatial contrast and recovery, without prescribing the desired deformation? The sequence is: reproduce a source statistic; implement source-grounded kinetics; calculate the same structural observable; test an unused time or scale. Generic DNA crosslinking, GapR stiffening, HU bending and topoisomerase action are not interchangeable.

## Retained source tests and kinetic extensions

- [Finite-pool perturbation protocols](docs/release_protocols_20261030.md): affinity reset and protein washout are not equivalent.
- [Numerical reliability and matched-rise kinetics](docs/kinetic_reliability_20261030.md).
- [Matched-affinity kinetic channels](docs/kinetic_channels_20261029.md), with [code](analysis/kinetic_channels/README.md).
- [Source-profile robustness and kinetic pilot](docs/chromosome_progress_20261028.md), [code](analysis/chromosome_progress_20261028/README.md) and [summary](analysis/chromosome_progress_20261028/results/key_results.json). Near-fork compression is robust to the declared analysis choices at 45–60 min, but the right arm at 30 min is window-dependent. These are correlated inferred-model means, not biological confidence levels.
- [Source-statistic reproduction and single DNA-crosslink/force comparison](docs/reproduction_and_bridge_results_20261025.md), with [code](analysis/reproduction_bridge_tests/).
- [Independent Figure 4C reproduction](analysis/harju_figure_reproduction/) and [history-driven Gaussian DNA-crosslink diagnostic](analysis/bridge_mechanics/).
- [Assumed-preference localisation sensitivity](docs/sync_and_localisation_20261026.md), with [code](analysis/conservative_localisation/).
- [History-aware replication–eviction and experimental-input mechanics](docs/uploaded_sources_revision_20261025.md), with [code](analysis/source_grounded_revision/).

## Other research directions and critical reviews

- [Adversarial review](docs/adversarial_review_20261025.md), with [force-conditioned WLC controls](analysis/presentation_adversarial_controls/).
- [Methods/supplement review](docs/deep_literature_supplement_audit_20261025.md), with [force/preferred-strain equivalence](analysis/linear_source_equivalence/).
- [Literature synthesis](docs/literature_review_wake_20261025.md), [reading ledger](literature/replication_wake_20261025/READING_LEDGER.md) and [supplement-access ledger](literature/deep_reading_20261025/READING_AND_ACCESS.md).
- [Moving-deformation null](analysis/wake_null_model/), [background controls](analysis/mechanism_discrimination/), [conservative NAP audit](analysis/nap_binding_checked/), [earlier coupled pilot](analysis/coupled_front/) and [earlier explorations](analysis/steering/).

Earlier execution records remain dated records, not claims of fresh reruns. Ensemble reweighting, genomic association, new whole-chromosome MD and a quantitative biological fit are not completed by this release. Opposite speed trends alone do not uniquely identify molecular processes.

## Drive and artifacts

[Shared results folder](https://drive.google.com/drive/folders/1U1sLobzYpQ2zij317rJi1K4bRUpa2M3T) · [Editable results document](https://docs.google.com/document/d/1LNOUIqiOGy5YaHzvDvolrYv2Q8FcbrZSsT0eOIjE5Y4/edit) · [Editable current PowerPoint](https://docs.google.com/presentation/d/1UM41INmAmVjLdkmofZIteYBl290Kxjkd/edit?rtpof=true).

The current presentation and its builder are indexed above. [Earlier dark release](releases/2026-10-24-dark/README.md) is preserved. Rehearsal is required; the eight-minute allocation is not a guarantee of speaking duration.

## Licensing and evidence boundaries

Code/workflows: Apache-2.0. Original writing/figures: CC BY 4.0. Third-party papers and data are not relicensed; see `THIRD_PARTY_NOTICES.md`.

The work contains source-statistic reproductions and conditional mechanism tests, not a full MaxEnt rerun, explicit twist–writhe simulation, calibrated whole-chromosome MD experiment, experimental validation or novelty certification. The source basis remains the supplied 8 April 2025 main text plus supplement. The linked revised version and original HDF5/configuration acquisition remain unresolved. The geometry-to-biology assumptions and finite site density must remain explicit.
