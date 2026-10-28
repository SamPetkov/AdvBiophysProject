# AdvBiophysProject

Advanced biophysics project on the dynamic organisation of a replicating *Caulobacter crescentus* chromosome, based on Harju et al. and the accompanying supplementary material.

## Latest executed work — 28 October 2026

**[Scientific report, derivations and status of every direction](docs/chromosome_progress_20261028.md)** · **[New code and reproduction commands](analysis/chromosome_progress_20261028/README.md)** · **[Numerical summary](analysis/chromosome_progress_20261028/results/key_results.json)**

Two connected advances: a full declared window/registration sensitivity analysis of recovered source profiles, and an explicit finite-pool NAP–load kinetic pilot with synthesis, saturation, eviction, inherited birth states and recognition/removal feedback.

The source check qualifies the preceding result. Near-fork compression is stronger than farther-ahead compression on both arms at 45–60 min for all admissible choices in the declared grid. The right arm at 30 min is window-dependent: 245 of its 1360 admissible choices change sign. These counts are not biological confidence levels. A stricter full-segment mask excludes twelve old negative-shift comparisons; all eighteen retained comparisons and the six nominal unshifted contrasts remain negative.

The kinetic model produces an occupancy excess without prescribing a broad affinity peak. At one illustrative setting, the near-minus-far occupancy contrast is 1.277 percentage points without removal feedback, 0.733 with feedback and 0.359 with an extreme nonlocal-transport control. These are NOT chromosome strains. The load source and recognition law are hypotheses; parent-to-daughter stress is recorded as transferred but unresolved. Independent refinement exposes residual spatial amplitude sensitivity. No structural fit or calibrated biological mechanism is claimed.

31 new and 10 retained source-profile tests pass locally. Six kinetic controls, seven independent refinement settings and a nine-case gain/feedback grid were executed. Full CSVs, logs and three dark Okabe–Ito figures are in the companion Drive release and regenerate from code. Hosted CI and a full-repository test run are not claimed.

## Scientific scope

**[Scope and evidence corrections](PROJECT_SCOPE.md)** · **[Earlier nominal fork-profile comparison](analysis/chromosome_profile_audit/README.md)**

This is exclusively the bacterial-chromosome project. In older `bridge_*` modules, “bridge” means a hypothetical **DNA-protein crosslink**. These Gaussian-network controls are not a demonstrated GapR mechanical law. The static allocation experiment assumes a local preference; the new kinetic model is a separate extension, not a retrospective relabelling of that experiment.

Can replication-induced NAP redistribution and topology-dependent interactions explain the local chromosome-distance response, including spatial contrast and recovery, without prescribing the desired deformation? The sequence is: reproduce a source statistic; implement source-grounded kinetics; calculate the same structural observable; test an unused time or scale. Generic DNA crosslinking, GapR stiffening, HU bending and topoisomerase action are not interchangeable.

## Retained reproductions and controls

- [Source-statistic reproduction and single DNA-crosslink/force comparison](docs/reproduction_and_bridge_results_20261025.md), with [code](analysis/reproduction_bridge_tests/).
- [Independent Figure 4C reproduction](analysis/harju_figure_reproduction/) and [history-driven Gaussian DNA-crosslink diagnostic](analysis/bridge_mechanics/).
- [Assumed-preference localisation sensitivity](docs/sync_and_localisation_20261026.md), with [code](analysis/conservative_localisation/). This is not derived supercoiling or kinetic recruitment.
- [History-aware replication–eviction and experimental-input mechanics](docs/uploaded_sources_revision_20261025.md), with [code](analysis/source_grounded_revision/).
- [Adversarial review](docs/adversarial_review_20261025.md), with [force-conditioned WLC controls](analysis/presentation_adversarial_controls/).
- [Methods/supplement review](docs/deep_literature_supplement_audit_20261025.md), with [force/preferred-strain equivalence](analysis/linear_source_equivalence/).
- [Literature synthesis](docs/literature_review_wake_20261025.md), [23-work ledger](literature/replication_wake_20261025/READING_LEDGER.md) and [supplement-access ledger](literature/deep_reading_20261025/READING_AND_ACCESS.md).
- [Moving-deformation null](analysis/wake_null_model/), [background controls](analysis/mechanism_discrimination/), [conservative NAP audit](analysis/nap_binding_checked/), [earlier coupled pilot](analysis/coupled_front/) and [earlier explorations](analysis/steering/).

Earlier execution records are retained and are not relabelled as rerun in this update. Recovered notebook exports, PDF vector-marker extraction and raw Hi-C are distinct evidence levels. The whole-project status table explicitly marks unexecuted ensemble reweighting, genomic association and whole-chromosome MD tasks.

## Drive and presentation

[Shared results folder](https://drive.google.com/drive/folders/1U1sLobzYpQ2zij317rJi1K4bRUpa2M3T) · [Editable results document](https://docs.google.com/document/d/1LNOUIqiOGy5YaHzvDvolrYv2Q8FcbrZSsT0eOIjE5Y4/edit).

[Earlier dark presentation release](releases/2026-10-24-dark/README.md). The native Google Slides deck received scoped text corrections on 28 October: opposite fork-speed trends no longer claim to uniquely identify processes. It was not rebuilt around all new results. Downloadable older decks remain historical artifacts. The eight-minute presentation should foreground the paper (~one minute), a reproduction, one tested extension and its limits.

## Licensing and evidence boundaries

Code and workflows: Apache-2.0. Original documentation and figures: CC BY 4.0. Third-party papers and data are not relicensed; see `THIRD_PARTY_NOTICES.md`.

The work includes inferred-source-statistic reproductions and conditional mechanism tests. It is not a full MaxEnt rerun, explicit twist–writhe simulation, calibrated whole-chromosome MD experiment, experimental validation or novelty certification. The source-paper basis remains the supplied 8 April 2025 main text plus supplement; source-version reconciliation and original HDF5/configuration acquisition remain open.
