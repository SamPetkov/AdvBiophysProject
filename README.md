# AdvBiophysProject

Advanced biophysics project on the dynamic organisation of a replicating *Caulobacter crescentus* chromosome, based on Harju et al. and the accompanying supplementary material.

## Current scientific scope — 27 October 2026

**[Scope, evidence corrections and source-based target](PROJECT_SCOPE.md)** · **[New fork-profile comparison](analysis/chromosome_profile_audit/README.md)**

This is exclusively the bacterial-chromosome project, separate from the author's structural-arch/FEM uncertainty-quantification project. In older `bridge_*` modules, “bridge” means a hypothetical **DNA-protein crosslink**, not an engineering structure. The active model and localisation files were read and matched against the supplied archive; no arch/FEM import was found in that scoped inspection.

The necessary correction is scientific emphasis: the Gaussian DNA-crosslink models are conditional comparators, not a demonstrated GapR mechanism. The last recruitment experiment *assumes* a local preference. Protein conservation and a calculated distance response do not make that preference a predicted biological mechanism. These controls remain available, but they are not the headline explanation.

The new calculation returns to the recovered Harju inferred-model profiles. On both arms at 30, 45 and 60 minutes, the mean relative segment distance 30-100 kb ahead is lower than 200-300 kb ahead. The six contrasts range from -1.029 to -7.384 percentage points at nominal fork positions. The sign survives the declared registration offsets +/-10 and +/-20 kb; these are sensitivity choices, not measured uncertainty. At 75 minutes the unreplicated interval is too short and is excluded. At 10 minutes the contrast is opposite. The result is descriptive, not a biological significance test or new experimental measurement.

```sh
python -m pip install numpy
python -m unittest discover -s analysis/chromosome_profile_audit -p 'test*.py' -v
python analysis/chromosome_profile_audit/compare.py
```

Ten new tests pass locally. Input CSVs were extracted from the retained notebook with their embedded hashes checked; the original HDF5 has not been freshly retrieved. No full-repository or hosted CI success is claimed.

## Research question

Can replication-induced NAP redistribution and topology-dependent interactions explain the local chromosome-distance response, including its spatial contrast and recovery, without prescribing the desired deformation?

The core sequence is: reproduce a source statistic; implement source-grounded kinetics; calculate the same structural observable; test an unused time or genomic scale. The biological identity of each mechanical action must be justified separately. Generic DNA crosslinking, GapR stiffening, HU bending and topoisomerase action are not interchangeable.

## Retained reproductions and controls

- [Source-statistic reproduction and single DNA-crosslink/force comparison](docs/reproduction_and_bridge_results_20261025.md), with [code](analysis/reproduction_bridge_tests/).
- [Independent Figure 4C reproduction](analysis/harju_figure_reproduction/) and [history-driven Gaussian DNA-crosslink diagnostic](analysis/bridge_mechanics/).
- [Assumed-preference localisation sensitivity](docs/sync_and_localisation_20261026.md), with [code](analysis/conservative_localisation/). This is not derived supercoiling or kinetic recruitment.
- [History-aware replication–eviction and experimental-input mechanics](docs/uploaded_sources_revision_20261025.md), with [code](analysis/source_grounded_revision/).
- [Adversarial review](docs/adversarial_review_20261025.md), with [force-conditioned WLC controls](analysis/presentation_adversarial_controls/).
- [Methods/supplement review](docs/deep_literature_supplement_audit_20261025.md), with [force/preferred-strain equivalence](analysis/linear_source_equivalence/).
- [Literature synthesis](docs/literature_review_wake_20261025.md), [23-work ledger](literature/replication_wake_20261025/READING_LEDGER.md) and [supplement-access ledger](literature/deep_reading_20261025/READING_AND_ACCESS.md).
- [Moving-deformation null](analysis/wake_null_model/), [background controls](analysis/mechanism_discrimination/), [conservative NAP audit](analysis/nap_binding_checked/), [coupled NAP–load pilot](analysis/coupled_front/) and [earlier explorations](analysis/steering/).

Previously reported reproduction results and tests remain in their original execution records; they were not relabelled as rerun here. Recovered notebook exports, PDF vector-marker extraction and raw Hi-C are distinct evidence levels.

## Drive and presentation

[Shared results folder](https://drive.google.com/drive/folders/1U1sLobzYpQ2zij317rJi1K4bRUpa2M3T) · [Editable results document](https://docs.google.com/document/d/1LNOUIqiOGy5YaHzvDvolrYv2Q8FcbrZSsT0eOIjE5Y4/edit).

[Earlier dark presentation release](releases/2026-10-24-dark/README.md). The visual deck predates the scope correction and has not been replaced by this commit. Do not retain its claim that opposite speed trends uniquely distinguish mechanisms. The eight-minute presentation should foreground the chromosome paper, a reproduction, one tested extension and its limits—not all toy models.

## Licensing and evidence boundaries

Code and workflows: Apache-2.0. Original documentation and figures: CC BY 4.0. Third-party papers and data are not relicensed; see `THIRD_PARTY_NOTICES.md`.

The work includes inferred-source-statistic reproductions and conditional mechanism tests. It is not a full MaxEnt rerun, an explicit twist–writhe simulation, a calibrated whole-chromosome MD experiment, experimental validation or a novelty certification. The source-paper basis remains the supplied 8 April 2025 main text plus supplement; source-version reconciliation and original HDF5/configuration acquisition remain open.
