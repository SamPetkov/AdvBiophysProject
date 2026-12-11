# AdvBiophysProject

**Reproducibility study and mechanistic analysis of chromosome organization during DNA replication in *Caulobacter crescentus*.**

This repository investigates the fork-local chromosome restructuring reported by Harju *et al.*, [*Learning the dynamic organization of a replicating bacterial chromosome from time-course Hi-C data*](https://doi.org/10.1101/2025.04.03.647011) (bioRxiv, 2025). Using time-course Hi-C and 4D Maximum Entropy (`ChromMaxEnt4D`) polymer inference, Harju *et al.* inferred that loci 40 kb apart appear ~5% closer ahead of the replication fork and ~6–9% farther apart behind it at 30 min (~2–5% later). Here we reproduce their downstream ensemble summaries, test whether cell-to-cell fork-position heterogeneity alone can generate the inferred fork-local pattern, and systematically evaluate candidate biophysical mechanisms (supercoiling, protein eviction, precatenane winding, origin pulling, and loop-extrusion barriers).

## Final Presentation & Visuals

- **Final Group Review Slides (Google Slides):** [Harju — Group Review (two-minute fork section)](https://docs.google.com/presentation/d/1p1qvRkM-29QQr5zH52h-n4XjRnv8owZ9i9knXG8Ylhc/edit?usp=drivesdk)
- **Local Merged Slide Deck (PDF):** [`presentation/merged_deck_20261207/Slides_Harju_merged_20261207.pdf`](presentation/merged_deck_20261207/Slides_Harju_merged_20261207.pdf)
- **Explanatory Animations (`presentation/videos_20261205/`):**
  - `V1_supercoiling_domains.mp4` — steady-state supercoiling domain model compared against the 45-min inferred profile
  - `V2_fork_spread_artefact.mp4` — synthetic negative control showing how single-fork inference turns fork spread into an apparent compaction/extension dipole

---

## Overview of Work Performed

### 1. Downstream Reproduction of Harju *et al.* (`Reproduction/`)
- Recomputed numerical summaries directly from all 83,000 deposited MaxEnt conformations and authenticated exports.
- Recovered numerical contact maps, coordinate validations, strand densities, 40-kb distance profiles, the Figure 4C integral relaxation timescale ($\tau \approx 15.96\text{ min}$, error $< 10^{-13}\text{ min}$), and all **58 Supplementary Table S2 entries** (max error $1.72 \times 10^{-12}\text{ min}$).
- Note: this verifies downstream reproduction from released ensembles and exports; it is not an independent full-pipeline Hi-C/MaxEnt refit.

### 2. Fork-Spread Inference Controls & Spread-Aware Reanalysis (`analysis/harju_code_c0_*`, `c1_*`, `c2_*`, `fork_dispersion_*`)
- **Per-thread fork spread in `ChromMaxEnt4D`:** Restored per-thread fork-position distributions inside the authors' own inference code (`C0` baseline, `C1` real-data spread, `C1` gDNA spread sensitivity, `C2` synthetic negative controls).
- **Synthetic negative control (zero local mechanics):** Simulating population-averaged Hi-C with cell-to-cell fork spread and *no local mechanical effect* produces an apparent ahead-of-fork compaction dip under single-fork inference (**−8.2 to −4.7 pp** across arms at 30 and 45 min in the spread-aware comparison; **−4 to −7 pp** in C2-A/B). Including fork spread in the inference collapses this ahead-of-fork dip to **−2.1 to −0.2 pp**.
- **Real Hi-C data with fork spread:** Comparing real Hi-C against the synthetic reference with fork spread in both fits leaves the ahead-of-fork signal **within 0.62 pp**, while the clearest residual signal remains **behind the fork (+3.8 to +4.5 pp)**. Sensitivity checks across Hi-C column-sum and matched gDNA spreads show that 30-min contrasts depend on assumed fork placement and spread width.
- **Known-spring recovery test (3 seeds per target and time):** Known spring inputs (−4.50 / −4.53 pp ahead; +8.47 / +8.46 pp behind) failed the preregistered recovery criterion under spread-aware inference, demonstrating that Hi-C inversion with fork spread does not uniquely resolve the underlying local mechanics.

### 3. Ten-Candidate Mechanism Screen (`analysis/review_teammate_supercoiling_20261205/tm4/`, `analysis/phase23_*`)
- Passed ten synthetic fork-local conditions (supercoiling at 10 kb, 100 kb, and broad domains; NAP eviction; +5% replicated-DNA plateau; one-sister origin pulling; global compaction; combinations; and the authors' spring control) through Harju's single-fork inference (20 runs across 30 and 45 min) and scored them against eight 40-kb contrasts within 3 pp (`tm4_scorecard.png`).
- The highest-scoring candidate (+5% extension on replicated DNA) matched **5/8 contrasts** (no-mechanics reference with fork spread matched 2/8); no single mechanism satisfied the 8/8 criterion.

### 4. Biophysical Mechanism Models & Audits (`Supercoiling/`, `docs/`, `analysis/phase23_*`, `analysis/phase24_*`, `analysis/review_phase13_campaign_20261205/`)
- **Signed supercoiling theory & reduced rod mechanics (`Supercoiling/`, `docs/SIGNED_SUPERCOILING_DERIVATIONS_20261115.md`):** Derived exact sign symmetry in $|\Delta Lk|$ and the cancellation threshold (injecting positive twist into negatively supercoiled DNA initially extends the chain until $\sigma$ passes $|\sigma_0|$), alongside unit-tested closed-domain discrete rod and author-baseline adapter modules.
- **Supercoiling domain-range audit (`analysis/review_teammate_supercoiling_20261205/`, `analysis/phase23_*`):** Evaluated the steady-state positive-supercoiling domain model at matched 40-kb endpoint separation over 0–100 kb ahead of the fork at 45 min: 10-kb domains yield **−1.30%** (exponential residual) or **−0.62%** ($E_1$ residual) vs. **−6.9%** inferred in Harju Fig. 4D, with strong sensitivity to domain sampling, gyrase capacity scaling, and baseline extension fraction $\alpha$.
- **Behind-the-fork mechanisms (`analysis/phase24_remaining_hypotheses_local_20261206/`):** Tested bending-protein (NAP) eviction/reloading timescales (0.1–110 min), 3D Monte Carlo precatenane/braid compaction and force-extension under confinement (0.5 pN, 20 links), and sister-cohesion controls.
- **Loop-extrusion barrier campaign (`analysis/review_phase13_campaign_20261205/`):** 16-run/model statistical retest confirmed right-arm barrier bias (+1.0 lattice units, $p = 6 \times 10^{-6}$) while showing that top barrier-model rankings are not statistically separable.

---

## Repository Layout

| Directory | Contents |
|---|---|
| [`Reproduction/`](Reproduction/README.md) | Figure-by-figure downstream reproduction (Figures 1–5, 4C, 4D, Table S2), verification scripts, and figure gallery. |
| [`analysis/harju_code_c0_20261118/`](analysis/harju_code_c0_20261118/) | Baseline `ChromMaxEnt4D` reproduction (C0). |
| [`analysis/harju_code_c1_20261118/`](analysis/harju_code_c1_20261118/) | Real-data `ChromMaxEnt4D` inference with measured fork spread (C1). |
| [`analysis/harju_code_c1_spread_sens_20261123/`](analysis/harju_code_c1_spread_sens_20261123/) | Sensitivity of C1 contrasts to matched gDNA vs. Hi-C fork spreads. |
| [`analysis/harju_code_c2_20261119/`](analysis/harju_code_c2_20261119/) | Synthetic no-mechanics fork-spread negative controls (C2-A, C2-B). |
| [`analysis/fork_dispersion_20261117/`](analysis/fork_dispersion_20261117/) | Fork-position dispersion and smoothing-bias analysis. |
| [`analysis/fork_mechanisms_20261120/`](analysis/fork_mechanisms_20261120/) | Early comparison of fork-local mechanism hypotheses (M1–M3). |
| [`analysis/review_teammate_supercoiling_20261205/`](analysis/review_teammate_supercoiling_20261205/) | Supercoiling domain audit and TM4 10-mechanism scorecard. |
| [`analysis/phase23_teammate_audit_and_fork_profiles_20261206/`](analysis/phase23_teammate_audit_and_fork_profiles_20261206/) | Matched 40-kb supercoiling audit, fork profiles, and TM4B 28-readout verification. |
| [`analysis/phase24_remaining_hypotheses_local_20261206/`](analysis/phase24_remaining_hypotheses_local_20261206/) | Local sensitivity analyses for NAP eviction, 3D precatenane MC, origin pulling + braid, and cohesion. |
| [`analysis/review_phase13_campaign_20261205/`](analysis/review_phase13_campaign_20261205/) | 16-run/model loop-extrusion barrier campaign and statistics. |
| [`analysis/reproduction_bridge_tests/`](analysis/reproduction_bridge_tests/) | Shared SHA-verified export loader and unit tests for `Reproduction/Figure4C`, `Figure4D`, and `SupplementaryTableS2`. |
| [`Supercoiling/`](Supercoiling/README.md) | Reduced supercoiling/GapR mechanics, closed-domain discrete rod model, author-baseline adapter, and unit tests (large raw `.sqlite` MCMC chains omitted). |
| [`docs/`](docs/) | Technical result notes for C0, C1, C1 spread sensitivity, C2, fork mechanisms, and signed-supercoiling derivations. |
| [`presentation/`](presentation/) | Final merged slide deck (`merged_deck_20261207/`), explanatory videos (`videos_20261205/`), and figure credits. |
| [`paper/references.bib`](paper/references.bib) | BibTeX bibliography for principal scientific sources. |

---

## Quickstart & Automated Verification

Requires Python 3.11+.

```bash
python -m pip install -r requirements.txt
```

Run the automated unit tests and Figure 4C / 4D / Table S2 reproduction checks:

```bash
python -W error::RuntimeWarning -m unittest discover -s Supercoiling -p "test*.py" -v
python -W error::RuntimeWarning -m unittest discover -s Supercoiling/author_baseline -p "test*.py" -v
python -W error::RuntimeWarning -m unittest discover -s analysis/reproduction_bridge_tests -p "test*.py" -v
python -W error::RuntimeWarning Reproduction/Figure4C/run.py
python -W error::RuntimeWarning Reproduction/Figure4D/run.py
python -W error::RuntimeWarning Reproduction/SupplementaryTableS2/run.py
```

## Scope & Evidence Boundaries

- **Downstream reproduction vs. full refit:** `Reproduction/` verifies calculations from deposited ensembles and exports; it does not rerun the authors' raw Hi-C MaxEnt pipeline.
- **Non-identifiability vs. proof of absence:** The fork-spread controls show that single-fork inference can manufacture an ahead-of-fork compaction signature without local mechanics; they do not prove that no local mechanical effect exists in vivo.
- **Omitted large archives:** Raw 3D closed-domain `.sqlite` MCMC chains (~326 MB) and multi-GB HPC cluster trajectories are excluded from git; compact summary tables, receipts, and figures are retained.

## License & Citation

- **Code:** Licensed under the [Apache License 2.0](LICENSE).
- **Original writing and figures:** Licensed under [CC BY 4.0](LICENSE-DOCS.md).
- **Third-party sources:** Original papers, datasets, and upstream code remain under their own licenses; see [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) and [`NOTICE`](NOTICE).
- **Citation:** See [`CITATION.cff`](CITATION.cff).
