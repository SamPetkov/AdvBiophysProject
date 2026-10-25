# AdvBiophysProject

Advanced biophysics project on the dynamic organisation of a replicating bacterial chromosome, based on Harju *et al.* and the accompanying supplementary material.

## Latest research — 25 October 2026

**[Literature-informed assessment: does the moving mechanical alternative make sense?](docs/literature_review_wake_20261025.md)**

The review covers **23 distinct research works (22 beyond the supplied Harju preprint)**, with paper-by-paper evidence, limitations and reading depth in the **[annotated ledger](literature/replication_wake_20261025/READING_LEDGER.md)** and an accompanying **[BibTeX bibliography](literature/replication_wake_20261025/references.bib)**. Abstract-only screening is explicitly excluded from this count.

The previously local **[moving-deformation null model](analysis/wake_null_model/README.md)** is now versioned here. Its 13 retained tests and 13 new literature-driven tests all pass locally. The new checks address 3D orientation, force/reaction balance, signed sources and multiscale observation identities. No Harju profile or experimental parameter was fitted.

**Current conclusion:** the alternative is a useful falsifiable null, not an established biological mechanism. Opposing speed trends do not identify two molecular processes. Uniform restoring forces, source direction/reaction and the conversion to mean 3D distance need explicit justification. NAPs can generate chromosome mechanics; compare transmitted deformation with local constitutive remodelling rather than presenting them as mutually exclusive biological categories.

## Presentation release

**[Dark presentation, report, figures and reproducible sources — 24 October 2026](releases/2026-10-24-dark/README.md)**

The presentation release contains a native Google Slides deck and editable PowerPoint with 9 main slides timed to 480 seconds plus 6 backup slides, a scientific report in Google Docs/PDF/DOCX, a dark figure booklet, and a source/results bundle on Drive. These presentation artifacts predate the latest literature assessment. The new mathematical limitations supersede any stronger mechanistic interpretation in older slides; the deck was not rewritten in this literature pass.

## Scientific question

Do the fork-associated changes in mean segment distance require local material remodelling, or are they consistent with transmitted displacement under a physically specified force balance and a correct 3D observation model?

The research programme remains broader than the eight-minute talk. Conservative NAP kinetics, topology-sensitive feedback, mechanical response, inference robustness and local-to-global effects remain separate, testable branches. No branch is the presentation winner merely because it was implemented first.

## Repository map

- `literature/replication_wake_20261025/`: 23-work reading ledger and bibliography.
- `docs/literature_review_wake_20261025.md`: current evidence-based assessment, derivations and model-comparison plan.
- `analysis/wake_null_model/`: analytical mechanical alternative, 3D observation/source controls, 26 tests and regenerable figures/tables.
- `analysis/mechanism_discrimination/`: retained single-field, background and spatial-window diagnostics.
- `analysis/nap_binding_checked/`: checked Part 6 source and audit runners.
- `analysis/coupled_front/`: conservative NAP–load pilot, controls and tests.
- `analysis/steering/`: earlier scientific explorations, retained result tables and release checks.
- `docs/math_audit_and_status.md`: earlier mathematical audit and execution ledger.
- `paper/report.tex` and `presentation/build_dark_deck.js`: earlier report and presentation sources.

## Reproduce the new calculations

```sh
python -m pip install -r analysis/wake_null_model/requirements.txt
python -m unittest discover -s analysis/wake_null_model -p 'test*.py' -v
python analysis/wake_null_model/run_checks.py
python analysis/wake_null_model/literature_checks.py
python analysis/wake_null_model/make_figures.py
```

The new scripts write inside their own module and do not overwrite the NAP or presentation outputs. See each module's README for the earlier experiments. The new CI step runs the 26-test module; hosted CI success is not claimed.

## Licensing and evidence boundaries

Code and computational workflows: Apache-2.0. Original documentation, figures and presentation material: CC BY 4.0. Third-party papers, data and assets are not relicensed; see `THIRD_PARTY_NOTICES.md`. The literature review links primary texts rather than redistributing them.

The completed examples are analytical and numerical mechanism tests, **not a quantitative biological fit, an explicit twist–writhe simulation or proof of a unique molecular mechanism**. The first structural comparison still requires the authors' processed `Full_MaxEnt_correct_oridist_fast.h5`; orientation/ensemble diagnostics additionally require sampled configurations. The source-paper basis remains the supplied 8 April 2025 version and supplement.
