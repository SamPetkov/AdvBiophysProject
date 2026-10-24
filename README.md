# AdvBiophysProject

Advanced biophysics project on the dynamic organisation of a replicating bacterial chromosome, based on Harju *et al.* and the accompanying supplementary material.

## Current release

**[Final dark presentation, report, figures and reproducible sources — 24 October 2026](releases/2026-10-24-dark/README.md)**

The current release contains a native Google Slides deck and editable PowerPoint with **9 main slides timed to 480 seconds plus 6 backup slides**, a scientific report in Google Docs/PDF/DOCX, a dark figure booklet, and the complete code/results bundle on Drive. The deck uses the Okabe–Ito colour-universal palette, removes chart gridlines and the earlier grey dividers, and adds a minimal title slide plus conceptual mechanism slides.

## Scientific question

What can the structural response to a moving replication fork reveal about chromosome mechanics, molecular turnover and organisation?

Harju infers extension behind and compaction ahead of replication forks. The project separates three levels that must not be conflated: protein bookkeeping, an effective fork-generated load, and the measured mean segment-distance statistic. Current results include a controlled fork-speed prediction, a refined coupled-model speed sweep, a 16,000-pair free-chain mechanics calculation, feedback restrictions, signed-topology controls and inference/identifiability diagnostics.

## Repository map

- `analysis/nap_binding_checked/`: checked Part 6 source and audit runners.
- `analysis/coupled_front/`: conservative coupled pilot, controls and tests.
- `analysis/steering/`: executed scientific explorations, retained result tables, release checks and dark figure builder.
- `docs/final_dark_scientific_summary.md`: correspondence-free synthesis of the final scientific story.
- `paper/report.tex`: LaTeX report source; the checked final PDF/DOCX are linked from the release index.
- `presentation/build_dark_deck.js`: portable dark-deck builder with a native title-slide fallback.
- `releases/2026-10-24-dark/README.md`: verified Drive/Google Workspace links, regeneration commands and claim boundaries.

## Rebuild the dark release

```sh
python -m pip install -r analysis/steering/requirements.txt
python analysis/steering/make_dark_chart_assets.py
cd presentation
npm install
node build_dark_deck.js
```

Run the deterministic calculation checks with:

```sh
python analysis/steering/test_release.py
```

## Licensing and status

Code and computational workflows: Apache-2.0. Original documentation, figures and presentation material: CC BY 4.0. Third-party papers, data and assets are not relicensed; see `THIRD_PARTY_NOTICES.md`.

The completed examples are analytical and numerical mechanism tests, **not a quantitative biological fit, an explicit twist–writhe simulation or proof of a unique molecular mechanism**. The first useful structural comparison still requires the authors' processed `Full_MaxEnt_correct_oridist_fast.h5` file.
