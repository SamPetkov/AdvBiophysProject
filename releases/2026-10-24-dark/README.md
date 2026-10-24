# Final dark release — 24 October 2026

**A replication fork as a moving probe**  
Samuil Vladimirov Petkov · M2 Advanced Biophysics · ENS–PSL

This release contains only the scientific work and reproducibility materials. Draft messages and administrative notes are excluded.

## Open the final materials

- [Native Google Slides — dark 8-minute presentation](https://docs.google.com/presentation/d/1O0YC5qvx2BrSvyhxBRMSrtWRh3TsNrbsRve7XUD7agk/edit)
- [Editable PowerPoint on Drive](https://docs.google.com/presentation/d/13KMRt7mGS-wglg_LO8y51_jeNuVIceIs/edit?rtpof=true)
- [Presentation PDF](https://drive.google.com/file/d/1EFOcweyIgzfBLIK9ie7vFvEHgVTm_VdV/view)
- [Native Google Docs project report](https://docs.google.com/document/d/1HND6yvi8Kkv2y0zLcgpZ4-sJjdebQdxZ7r9keQ0MbnM/edit)
- [Report PDF](https://drive.google.com/file/d/1YGaCGcg3TDGd8nN4Im2qMkhZLeMAc_hD/view)
- [Dark figure booklet](https://drive.google.com/file/d/1Ap-xVtKCn-2_XqBZUt5pVfUvnIa2U_5J/view)
- [Complete source/results bundle](https://drive.google.com/file/d/16XOdwmbmXTthwGrB0J353uoApH4DwHP3/view)
- [Drive release folder](https://drive.google.com/drive/folders/122NLEcluqKhIWKgzRdZmSuvUxOSiECfD)

## Presentation

Nine main slides total exactly **480 seconds**:

1. title and framing;
2. paper overview;
3. molecular bookkeeping versus load versus geometry;
4. exact moving-fork speed scaling;
5. refined coupled-model speed sweep;
6. scale-dependent mechanical sign;
7. negative feedback logic;
8. perturb–measure–predict experiment design;
9. conclusion.

Six backup slides cover feedback, signed topology, relaxation identifiability, inference ambiguity, sister separation and evidence boundaries.

The deck uses a dark navy design and the Okabe–Ito colour-universal palette. Chart gridlines and the previous grey divider lines were removed. The native Google Slides conversion was exported back to PDF and visually checked against the local PowerPoint render.

## Reproducible sources

- `analysis/steering/make_dark_chart_assets.py`: rebuilds the dark, grid-free charts from the retained CSV files and analytic fallbacks.
- `analysis/steering/test_release.py`: deterministic checks of the retained results and analytical identities.
- `presentation/build_dark_deck.js`: portable dark-deck builder; it writes the editable PPTX and timed manifest.
- `docs/final_dark_scientific_summary.md`: detailed scientific synthesis without draft correspondence.
- `paper/report.tex`: report source retained in the repository; the checked final PDF/DOCX are linked above.

```sh
python analysis/steering/make_dark_chart_assets.py
python analysis/steering/test_release.py
cd presentation && npm install && node build_dark_deck.js
```

Eight deterministic release checks pass locally. The deck and report were rendered page-by-page; the Google Slides and Google Docs conversions were also exported and visually checked. The repository's hosted Actions jobs currently fail before allocating any steps, so the release does not claim a hosted green CI run.

## Claim boundary

The calculations are analytical and numerical mechanism tests. They are not a fit to Harju's inferred profiles, an experimental validation, a novelty certification or an explicit topology-resolving chromosome simulation. The source basis is the supplied main paper posted 8 April 2025 and its supplement.
