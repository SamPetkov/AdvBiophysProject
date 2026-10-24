# Completed exploratory release — 24 October 2026

**A replication fork as a moving probe of chromosome mechanics**  
Samuil Vladimirov Petkov · M2 ICFP · ENS–PSL

The current analysis and presentation package is complete. A quantitative biological fit is **not** claimed. The source basis is the supplied main paper dated 8 April 2025 and supplement; later-version reconciliation is not claimed.

## Open the materials

- [15-page research report](https://drive.google.com/file/d/1r8x3-H7FLLw7tGto06-pkF1cuKCuybWe/view)
- [15-slide PDF](https://drive.google.com/file/d/10HkpE7__qZWWGI33Dq-Et6eEUT2mWwn7/view)
- [Editable PowerPoint on Drive](https://docs.google.com/presentation/d/1xeFQoz2-HrFcdXvxM-lq8TylVg10cUEf/edit?rtpof=true)
- [Complete release: code, sources, data, checks, figures and compiled documents](https://drive.google.com/file/d/1wvsutdPqIpVrwBF7gntjmHCvigsYe3Jw/view)
- [Figure-only pack: PNG, vector PDF and SVG](https://drive.google.com/file/d/1GgK9NJ2TQzCsU7oG859X705RQYhj7cDV/view)
- [Shared project note](https://docs.google.com/document/d/1IOxcSjnFjMlq98LliJigX5lfiW0_ejc9qce4acAXdFk/edit)

Seven main slides total 480 seconds, including 60 seconds on Harju. Eight backup slides cover the source audit, conservation, feedback, signed topology, segregation, inference and evidence limits. Speaker notes are embedded in the PPTX and supplied as Markdown in the release ZIP. The Drive presentation is a PPTX, not a claimed native Google Slides conversion.

## Reproducible sources in this repository

- `analysis/steering/`: executed direction explorations and core numerical tables.
- `analysis/coupled_front/`: retained conservative model and tests.
- `render_figures.py`: canonical Okabe–Ito renderer; does not alter input data.
- `paper/report.tex`: complete source of the new research report; old paper files are retained.
- `presentation/build_deck.js`: complete editable-deck builder and speaker script.
- `presentation/extract_source_figure.py`: extract the credited Fig. 4A crop from the supplied source PDF. The crop is also included in the complete release ZIP.
- `docs/reply_to_raphael_20261024.md`: draft response, not sent.

Large generated tables, binary figures and compiled documents are in the complete Drive bundle, not duplicated as binary Git objects. The report/deck builders and numerical sources match that bundle. Use the bundle for immediate viewing; use the commands below to regenerate from a repository checkout.

## Regenerate from a clean checkout

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s analysis/coupled_front -p 'test_model.py' -v
python analysis/steering/explore.py
python analysis/steering/sweep_coupled_speed.py
python analysis/steering/refine_speed.py
python analysis/coupled_front/run_experiments.py
python render_figures.py
cd paper
pdflatex -interaction=nonstopmode -halt-on-error report.tex
pdflatex -interaction=nonstopmode -halt-on-error report.tex
cd ..
```

The pilot runner regenerates `controls.csv` and `profiles.csv`, which the renderer requires. Its old figures retain their original styling; the root renderer creates the release figures. To rebuild the deck, copy the credited source crop from the release ZIP or run `python presentation/extract_source_figure.py /path/to/exam_paper.pdf`, then `cd presentation && npm install && node build_deck.js`.

## What was checked

Six coupled-model unit tests passed. The analytical/two-clock/inference checks, 16,000 paired-chain calculation, six speed cases and three refined speed cases were rerun. Retained numerical outputs matched pre-style hashes. The 32-case pilot scan is retained from the earlier executed pilot, not newly rerun in this styling pass. All 15 report pages and 15 slides were rendered and inspected. Hosted CI success is not claimed.

Colours are Okabe–Ito with redundant line styles, markers and explicit labels. Monte Carlo bars represent sampling uncertainty, not biological or parameter uncertainty. The source-paper crop remains unchanged in colour and retains its CC BY 4.0 credit.

## Remaining scientific boundary

The reduced-model exploration is complete at its declared scope. Fitting Harju's inferred profiles, experimental calibration, sampled-ensemble bounds, genomic association analysis and explicit chromosome topology dynamics remain separate unfinished investigations. The first useful structural input is `Stats/MaxEnt/Full_MaxEnt_correct_oridist_fast.h5`; it was not acquired or replaced by synthetic measurements here.

## SHA-256 of delivered artifacts

```
6f543579c1a357f04f7a23dbf29d0746b987b96e17784c827cbcd2c6656ddbb4  Harju_Research_Release_2026-10-24.zip
2246b6f76c53a86c139ed4875adae8c1ba57ca52ea575bca87a284811d959eaa  Harju_Figures_OkabeIto_2026-10-24.zip
8ddc0e237521ad1216203bd2d02f1c3949fa7086513f02b97a181c565388b910  Harju_Research_Report.pdf
0bedfba34226cd8017653a83884931caaf155463e0d5b8a4b676fbebecd84b3f  Harju_8min_Presentation.pdf
d755ea48a7e2e1417c138a9b687f14d75b77555e2e2c4cd3eda38fbc8629d49c  Harju_8min_Presentation.pptx
```

The complete ZIP contains an internal per-file SHA256SUMS manifest. Code remains Apache-2.0; original documentation/slides remain CC BY 4.0; third-party material retains its own licence.
