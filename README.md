# AdvBiophysProject

Advanced biophysics project on the dynamic organization of a replicating bacterial chromosome, based on Harju et al. and its supplementary material.

## Current release

**[Research report, eight-minute presentation, figures and reproducible code — 24 October 2026](releases/2026-10-24/README.md)**

The release contains a 15-page synthesis, seven main slides (480 seconds, including 60 seconds on the source paper), eight backup slides, ten Okabe–Ito figures in PNG/PDF/SVG, speaker notes and a draft response to Raphaël. Binary artifacts and complete generated data are mirrored in the linked shared Drive bundle; their numerical, plotting, LaTeX and deck-building sources are versioned here.

## Scientific question

What can the structural response to a moving replication fork reveal about chromosome mechanics, molecular turnover and organization?

The project explores conservative NAP binding and torsional-load coupling, moving-fork scaling, occupancy-to-geometry mechanics, rate identifiability, inference robustness and local-to-global effects. The short talk selects the strongest supported results; it does not restrict the research programme. No direction is guaranteed to be the final story merely because it was implemented first.

Harju infers extension behind and compaction ahead of replication forks. The reported 50–100 kb interval ahead is an averaging window, not an independently fitted decay length. Our kinetic models predict occupancy and effective load; a calibrated map to the paper's mean segment-distance statistic remains an obligation.

## Repository map

- `analysis/nap_binding_checked/`: checked Part 6 source and audit runners.
- `analysis/coupled_front/`: conservative coupled pilot, controls and tests.
- `analysis/steering/`: executed direction explorations, speed sweep and refinement.
- `render_figures.py`: colour-blind-friendly release figures from saved results.
- `docs/`: research roadmap, model contract, exploration notes and reply to Raphaël.
- `paper/report.tex`: current research synthesis. Earlier manuscript sources are retained.
- `presentation/build_deck.js`: current editable presentation and speaker notes.
- `releases/2026-10-24/README.md`: artifact links, hashes, regeneration commands and evidence boundaries.

## Reproduce the original checked calculations

```sh
python -m venv .venv
source .venv/bin/activate
pip install -r analysis/nap_binding_checked/requirements.txt
python analysis/nap_binding_checked/run_part6_audit.py
python analysis/nap_binding_checked/check_newer_modules.py
```

See the release index for the new calculations and visual rebuild commands.

## Licensing and status

Code and computational workflows: Apache-2.0. Original documentation, manuscript and presentation material: CC BY 4.0. Third-party papers, data and assets are not relicensed; see `THIRD_PARTY_NOTICES.md`.

The completed examples are analytical and numerical mechanism tests, **not a quantitative biological fit or proof of a unique molecular mechanism**. Hosted GitHub Actions success is not claimed. The author's processed HDF5 remains needed for the first structural data comparison.
