# Slide videos, 5 December 2026 (our work)

All videos are mp4 (H.264, yuv420p), 1440×810 at 24 fps, 21 s long. Colours follow the team's slides: teal and berry for the sister copies, grey for unreplicated DNA, orange for ori.

| File | What it shows | Numbers from |
|---|---|---|
| `V2_fork_spread_artefact.mp4` (+ `V2_poster.png`) | A single cell, then a population whose forks are spread (SD ≈ 220 kb). The copy number assumed by a one-fork model is compared with the population average. Last: the 40-kb contrasts that the authors' single-fork inference returns for Hi-C made with no fork mechanics | `docs/HARJU_CODE_C2_RESULTS_20261119.md`: 30 min, truth A, last window, mean of both arms; `docs/HARJU_CODE_C1_RESULTS_20261118.md` for the fork SD |
| `V1_supercoiling_domains.mp4` (+ `V1_poster.png`) | The teammates' model (Biophysics.pdf) with the corrected exponential remaining-domain distribution: a fork moving through 10-kb topological domains, with plectonemes in the domain ahead. Below it, the 40-kb profile for each fork position, its running average (which converges to the analytic mean) and the measured 45-min profile | `analysis/review_teammate_supercoiling_20261205/` (`check_model.py`, `results/teammate_model_audit.json`) |

**Caveats shown in each video's footer:**
- V2: the cells and copy-number curves are schematic; the bars come from single runs with 2–4 pp window noise.
- V1: the loops are schematic. σ\* = 0.0021 is the value that reproduces the teammates' −2.1 %; the PDF does not give ρ.

**Regenerate** from this folder with `python make_v2_fork_spread.py` and `python make_v1_supercoiling_domains.py`. They need matplotlib, scipy and ffmpeg on PATH. The V1 run prints the check `max |running mean − analytic|`: it was 0.21 pp over 288 fork positions.
