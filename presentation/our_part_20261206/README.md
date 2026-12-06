# Our part of the team deck, 6 December 2026 (our work)

- `Our_part_slides_12-14_v2_20261206.pptx` / `.pdf`: three main slides (mechanisms tested, one-fork artefact, real-map result) and four supplementary slides. Built by `build_our_part_v2.py` (uses the helpers in `build_our_part.py`); every number is read from `analysis/review_teammate_supercoiling_20261205/tm4/results/tm4_compare.json` and `tm4b/results/tm4b_compare.json`.
- `Our_part_slides_12-14_20261206.pptx` / `.pdf`: the earlier order (artefact, real maps, positive control).
- `V5_fork_spread_result.mp4` (+ `V5_poster.png`, key frames): 24 s video for the one-fork artefact slide, 1440×810, 24 fps, H.264. Built by `make_v5_fork_spread_result.py` (needs ffmpeg on PATH). Fork positions are the 30 forks of the 30-min spread-aware runs; bars are read from the same two JSON files; the cells are schematic.
- The teammates' deck is not stored here. The slides are imported into a copy of it by hand.
- `V6_cells_3d.mp4` (+ `V6_poster.png`, key frames): 22 s 3D video. Every polymer is a real configuration from our run `infS_REAL_30__s1` (the authors' inference on the real 30-min map, one fork per thread); the 60 configuration files are in `configs_REAL_30_s1/`. Built by `make_v6_cells_3d.py` (needs pyvista, Pillow, ffmpeg). Lattice paths are smoothed for display only.
