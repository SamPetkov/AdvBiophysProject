# Reseeds of Gemini's Phase 13C 3D runs (our review, 27–28 Nov 2026)

Written and run by our review, not by Gemini. Results and interpretation: §7 of `docs/CARBON_REVIEW_PHASE13_20261127.md`.

- `runlist.tsv`: the 22 runs (21 reseeds + the seed-601 reproduction check). Gemini's settings; only `--seed` differs.
- `run_local_reseeds.sh`: runs the 21 reseeds with Gemini's own Windows binary (`phase12_.../track12c_fwd_3d_lef.exe`) into `runs_local/` (primary).
- `reseed_array.sbatch`: the same runs on Procida (Slurm job 69661, g++ 8.3 build) into `runs/`. That build does not reproduce Gemini's seed 601 (glibc vs UCRT `exp/log/sin/cos`), so it is used only as a cross-build check.
- `score_reseeds_20261127.py`: asserts the 210 stored 13C values, runs the seed-601 reproduction check (stop rule 0.001), then computes noise, resolved differences, rank frequencies, the claim re-tests and replica-level tests.
  - `python score_reseeds_20261127.py` → `results/reseed_scores_local_20261128.json` (primary).
  - `python score_reseeds_20261127.py --procida-crosscheck` → `results/reseed_scores_procida_crosscheck_20261128.json`.
  - `results/reseed_scores_20261127.json`: the first Procida scoring, which stopped at the failed reproduction check (kept as a record).
- `crossbuild_check_20261128.py` → `results/crossbuild_check_20261128.json`: Procida vs local reseeds, per regulariser × model × key.

The contact maps and replica tables (`runs_local/`, `runs/`) are not in the repository; they live in the local project folder. The scripts import Gemini's Phase 13 modules and read Gemini's stored runs, so they run only from inside the local project tree.
