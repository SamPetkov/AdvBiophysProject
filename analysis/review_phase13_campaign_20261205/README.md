# Phase 13 hypothesis campaign, Tiers A + B (our review, 5 Dec 2026)

Written and run by our review, not by Gemini.

- **Brief and rules:** `BRIEF.md`, approved by the user on 5 Dec 2026 (Tiers A + B).
  - §8 holds the operational decision rules. It was written before any campaign run was scored.
- **Results:** `results/campaign_scores_20261205.json` and `results/figures/`.

## Files

- **`make_tierB_barriers.py`:** writes the four Tier B barrier files with Gemini's generator (`phase13_engine.build_phase13_barrier_fields`), used unchanged.
  - Before writing, it checks that its writer reproduces Gemini's `B_hk.txt` and `B_hk_p2p0.txt` byte for byte.
  - Copies of the files are in `inputs/`.
  - It also writes `results/barrier_bin38_share.json`.
- **`runlist_campaign.tsv`:** the 117 runs:
  - row 1 is the seed-601 reproduction check;
  - 84 Tier A runs: 12 seeds × 7 existing run types;
  - 32 Tier B runs: p = 1.5, 2.5, 3 and `B_hk^2` without bin 38, 8 seeds each.
  - Gemini's settings throughout; only `--seed` and, for Tier B, the barrier file differ.
- **`run_campaign.sh`:** runs the list with Gemini's own Windows binary.
  - Output goes outside OneDrive, to `C:\Users\petko\sim_runs\phase13_campaign_20261205\` (about 6.6 MB per run).
  - It stops before any new seed if seed 601 is not byte-identical to Gemini's run.
  - It is resumable.
- **`score_campaign_20261205.py`:** scores every run with the same code as `../review_phase13_reseeds_20261127/score_reseeds_20261127.py` and applies the §8 rules to H1–H6. It asserts:
  - the 210 stored 13C values;
  - the 28 Nov reseed scores;
  - the seed-601 identity.
  - `--partial` scores only the complete rounds into a file marked `PARTIAL_DO_NOT_USE`, as a code test.
- **`plot_campaign_20261205.py`:** one figure per hypothesis.

## Not in the repository

The contact maps and replica tables are not in the repository; they stay in the run folder. The scripts import Gemini's Phase 13 modules and read Gemini's stored runs and the 28 Nov reseeds, so they run only from inside the local project tree.
