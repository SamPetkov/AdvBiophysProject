# Executed direction explorations

These are illustrative analytical and numerical mechanism tests, not fits to Harju's profiles. The broad research programme remains in `docs/research_directions.md`; the release synthesizes the completed results rather than claiming every branch is finished.

Run `explore.py`, `sweep_coupled_speed.py`, and `refine_speed.py` to regenerate the full results. `legacy_coupled_model.py` is the unchanged coupled pilot (Git blob `864cab210248bb6fc2f7a66ddfbb2d02fc9ccb8b`). The core speed and mechanical tables are committed; complete generated tables and checks are also in the Drive release bundle linked from `releases/2026-10-24/README.md`.

`explore.py` checks speed scaling, finite-pool feedback, mean end-to-end distances of 16,000 paired persistent chains, a three-state contact example, two-clock invariance, signed-load geometry and a Gaussian-chain counterexample. The Gaussian-chain separation is the difference of conditional means, not the mean norm of a stochastic inter-sister distance.

The free-chain persistence range is externally motivated. The 10% shortening is hypothetical; confinement, bridging, excluded volume and torsion are absent. Error bars are Monte Carlo sampling uncertainty only.

Use the root `render_figures.py` for the Okabe–Ito release figures. It requires the steering results and `analysis/coupled_front/results/controls.csv` and `profiles.csv`; regenerate the latter with `run_experiments.py` or use the saved tables in the complete release ZIP. Plotting does not change the numerical inputs.
