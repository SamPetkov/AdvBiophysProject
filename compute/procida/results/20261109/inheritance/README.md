# Confirmed source SMC inheritance control

Slurm 68155: four lineages × 26 generations, 73 s, four CPUs, 4 GB requested.
[Scientific report and reproduction commands](../../../../../docs/PROCIDA_INHERITANCE_RESULTS_20261109.md).

- `inheritance_results/`: 104 native NPZ files, per-lineage receipts, logs,
  pilot/cost gate and job/environment receipt. Full irregular timestamps and
  actual random inheritance selections are retained.
- `analysis/`: independent validation, frame/readout tables, distribution
  arrays, input hashes and PNG/SVG/PDF diagnostics.
- `submission.json`, `deployment_manifest.json`, `slurm_accounting.txt`,
  `logs/`: original source pins, Slurm request/status and raw output.
- `replay_submission.json`, `replay_deployment_manifest.json`,
  `replay_slurm_accounting.txt`, `replay_comparison.json`: final Linux/local
  saved-data comparison (68158). `replay_initial*`/`replay_paths*` and logs
  retain intermediate portability checks (68156/68157).
- `three_d_input_receipt.json`: verified lossless export of all four lineages
  at generations 1 and 21. HDF5 containers are regenerable ignored files;
  original NPZ values/dtypes and export code are retained. No 3D run launched.
- `closure_verification/`: clean-snapshot replay, 25 focused tests, eight
  regenerated 3D inputs, expected rejection of a corrupted copy and final
  Slurm job closure. See its README for the supported one-command verifier.

Mean initial circular head separation is 487.6 kb at generation 1 versus
433.5 kb at generations 21–26. Late variation remains substantial: no
equilibrium, Harju-distance, biological uncertainty or GapR claim follows.
