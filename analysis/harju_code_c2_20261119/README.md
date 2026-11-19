# C2: the authors' inference on Hi-C simulated by their own model (no mechanics)

Results: [docs/HARJU_CODE_C2_RESULTS_20261119.md](../../docs/HARJU_CODE_C2_RESULTS_20261119.md).

**Outcome.** The protocol is validated on the real maps. The truth built from t = 0 energies collapses the replicated DNA, so C2 gives no answer yet; a new truth design is needed.

| File | Role |
|---|---|
| `c2_prepare.py` | Builds `c2_inputs/`: warm starts (t = 0 Hi-C energies with the published separation energy), stage files with microscopy separation targets, fork tables, `manifest.json` |
| `c2_build_target.py` | Averages a truth run's contact maps (rounds 30–59) into a synthetic target (Python 3.7, runs on Procida) |
| `procida_scripts/c2_submit.sh` | Builds and submits truth → target → inference jobs with Slurm dependencies, plus the real-map validation runs. Uses `analysis/harju_code_c1_20261118/c1_make.py` with `C1_SEP_LR=0.5` |
| `results/c2_readout.json`, `results/c2_readout_stdout.txt` | Readout by `analysis/harju_code_c1_20261118/c1_readout.py`, with `C1_RUNS`, `C1_MANIFEST`, `C1_WARM_FMT`, `C1_OUT` set to the C2 paths |

Run outputs (about 2 GB) are on Procida in `~/harju_c2/runs/`. `c2_inputs/` is regenerable with `c2_prepare.py`, so it is not tracked apart from its manifest.
