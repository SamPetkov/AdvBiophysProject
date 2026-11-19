# C1: the authors' 4D-MaxEnt inference with the measured fork spread

Results: [docs/HARJU_CODE_C1_RESULTS_20261118.md](../../docs/HARJU_CODE_C1_RESULTS_20261118.md).

| File | Role |
|---|---|
| `c1_prepare.py` | Builds `c1_inputs/`: warm-start energies (the inputs of each published ensemble), stage files, the authors' processed Hi-C targets, per-thread fork tables (`spread`, `spreadc` centred on their fork), `manifest.json` |
| `c1_make.py` | Configures a build of `ChromMaxEnt4D` HEAD `13183a8`: compile fixes, per-thread fork indexing, the authors' `read_fork_distribution()` call, learning settings, optional continuation from a previous run, and optional ori-separation learning (`C1_SEP_LR`, averaged over replicated threads). Every edit is asserted |
| `procida_scripts/` | `c1_submit.sh` (round 1), `c1_submit_round2.sh` (`spreadc_30`, `theirs_45`, two continuations) and `c1_submit_round3.sh` ("settle": ori-separation learning, read-gain mixtures). Slurm partition `Short`, one node and 30 threads per run |
| `c1_readout.py` | Convergence (Hi-C fit per round against the run's own target, energy changes, ori separation) and fork-registered local-extension bands per thread, over the last two 20-round windows → `results/c1_readout.json`. Paths can be overridden for C2 with `C1_RUNS`, `C1_MANIFEST`, `C1_WARM_FMT`, `C1_OUT` |
| `results/c1_readout_stdout.txt` | Readout log |

**Run on Procida.** The bulky outputs (about 3 GB of configurations, contacts and energies) are in `~/harju_c1/runs/`.

The readout runs there from a bundle that mirrors the repository layout. Its `harju_stats.py` holds `reorient`/`calculate`, copied verbatim from `Reproduction/recompute_ensembles.py`, because Procida has Python 3.7.

`c1_inputs/` can be regenerated with `c1_prepare.py`. It needs the `.cache/` inputs and the C0 deposited-run extraction (`.cache/harju_c0/deposited/`).
