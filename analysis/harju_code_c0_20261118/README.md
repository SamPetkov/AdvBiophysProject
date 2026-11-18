# C0: the authors' 4D-MaxEnt inference code, 30-min reproduction

Results: [docs/HARJU_CODE_C0_RESULTS_20261118.md](../../docs/HARJU_CODE_C0_RESULTS_20261118.md).

| File | Role |
|---|---|
| `c0_make.py` | Configures a build of `ChromMaxEnt4D` HEAD `13183a8`. It makes two compile fixes, writes the run settings, and keeps every round's configuration. Each edit is asserted |
| `procida_scripts/` | Shell scripts used on Procida: `c0_bench.sh` (benchmark), `c0_launch.sh` (`sep`/`nosep`), `c0_long.sh` (`sep_long`) |
| `inputs/` | Stage files (with and without the separation constraint) and the `sim_params.txt` stub for the warm-start folder |
| `c0_compare.py` | Compares contacts and local extensions with the deposited 30-min model and the Hi-C target → `results/c0_compare.json` |

**Large inputs and outputs are not tracked:**
- Procida `~/harju_c0/`;
- local `.cache/harju_c0/runs/{sep,nosep,sep_long}` (contacts, configurations, logs, configured `main.cpp`);
- `.cache/harju_c0/deposited/` (deposited 30-min contacts, extracted from `.cache/data/4D-MaxEnt_results.tar.gz`);
- `.cache/harju_processed_inputs/` (the authors' processed Hi-C maps, extracted from their analysis repository).

**Rerun the comparison:**

```bash
python analysis/harju_code_c0_20261118/c0_compare.py
```

It needs the `.cache/` inputs above and `Reproduction/results/20261109/raw_ensembles/`.
