# Conditional structural benchmark

This module tests two frame choices and four **fixed** kinetic pilots against retained Harju mean-distance profiles. It preserves the 40-kb endpoint scale, matches initial baselines and fits only one nonnegative observation gain per pilot at 45 min. The 60-min local data do not fit that gain. The target distant mean is nevertheless used, so this is not a fully prospective prediction.

```bash
python -m pip install -r analysis/structural_benchmark/requirements.txt
python -W error::RuntimeWarning -m unittest discover -s analysis/structural_benchmark -p 'test*.py' -v
python analysis/structural_benchmark/run.py
python analysis/structural_benchmark/make_figures.py
```

A quick run uses `run.py --quick`; the default runs all 12 separate spatial/time checks. The compact executed results are in `results/key_results.json`. The runner generates all 96 frame comparisons, baseline-corrected and deliberately unmatched-baseline fits, predicted profiles and the full numerical ledger. The matching Drive release retains the complete executed tables and figures; large generated CSVs are not duplicated in this repository update.

`benchmark.py` contains a hash-guarded extractor for the derived same-genome templates. To regenerate them, provide the exact retained 405-locus CSV:

```bash
python analysis/structural_benchmark/run.py --source-csv /path/to/relative_extension.csv
```

The full source CSV is not required for normal runs: committed same-locus templates plus the existing `analysis/chromosome_profile_audit/inputs/fork_profiles.csv` supply every compared point. Extraction does not execute the original notebook. See `PROVENANCE.json` and `docs/structural_benchmark_20261031.md` for scope and equations.

Generated `results/kinetic_readout.csv` retains the intentionally unmatched-baseline negative control. Do not present its better-looking error as a valid relative-change prediction. `frame_comparison.csv` retains raw and target-background-adjusted comparisons, every time pair and all declared bands. RMSEs are descriptive and not biological confidence intervals.

The finite-pool equations are reused without changes. This module adds a hypothetical linear compressive readout, not calibrated three-dimensional chromosome mechanics. A conditional result favouring recognition-only does not rule out topoisomerase feedback in vivo.
