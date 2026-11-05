# Explicit DNA-loop/count control

A local Gaussian-polymer crosslink comparator for the collective-amplitude audit. **Not a GapR binding law, plectoneme model, topology-resolved simulation, or biological fit.**

[Scientific derivation](../../docs/explicit_loop_readout_20261105.md) · [Complete inputs, results, logs and figures on Drive](https://drive.google.com/file/d/11x5XTAFI6R79RrRcCwXbZW-Pik_eAzG8/view)

For fixed contact intervals, `model.py` calculates mean Euclidean end-to-end distance from the Gaussian covariance. It handles overlapping/nested/duplicate contacts. `run.py` averages this norm over declared integer-count and loop-position distributions, uses retained kinetic counts, and compares the same 40-kb near-minus-far statistic as the earlier benchmark.

```sh
python -m pip install -r analysis/explicit_loop_readout/requirements.txt
python -W error::RuntimeWarning -m unittest discover -s analysis/explicit_loop_readout -p 'test*.py' -v
```

The 26 mathematical tests need no data. The full run uses the input bundled in the new Drive ZIP (`repository/analysis/explicit_loop_readout/inputs/profiles.csv`), or the identical CSV restored by the existing helper:

```sh
python analysis/collective_capture/prepare_inputs.py /path/to/Harju_Research_Priorities_2026-11-05.zip
OPENBLAS_NUM_THREADS=1 python analysis/explicit_loop_readout/run.py
python analysis/explicit_loop_readout/make_figures.py
```

Alternatively run `run.py --input /path/to/profiles.csv`. The input SHA256 must be `1fe00738694856b186a2adccd019f49994c25e92620c5331b42e8667b8c64616`. The runner checks its own inputs directory, then the sibling prepared collective-capture input. No network access or notebook execution occurs.

The release retains all 224 comparisons and 14 count-conditioned tables. Each setting has 16 independent seed batches of 1,024 loop placements per count (0–28). Missing count-tail mass is bounded, not renormalized. Sampling errors concern assumed contact positions, not source/biological uncertainty. Four result CSVs reproduced byte-for-byte in a repeated run.

The 6.7741-kb numerical scale was fitted in the earlier effective-medium model; here it is tested as a literal loop span without refitting. Default compliance 0.05 kb, uniform wholly internal loops and Poisson counts are assumptions. The 500-trial binomial sensitivity is not a joint whole-cell counting law. Gaussian-network mathematics is prior work: Solf & Vilgis, arXiv:cond-mat/9608001.

26 new plus 24 retained tests passed (50 scoped); the 26 standalone tests also pass in a clean directory. No full-repository or hosted CI success is claimed. Existing kinetics and earlier models are unchanged.
