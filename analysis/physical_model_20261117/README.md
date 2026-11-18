# Physical model of the fork pattern: population layer and inference stand-in

Implements [the approved specification](../../docs/PHYSICAL_MODEL_SPEC_20261117.md). It stopped at
validation 2, as the spec requires: see the
[stop note](../../docs/PHYSICAL_MODEL_STOP_V2_20261117.md).

## Files

| File | Role | Run? |
|---|---|---|
| `gnet.py` | Gaussian network geometry (theta graph), contact function, single-cell contact map | yes (tests) |
| `hic.py` | Raw maps, the authors' SI §2.1 normalisation, bands, the authors' deposited extension values | yes |
| `surrogate.py` | Layer C: one-fork Gaussian stand-in for 4D-MaxEnt, fit and extension readout | yes |
| `population.py` | Layer B: exact population over initiation times, mixture with gain a | unit tests only |
| `physics.py` | Layer A: candidates N1, P1, P1G, P2, P3, SUM | smoke test only |
| `run_validation.py` | Contact radius r_c, V1, V2 → `results/validation.json` | yes, 23 min |
| `diag_v1.py` | V1 split: raw vs normalised maps → `results/diag_v1.json` | yes |
| `plot_validation.py` | `results/validation_V2.png` | yes |
| `run_T1.py` | T1 and variants | **not run** (stopped at V2) |
| `run_candidates.py` | Candidate calibration, held-out scoring | **not run** |
| `run_contact_T1.py`, `analyze_contact_T1.py` | Option A: contact-space zero-mechanics test → `results/contact_T1*.json` | yes, 4 min |
| `calib_kernel.py` | Option B: contact–distance response of the authors' ensembles → `results/kernel_calibration.json` | yes |
| `run_validation_B.py` | Option B: stand-in with that response, V1-B and V2-B → `results/validation_B.json` | yes, fails V2-B |
| `plot_AB.py` | `results/options_AB.png` | yes |
| `test_model.py` | 11 unit tests | 11/11 pass |

Results of options A and B: [docs/PHYSICAL_MODEL_RESULTS_AB_20261117.md](../../docs/PHYSICAL_MODEL_RESULTS_AB_20261117.md).

## Run

From this folder:

```bash
python -m unittest -v test_model
python run_validation.py
python diag_v1.py
python plot_validation.py
```

The geometry module sets `OPENBLAS_NUM_THREADS=1`. Multi-threaded OpenBLAS
inverted these 600–800-node matrices about 40 times slower on this machine.
