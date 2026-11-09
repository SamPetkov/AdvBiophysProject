# Procida SMC inheritance control — 9 November 2026

The confirmed four-lineage, 26-generation source experiment completed. Mean
initial circular head separation is **487.6 kb in generation 1 versus
433.5 kb in generations 21–26**, averaging equally within each lineage and
then across the four lineages. Each lineage has a positive first-minus-late
difference, ranging from 7.7 to 77.9 kb. This supports retaining the authors'
warm-up protocol for a source-comparable baseline. It does **not** establish
equilibration, a chromosome-distance change, or a GapR mechanism. Head
separation is not Harju's mean Euclidean distance.

[Approved brief](PROCIDA_HYPOTHESES_BRIEF_20261109.md) ·
[Raw observations and receipts](../compute/procida/results/20261109/inheritance/) ·
[Numerical summary](../compute/procida/results/20261109/inheritance/analysis/summary.json).

![Four-lineage diagnostics](../compute/procida/results/20261109/inheritance/analysis/inheritance_diagnostics.png)

## Model, protocol and cost

The unchanged Cython kernel and exact `pick_initial_sites` function come from
[author commit dc4a0d0](https://github.com/PLSysGitHub/loop-extrusion_with_replication/tree/dc4a0d00986ea15470a25f90b1d5ffd99da72902).
All ten vendored Git blobs were authenticated. Only the selection function's
AST was compiled with the NumPy namespace; unrelated module-level driver code
was not executed. Python versions include different empty AST fields, so
cross-platform identity uses exact wrapper bytes and original Git blobs.

Four fresh processes each ran 26 successive generations. Native parameters:
4050 kb, 1620 sites (2.5 kb/site), 40 initial SMCs and 80 reusable slots,
18 kb/min leg speed, 1200-kb processivity parameter, origin loading fraction
0.5, 100-fold enhanced terminus unloading, nominal replication time 85 min.
Initial burn-in is 340 min with gradual activation. Later generations inherit
the exact selected sites and use 1-min burn-in/default zero activation times.
All rates, inputs and burn-in values were independently checked against each
generation's saved parameter receipt.

Slurm job **68155**, node03, requested four CPUs, 4 GB and ten minutes.
It completed with exit `0:0` in **73 s**, including compilation. Worker elapsed
was 71.79 s; compilation took 14.03 s. The first generation took 3.45 s and
was included in the experiment; its conservative 26-times-cost gate was
89.72 s per lineage. The sum of simulation wall times across workers is
204.14 s, not a measured CPU-time statistic. Slurm supplied no usable peak
memory/CPU accounting; requests are not reported as measurements.

Environment: Python 3.12.13, NumPy 1.26.4, Cython 3.0.12, h5py 3.12.1,
setuptools 84.2.1, Linux, single-thread BLAS. Simulation package commit:
`2600621`; final analysis: `e2780e9`. Upstream compiler warnings about the
deprecated NumPy API and a potentially uninitialized `status` are retained
in stderr. No runtime assertion/validation failure occurred; this control
does not establish general correctness of the upstream kernel.

NumPy is automatically reseeded at import and snapshots. There is no fixed
seed or promised bitwise stochastic regeneration. The C-random helper is
unused. Native observations and random inheritance selections are retained
for deterministic downstream replay. Columns are reusable slots, not
authenticated molecular binding-episode identities.

## Validation and reproducibility

- **104 native NPZ files, 832 arrays**, with recorded shapes, dtypes and
  array-byte SHA256s verified. Compressed files total 21,530,931 bytes. Each
  retains all 4800 native snapshots, forks, irregular timestamps, inherited
  inputs and next selections.
- **100 inheritance links** match in values and dtype. All **104 selections**
  satisfy majority-copy selection, projection, subset and padding rules.
  Rates and parameter encodings match all 104 records.
- No invalid heads, unpaired bound masks or cross-copy pairs. First saved
  frames all have 40 bound pairs; full trajectories span 39–79 bound pairs.
- First recorded times are 0.01669–0.02803 min (about 1.00–1.68 s). Query
  zero uses the source first-frame fallback. In inherited generations this
  follows 1-min burn-in; [raw inherited inputs have a separate readout](../compute/procida/results/20261109/inheritance/analysis/inherited_inputs.csv).
- Event-triggered sampling turns the requested 80-min recording into
  89.213–89.937-min endpoints. All 104 have coincident forks at their endpoint;
  **none** has completed replication at the strict-predecessor query for
  80 min. This does not turn the earlier nominal 80-min 3D schedule into a
  completed-replication claim.

Four instrumentation tests passed before simulation. All six final boundary,
source-fidelity and readout tests passed locally and during the replays.
Jobs 68156/68157 exposed and corrected platform-dependent receipt paths and
default integer widths in derived query-time arrays. Final job **68158**
completed in 5 s on one CPU (1 GB requested, two-minute cap).

[Final comparison](../compute/procida/results/20261109/inheritance/replay_comparison.json):
local/Procida CSV and JSON outputs are byte-identical. All distribution values,
dtypes and raw array bytes match. NPZ containers differ in ZIP platform
metadata (Windows creator 0, Linux creator 3); all five uncompressed NPY
members are byte-identical. This is saved-data replay, not regeneration of
the random stream. Intermediate replay pins, requests and logs are retained.

## Descriptive results and limits

Head separation is
`2.5 kb * min(abs(left%1620-right%1620),1620-abs(left%1620-right%1620))`:
the source loop-size proxy, not a verified loop interior. Both heads enter
the projected profile. Separation bins are 50 kb through 2000 kb, followed
by a 25-kb final bin to 2025 kb. Head-position bins are 10 kb; the plotted
cumulative profile has no smoothing. Normalize each generation before
averaging within lineage; serial generations are not independent lineages.

| Initial-frame readout, four-lineage mean | Generation 1 | Generation 11 | Generations 21–26 |
|---|---:|---:|---:|
| Mean circular head separation (kb) | 487.61 | 439.92 | 433.55 |
| Heads within 100 kb of origin (%) | 13.75 | 18.44 | 18.59 |
| Pairs with separation <100 kb (%) | 23.75 | 19.38 | 17.92 |
| Bound pairs | 40 | 40 | 40 |

| Lineage | Generation 1 mean (kb) | Generations 21–26 mean (kb) | Difference (kb) |
|---|---:|---:|---:|
| 1 | 532.69 | 454.80 | +77.89 |
| 2 | 420.44 | 412.72 | +7.72 |
| 3 | 512.81 | 447.51 | +65.30 |
| 4 | 484.50 | 419.17 | +65.33 |

The 54.06-kb mean difference is 12.5% of the late mean. Origin-head fraction
increases by 4.84 percentage points on average and increases in each lineage.
These are four simulated paths: no biological confidence interval,
significance or causal attribution is claimed. The short-separation fraction
does not shift consistently in all lineages, so this is not a uniform shift
of the distributions.

Late-generation separation standard deviations within lineages are
50.1–57.8 kb (six serial generations). Generations 21–23 minus 24–26 range
from −47.79 to +7.94 kb; generation 11 minus the late mean ranges from
−99.57 to +102.34 kb. Residual variation prevents an equilibration claim.
Fine-bin total-variation distances also include finite-head sampling noise.

## Consequence for the 3D stage

The earlier single 3D run used first-generation input. It remains a source
execution demonstration and cannot silently substitute for the authors'
post-warm-up production ensemble. Use the published inheritance protocol
for future baselines; do not fit GapR to this initial-condition offset.

Eight lossless native HDF5 inputs are prepared: **all four lineages at
generations 1 and 21**, chosen by protocol rather than outcome. Every dataset
passes dtype/value round-trip and original array hashes.
[Input manifest](../compute/procida/results/20261109/inheritance/three_d_input_receipt.json).
They support future 3D control groups; they do not provide common random
numbers or independence between generations of the same lineage. No new 3D
trajectory was launched. The linking-conserving closed-domain model still
fails its existing equilibrium diagnostics. Calibrated GapR mechanics and
mapping to Harju's mean Euclidean observable remain unresolved. A new long
3D/GapR campaign needs its own compute and validation checkpoint.

## Reproduce

**Final interruption-recovery audit:** a clean Git snapshot passed all
25 focused tests, the complete saved-data replay and all eight 3D exports.
A single-byte corruption in an isolated copy was rejected as expected, and
the copy was restored. All four Slurm jobs are confirmed complete.
[Pinned snapshot, logs and negative-control evidence](../compute/procida/results/20261109/inheritance/closure_verification/README.md).

One command runs all 25 focused geometry/provenance/inheritance tests,
replays the retained analysis exactly and regenerates all eight native 3D
inputs with original array hashes. It needs NumPy 1.26.4 and h5py 3.12.1:

```bash
python compute/procida/verify_inheritance.py --output .cache/verify_inheritance_new
```

The output contains a verification receipt and test logs; no SSH, GPU or new
stochastic simulation is used. This verification is also included in the
source-baseline GitHub Actions job. Hosted CI status is separate from the
local and Procida checks recorded above.

Use new output paths; scripts refuse overwrite:

```bash
python -m unittest discover -s compute/procida -p test_inheritance.py -v
python compute/procida/analyze_inheritance.py --source compute/procida/results/20261109/inheritance/inheritance_results --output .cache/inheritance_reanalysis
python compute/procida/plot_inheritance.py --analysis .cache/inheritance_reanalysis
python compute/procida/prepare_inheritance_3d_inputs.py --source compute/procida/results/20261109/inheritance/inheritance_results --output .cache/inheritance_3d_new --receipt .cache/inheritance_3d_new_receipt.json
```

Generating new stochastic lineages needs a compiler and the pinned cluster
environment. Package `2600621` using `pack_inheritance.py`, transfer/extract
into a new Procida directory and submit `inheritance.sbatch`; commands are in
the [compute README](../compute/procida/README.md). Downstream replay of the
retained data needs no cluster and does not regenerate random paths.
