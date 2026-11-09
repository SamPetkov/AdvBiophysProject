# Bounded Procida execution

To verify the completed inheritance study without submitting any simulation:

```bash
python compute/procida/verify_inheritance.py --output .cache/verify_inheritance_new
```

With the pinned NumPy/h5py environment this runs 25 focused tests, replays all
native observations and scientific outputs, and regenerates the eight 3D
inputs. Choose a new output path. Test logs and a final pass/fail receipt are
written there; no cluster or GPU is needed.

The user explicitly authorized trying this project on Procida. Its existing
SSH alias uses the configured bastion; keys and credentials are never copied
into the repository. Noninteractive logins on this account have a PATH
containing only the user's local bin. Each job exports its own standard PATH;
no shell-profile or system configuration was changed.

## Completed run

[Slurm job 68149](results/20261109/existing_checks/submission.json) requested
one CPU, 2 GB and a ten-minute cap, and completed on node03 in 50 seconds.
Four short 96-vertex controls and all 14 geometry/energy tests passed.
[Remote/local comparison](results/20261109/existing_checks/local_comparison.json)
finds maximum deterministic error `1.08e-13`, equal accepted-move counts and
final-writhe differences below `1.4e-14`. This does not establish equilibrium
or validate a GapR chromosome mechanism. No GPU resource was advertised for
the inspected node; no GPU or full-production speedup is claimed.

The source package was pinned to `cb59121`. The environment was Python
3.12.13 and NumPy 1.26.4, with single-thread BLAS. Input file hashes were
verified in the job before execution. Logs, traces, saved configurations,
deployment manifest and resource request are retained under the result link.
The user's other Slurm jobs were left alone.

## Reproduce the package and job

From this repository:

```bash
python compute/procida/pack_existing.py --revision cb59121 --output .cache/procida_replay.tar.gz
```

Transfer that package to a **new** project directory accessible on Procida.
Inside that directory on Procida:

```bash
export PATH=/home/petkov/.local/bin:/usr/local/bin:/usr/bin:/bin
tar -xzf procida_replay.tar.gz
uv venv --python /home/petkov/.local/bin/python3.12 .venv
uv pip install --python .venv/bin/python numpy==1.26.4
mkdir -p logs
sbatch --parsable compute/procida/existing_checks.sbatch
```

The worker verifies exact per-file bytes and records the job ID, node,
platform, packages, commands and timing. `remote_results/receipt.json` marks
completion only after both commands pass and all requested pilots finish.
The package helper fixes archive timestamps; the original one-off submission
used a timestamped gzip envelope, so compare per-file manifest hashes rather
than expecting the original compressed archive hash to match a repack.

## Scientific work queue

[Hypothesis/data assessment](../../docs/HYPOTHESES_AND_PROCIDA_20261109.md) ·
[Confirmed source warm-up experiment](../../docs/PROCIDA_HYPOTHESES_BRIEF_20261109.md).

The inheritance comparison completed in **job 68155, 73 s**: 104 generations,
full native arrays, exact saved selections and source parameters.
[Results and reproducible analysis](../../docs/PROCIDA_INHERITANCE_RESULTS_20261109.md).
Initial mean head separation is 487.6 kb at generation 1 versus 433.5 kb at
generations 21–26; late variation remains substantial. This does not prove
equilibration or fit Harju's distances. Final replay on Procida (68158)
matches local scientific tables and distribution arrays exactly. Eight
lossless 3D inputs are prepared; no new 3D trajectory was launched.

To generate new stochastic paths, choose a new archive path:

```bash
python compute/procida/pack_inheritance.py --revision 2600621 --output .cache/procida_inheritance_new.tar.gz
```

Transfer/extract into a new Procida directory, as above. Then:

```bash
export PATH=/home/petkov/.local/bin:/usr/local/bin:/usr/bin:/bin
uv venv --python /home/petkov/.local/bin/python3.12 .venv
uv pip install --python .venv/bin/python numpy==1.26.4 Cython==3.0.12 h5py==3.12.1 setuptools==84.2.1
mkdir -p logs
sbatch --parsable compute/procida/inheritance.sbatch
```

The kernel auto-seeds NumPy, so new trajectories will differ. Exact
downstream replay uses retained arrays and `analyze_inheritance.py` instead.
No 200-trajectory polymer campaign, paid compute or new calibrated GapR
constitutive law was launched by this execution check.
