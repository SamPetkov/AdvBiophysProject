# Bounded Procida execution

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
[Proposed source warm-up experiment](../../docs/PROCIDA_HYPOTHESES_BRIEF_20261109.md).

The new four-lineage inheritance comparison is pending the brief checkpoint.
No 200-trajectory polymer campaign, paid compute or new calibrated GapR
constitutive law was launched by this execution check.
