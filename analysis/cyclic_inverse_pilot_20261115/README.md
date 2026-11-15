# Completed cyclic pilot and inverse study — 15 November 2026

[Report and three figures](../../docs/CYCLIC_PILOT_AND_INVERSE_RESULTS_20261115.md) ·
[approved brief](../../docs/CYCLIC_PILOT_APPROVAL_20261115.md) ·
[crankshaft measure audit](../../docs/CRANKSHAFT_MEASURE_AUDIT_20261115.md) ·
[inverse derivation](../../docs/TORQUE_INVERSE_DERIVATION_20261115.md).

The pilot completed 16 chains, 1.6 million crankshaft and 200,000 cyclic
attempts. All physical execution/integrity gates pass. **No case/method group
passes all equilibrium diagnostics.** Descriptive local ESS gains do not remove
that limitation. The separate inverse audit finds 914 admissible tether roots,
checked with 1,828 forward calls; it is not a Harju torque inference.

## Evidence

- `results/source_freeze.json`: exact ten-file sampling dependency inventory,
  eight parent endpoints, sixteen seeds and the approved source/measure inputs.
- `results/chains/*.sqlite`: sixteen new native histories. Each has a genesis
  record and 100 transactional numeric chunks, continuation hashes, random
  states, counters, eight scalar fields, full quarter/half profiles and saved
  geometry. States are recorded in proposal time, including rejection holds.
- `results/workers/*.json`, `results/commands/`: terminal worker and bounded
  command receipts. The import failure before any proposals is retained.
- `results/validation_1.json`, `validation_attempts.jsonl`, `fixtures/`:
  eleven passing preparation checks, conservatively charged fixture attempts,
  restart database and intentional nonphysical timeout test.
- `results/analysis.json`: all 32 tracked-field and 576 pointwise profile
  diagnostics. `local_profiles.csv` withholds intervals for ineligible groups.
- `sampler_efficiency.csv`, `efficiency_ratios.csv`, `checkpoint_invariants.csv`:
  complete descriptive comparisons and 1,600 checkpoint checks.
- `inverse_roots.csv`, `inverse_families.csv`, `inverse_summary.json`,
  `inverse_evaluations.jsonl`: every inverse candidate/exclusion and call ledger.
- `results/figures/`: three PNG/PDF pairs with byte hashes in `figures.json`.
- `results/completion.json`: package/input hashes, caps/counts and scope. Source
  preparation was published at `569b363` before the fixed pilot ran.

Unprefixed CSV/JSON filenames in this list are also under `results/`.
The restart database is explicitly a validation fixture, not a seventeenth
physical pilot chain. `history/common_before_import_fix.py` preserves the
exact helper involved in the first failed import.

## Audit without repeating physical work

From the repository root, using the existing scientific environment:

```powershell
$env:PYTHONUTF8='1'
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
& '.cache/sampling_env_20261112/Scripts/python.exe' 'analysis/cyclic_inverse_pilot_20261115/bind_inputs.py'
& '.cache/sampling_env_20261112/Scripts/python.exe' 'analysis/cyclic_inverse_pilot_20261115/seal.py' --verify-only
```

The audit checks frozen code and stored bytes without new trajectories or
forward-model evaluations. It does not rerun every Metropolis decision.
Numerical environment: Python 3.12.13, NumPy 2.3.5, Numba 0.68.1, SciPy
1.17.0, Matplotlib 3.10.8, one numerical thread per worker.

## Fresh reproduction

Do not rerun into the published `results/` tree. For an authorized later replay,
use an isolated checkout at `fbf74c4` (which contains all parent studies but
predates this pilot). Copy the current study's `.py` files, excluding `results/`
and caches, into the same repository-relative study directory. Copy the two
approval/measure-audit Markdown files referenced by `run.py freeze` into its
`docs/` directory as well. The original approved brief is already at that ref.
Use an interpreter with the listed dependencies; the environment cache itself
is not tracked. This setup preserves all published output and gives a fresh
fixed output path without changing the sampling source.

Then, from that replay repository root:

```powershell
python analysis/cyclic_inverse_pilot_20261115/run.py validate --index 0
if ($LASTEXITCODE -ne 0) { throw 'Preparation failed; stop' }
python analysis/cyclic_inverse_pilot_20261115/run.py freeze
python analysis/cyclic_inverse_pilot_20261115/bind_inputs.py
foreach ($pilotBatch in 0..3) {
  python analysis/cyclic_inverse_pilot_20261115/run.py pilot --index $pilotBatch
  if ($LASTEXITCODE -ne 0) { throw 'Pilot failed; no automatic retry' }
}
python analysis/cyclic_inverse_pilot_20261115/run.py inverse
if ($LASTEXITCODE -ne 0) { throw 'Inverse failed; stop' }
python analysis/cyclic_inverse_pilot_20261115/run.py analyze
```

Keep the canonical 100-crankshaft RNG batches. `read()` validates hash/RNG
continuation; the analysis additionally regenerates proposal random streams
without executing proposals. Each worker records every 1,000 crankshafts
transactionally, including both RNG states, enabling exact committed-prefix
restart in the validated fixture. Actual pilot blocks have no automatic retry.
Budget/counter thresholds and all seeds are fixed in the approved brief.
Do not treat a rerun with a changed seed or source as the same experiment.
