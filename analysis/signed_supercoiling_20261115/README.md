# Signed-supercoiling mathematical and deterministic study

Completed 15 November 2026 under the
[approved brief](../../docs/NUMERICAL_MATH_APPROVAL_20261115.md).
Read the [results and limitations](../../docs/NUMERICAL_MATH_RESULTS_20261115.md)
and [derivations](../../docs/SIGNED_SUPERCOILING_DERIVATIONS_20261115.md).
No new Monte Carlo trajectory or integration of a sampler was performed.

## Retained evidence

- `results/curves.csv`: all 20,232 primary equilibrium grid points.
- `curve_parameters.csv`, `cancellation_scenarios.csv`: all 72 cases and 288
  initial-condition sensitivity comparisons.
- `thermodynamic_checks.json`: 6,440 final passing checks. `_initial` files
  retain the initial boundary-test failure, explained in the report.
- `forward_cache.jsonl`, `objective_cache.jsonl`, `evaluation_budget.jsonl`:
  cached calls/objectives and the 22,812-evaluation ledger, including correction.
- `archived_geometries_00..07.csv`: 128 preselected checkpoints, four per chain.
- `cyclic_orbits_00..07.csv`: 9,216 deterministic registrations and weights.
- `finite_orbit_fixture.json`, `scale_mappings.csv`: exact finite-state audit
  and the separate physical-unit mappings.
- `figures/`: three PNG/PDF figure pairs; numerical source tables are retained.
- `commands/`: per-command wall caps, logs, source hashes and exit status.
- `verification.json`: final source/artifact snapshot, versions, counts and
  original native-database hash verification. The verification's own active
  command log/receipt is outside that snapshot and retained separately.
- `completion.json`: final package hashes, including all completed command
  receipts and the project report/continuation records; excludes itself.
- `history/`: exact executed sources for the failed initial validator and
  superseded layout/wrapper versions, authenticated against command receipts.

All paths in this list except `history/` refer to `results/`. The originally
approved brief and its separate approval record are retained unchanged.
CSV tables deliberately retain emitted CRLF bytes under narrow `.gitattributes`
rules, so the published byte hashes survive Git checkout. No source data has
been silently normalized to make a hash match.

## Read-only verification

From the repository root in PowerShell, using the existing scientific environment:

```powershell
$env:PYTHONUTF8='1'
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
& '.cache/sampling_env_20261112/Scripts/python.exe' 'analysis/signed_supercoiling_20261115/run_bounded.py' verify --attempt review
```

This rechecks retained tables and source/database hashes without forward-model
calls or new physical sampling. It appends a new verification receipt and
updates the verification snapshot, so use a review checkout when preserving
the exact published bundle. The global command wall ledger remains capped.
Python 3.12.13, NumPy 2.3.5, SciPy 1.17.0, Numba 0.68.1 and Matplotlib 3.10.8
were used. Native raw databases are already in the repository; no Drive access
or new paper download is necessary for replaying the numeric evidence.

## Fresh numerical reproduction

The following performs additional computation; it is not needed to inspect the
published evidence. Use an empty fresh output root. For a later agent, obtain
the appropriate new compute authorization before repeating a full study.

```powershell
$env:SIGNED_SUPERCOILING_OUTPUT=Join-Path (Get-Location) '.cache/signed_supercoiling_replay'
& '.cache/sampling_env_20261112/Scripts/python.exe' 'analysis/signed_supercoiling_20261115/run_bounded.py' curves
& '.cache/sampling_env_20261112/Scripts/python.exe' 'analysis/signed_supercoiling_20261115/run_bounded.py' fixtures
foreach ($studyBatch in 0..7) {
  & '.cache/sampling_env_20261112/Scripts/python.exe' 'analysis/signed_supercoiling_20261115/run_bounded.py' archive --batch $studyBatch
  if ($LASTEXITCODE -ne 0) { throw 'Stop: archive validation failed' }
}
& '.cache/sampling_env_20261112/Scripts/python.exe' 'analysis/signed_supercoiling_20261115/run_bounded.py' render
& '.cache/sampling_env_20261112/Scripts/python.exe' 'analysis/signed_supercoiling_20261115/run_bounded.py' verify
Remove-Item Env:SIGNED_SUPERCOILING_OUTPUT
```

Stop after any failed stage; failures are retained. The wrapper bounds each
numerical command at 120 seconds and sums its receipts against 1,200 seconds.
The persistent ledger caps forward calls plus independent minimization objective
evaluations at 25,000. Archive selection is fixed before reading energies.
No source engines, existing RNG streams, old diagnostics or native databases
are written. A fresh replay need not reproduce PDF metadata timestamps or the
historical failed validator/layout iterations; the numerical tables and gates
are the scientific targets.
