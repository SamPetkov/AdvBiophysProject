# Localized recording and restart validation

12 November 2026. **The bounded recording gate passed: 12 focused tests,
two complete archived replay routes and both synthetic storage fixtures.**
This is preparation under the [recording brief](LOCALIZED_RECORDING_BRIEF_20261112.md)
and the [sampling brief](LOCALIZED_SAMPLING_BRIEF_20261112.md). The 14.4-million-
proposal production comparison has not been launched. No new independent
physical trajectory or equilibrium material-effect estimate is reported.

[Final receipt](../Supercoiling/results/localized_recording_validation_20261112_r3/receipt.json) ·
[replay arrays/database digests](../Supercoiling/results/localized_recording_validation_20261112_r3/replay/summary.json) ·
[synthetic storage measurements](../Supercoiling/results/localized_recording_validation_20261112_r3/storage/summary.json) ·
[test log](../Supercoiling/results/localized_recording_validation_20261112_r3/recording_tests.txt).

The final gate ran against source commit `03feb4abe69a327d6f45776318a68ef92502efca`.
The ten-file source inventory, snapshots and runtime versions accompany the
receipt. The original Stage 1 kernel, tests, data and receipts remain intact.

## Recorded state and physical conventions

[`localized_recording.py`](../Supercoiling/localized_recording.py) calls the
frozen localized kernel with exactly the original 50-proposal RNG batches.
It does not change a proposal distribution, material profile, Hamiltonian,
reference measure, support or acceptance rule. This matters because changing
the order in which proposal arrays consume RNG values would change the
archived trajectory even with the same seed.

The production layout records five original scalars, mean half chord and the
two primary local quarter chords, plus full quarter/half profiles, every 50
proposals including rejected moves. The primary chord origins 0 and n/2
correspond to material midpoints L/8 and 5L/8. The distinct quarter/half
midpoint grids are retained in the genesis arrays. Observations are mean
Euclidean norms, not RMS distances or norms of averaged vectors.

XYZ is retained at absolute multiples of 1000 in the production layout.
One transaction contains at most 1000 proposals' observations and the final
continuation polygon, cumulative accepted/sweep-rejected counts and RNG
state. The independent NumPy energy/geometry route checks each checkpoint.
The fixed 50k warmup is identified from absolute step numbers; continuation
blocks do not reset the observation grid or create new independent chains.

Lengths use L=1; energy is kBT; writhe/linking are turns. Physical C stays
positive in the torque-relaxed branch. No proposal clock is physical time,
and these ring chords are not Harju's chromosome statistic.

## Storage, integrity and failure behavior

Each chain has its own SQLite database, using DELETE journaling, synchronous
FULL commits and an exclusive writer reservation. The genesis holds material
arrays, the initial polygon, seed, source digests and provenance. Appended
numeric NPZ blobs hold bounded observation chunks, with a hash-linked ledger.
The recorder does not rewrite all preceding sample arrays at each checkpoint;
SQLite still updates its own pages, indexes and journal.

Restart authenticates the full committed ledger and current scientific
source, validates its grids/profiles/counters and checks independent terminal
energies/geometry. Subsequent commits check their new chunk. An exception or
process exit before commit retains the preceding complete transaction, so
RNG and observations do not advance separately. The tests also check a second
writer's rejection, payload/source tampering, invalid grids, rewinds and
existing-file overwrite prevention.

Hashes stored only within one database are not protection against an actor
rewriting its entire history and hashes. The separately published database
SHA256 and tail digests anchor these retained fixtures. This is software
validation in the recorded environment, not proof of every filesystem,
hardware or concurrent-process failure mode.

## Tests and archived replay

The eight authenticated Stage 1 cases are replayed with their existing seeds
and 200 variates each. Two routes are retained: uninterrupted 200 proposals,
and 100 followed by close/reopen and another 100. Fixture XYZ stride is 50 so
that every archived shape can be compared; it is explicitly distinct from
the production XYZ layout.

For **each route**, all 1600 archived proposal variates reproduce the same
32 saved XYZ polygons, complete local profiles, original scalar arrays,
counters, final coordinates and final RNG states exactly. Each restarted
prefix digest remains present unchanged. The native sixteen replay databases
are retained. They do not supply sixteen independent physical trajectories.
The existing Stage 1 independent-energy replay remains the relevant
transition check; these new routes share that frozen kernel.

Additional tests start a new Python process to resume, and a separate process
that exits with code 23 after inserting but before committing. The latter
recovers the prior committed prefix and then reproduces the archived endpoint.
A synthetic constant-state kernel stub checks the production XYZ grid through
50,000 proposals and the first retained profile at 50,050. Its 1001 stub calls
are storage-layout operations, not Monte Carlo transitions; the temporary
database is discarded.

| Final gate component | Process wall time | Cap |
|---|---:|---:|
| 12 focused recording tests | 14.44 s | 120 s |
| Two eight-case archived replay routes | 6.92 s | 120 s |
| Synthetic storage at both mesh sizes | 7.52 s | 120 s |
| Entire final validation wrapper | 29.10 s | Per-subprocess caps above |

Runtime: Python 3.12.13, NumPy 2.3.5, SQLite 3.53.1, Windows; the separate
pinned sampling environment was used. BLAS/OpenMP threads were one. Tests
may spawn one child at a time for process/recovery checks; this is not a
four-worker performance benchmark.

## Synthetic storage cost

For each mesh a synthetic database contains 450 transactions, 9000 profile
rows and 450 XYZ rows, matching the proposed per-chain layout. The payloads
are independent random numeric arrays, deliberately not valid rod states;
their table and metadata mark them synthetic. All 900 transaction hashes and
numeric archives verify. The databases are removed from a checked temporary
cache directory after measuring them; code, seeds and summary digests remain.

| Mesh | Append time for 450 commits | Median / 95th percentile commit | Database size |
|---|---:|---:|---:|
| 48 | 1.89 s | 4.14 / 5.41 ms | 9,224,192 bytes |
| 96 | 2.64 s | 5.77 / 6.80 ms | 16,596,992 bytes |

The resulting 32-chain size extrapolation is **413,138,944 bytes**, about
413 MB. This is a planning fixture, not a size guarantee: production has
different compression, metadata and page utilization. Serial I/O timings
do not measure four simultaneous writers, cloud-sync contention, cold-start
compilation, checkpoint geometry checks or long-run steric-screen costs.
The previous 1.94/4.41-hour cost projection and block caps are not replaced
by a claim that this storage fixture predicts sampling time or mixing.

## Preserved failure and follow-up

The [first attempt](../Supercoiling/results/localized_recording_validation_20261112/receipt.json)
failed because the creator used SQLite's transaction context without explicitly
closing the connection. On Windows its exclusive file lock then blocked later
opens and cleanup. No trajectory comparison passed in that attempt; its
failed receipt, complete log and original source snapshots are retained.
Commit `6e339ed` adds explicit connection closure, including failure paths.
The [second attempt](../Supercoiling/results/localized_recording_validation_20261112_r2/receipt.json)
passes eleven tests and both other gates. The final attempt adds the previously
untested production-grid/warmup boundary fixture, yielding twelve tests. The
three attempts are not pooled into a larger test count or erased as retries.

The [response-identity note](LOCALIZED_RESPONSE_IDENTITIES_20261112.md) adds
an analytical interpretation check: a negative fixed-versus-relaxed interaction
alone does not imply compaction. Both underlying distance changes must be
reported. Its two-state counterexample and four-state derivative/quadrature
fixture are mathematical examples, not measurements of this rod model.

Remaining work before the planned comparison is the separately auditable
36-block campaign runner and aggregate four-chain/profile diagnostics, using
this frozen recorder. The existing long-run confirmation boundary remains;
this gate alone does not approve or execute a larger campaign.

Reproduce the recording gate in a fresh directory:

```bash
python Supercoiling/validate_localized_recording.py --output .cache/localized_recording_new
```

This repeats archived variates and synthetic I/O, not new equilibrium
production. Use the pinned environment and source inventory; preserve any
cross-platform mismatch rather than rewriting historical results.
