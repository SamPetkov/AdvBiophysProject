# Localized recording preparation: bounded validation

12 November 2026. This implements the recording/continuation prerequisite
already specified in the [sampling brief](LOCALIZED_SAMPLING_BRIEF_20261112.md),
following the user's instruction to continue working now. It does not launch
the separate 14.4-million-proposal production matrix.

Question: can observations and restart state be retained with bounded
checkpoint cost, without changing the archived 50-proposal-batch trajectories?
Deliver a separate recorder, exact archived replay comparisons, transaction
and failure tests, synthetic storage timings, source snapshots and receipts.

The Stage 1 Hamiltonian, support, material conventions, arbitrary contour
unit L=1, energies in kBT, seeds and 50-proposal RNG batches are unchanged.
The new code calls the frozen kernel once per 50 proposals, retains scalars
and full quarter/half profiles on that grid including rejection holds, and
retains XYZ every 1000 in the proposed production schedule. Chord origins and
material midpoint coordinates retain their distinct definitions. No proposal
is assigned a biological time; no readout is relabeled as Harju's statistic.

Use one SQLite database per chain, with synchronous transactional commits,
exclusive writer reservation, numeric NPZ payloads and a hash-linked chunk
ledger. Each commit includes observations, coordinates, cumulative counters
and the before/after RNG state. At most 1000 proposals' observations enter one
payload; earlier payloads are not rewritten by the recorder. SQLite's internal
page/index/journal writes remain filesystem operations, not immutable byte
appends. Authenticate every chunk on restart, then examine only the new
bounded chunk at each subsequent commit. A crash retains the last complete
transaction. Do not infer immunity to hardware faults or malicious rewriting
of the entire database from hashes stored in that same database; separately
published database and tail digests provide the external anchors.

The replay fixture uses the eight authenticated Stage 1 cases, the same 200
proposal variates per case, and XYZ stride 50 solely to compare all 32 archived
shapes. Test uninterrupted and stop/reopen/resume routes, including an actual
new-process resume and a process exiting before commit. The fixture is labeled
archived replay and is not counted as new independent sampling.

Storage-only fixtures use random numeric arrays at both planned mesh sizes:
450 transactions, 9000 profile rows and 450 XYZ rows per synthetic chain.
Their SQL table is explicitly named synthetic and their metadata says they
are not physical data. This measures compression/commit cost and archive size;
it does not measure long-run sterics, four-writer contention or convergence.
Retain source, seed, size/hash and timing summaries; discard the synthetic
databases from a verified temporary directory inside the project cache.

Acceptance: all focused tests pass; both replay routes match archived arrays,
saved coordinates, counters and final RNG state exactly in the recorded
environment; retained prefixes survive restart/error/crash; modified source
or payloads fail authentication; the synthetic ledger verifies in full. Each
production-grid boundary is additionally checked with a temporary, explicitly
synthetic constant-state kernel stub: XYZ at 1000-step multiples and one profile
row just beyond the 50k warmup boundary. This is a storage-layout test, not a
physical trajectory, and its temporary database is not published. Each
test, replay and storage subprocess has a 120-second cap and one BLAS/OpenMP
thread. Preserve failures and do not relax a gate to obtain success. Evidence
is numerical/software validation, not a proof of topology, target invariance,
equilibrium, physical effect, or a biological GapR mechanism.

After this gate, the separate production runner, analysis and the existing
long-run confirmation boundary still apply. No scope, proposal-count or
physics change is silently authorized by a storage fixture.
