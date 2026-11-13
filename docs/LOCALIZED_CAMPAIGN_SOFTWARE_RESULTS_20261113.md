# Campaign runner and native-analysis gate completed

13 November 2026. **The final software gate passes eleven integration tests,
four-worker archived replay, native empty preparation and full-size synthetic
profile diagnostics.** Source was frozen at `dc19ec1` before the final run.
This completes the execution/analysis software preparation requested in the
[software brief](LOCALIZED_CAMPAIGN_SOFTWARE_BRIEF_20261113.md).
**The separate 14.4-million-proposal production study remains unapproved and
unlaunched. There is no new equilibrium or biological result.**

[Final receipt](../Supercoiling/results/localized_campaign_software_20261113_r2/receipt.json) ·
[test log](../Supercoiling/results/localized_campaign_software_20261113_r2/integration_tests.txt) ·
[archived dispatch](../Supercoiling/results/localized_campaign_software_20261113_r2/archived_dispatch/summary.json) ·
[native empty example](../Supercoiling/results/localized_campaign_software_20261113_r2/native_empty/summary.json) ·
[synthetic full-size diagnostics](../Supercoiling/results/localized_campaign_software_20261113_r2/synthetic_profiles/summary.json).

## Execution and provenance

[`localized_campaign.py`](../Supercoiling/localized_campaign.py) separates
preparation from execution. Preparation authenticates the original parent
campaigns and four baseline endpoints per mesh, pins the already validated
mechanics/recorder, and creates 32 empty native databases with the predeclared
streams. Manifest fields bind current source snapshots, brief snapshot,
parent receipts/native hashes, initial genesis digests and prepared database
bytes. Preparation makes zero proposals. The retained empty example is a
historical fixture: preserve it and prepare a fresh root for real production.

The existing schedule remains twelve n=48 blocks and twenty-four n=96 blocks,
each advancing four histories of one condition. Each chain has fixed 50k
warmup plus 400k retained proposals; blocks continue histories and never
reseed. The 50-proposal RNG batches, 50-step profile/scalar grid and 1000-step
XYZ grid use the frozen recorder. The target, support, material convention,
positive physical C and torque-relaxed definition are unchanged. Lengths are
L=1, energies kBT and linking/writhe turns; proposals are not physical time.

An outer subprocess cap is 600 s per block. The inner dispatcher stops work
earlier, owns at most four sampling processes and terminates only its own
workers. A failed or expired worker stops the matrix. Started/terminal/log/
worker records are retained and hash-linked; native RNG/state prefixes and
final database bytes must agree with that ledger. Stale locks, interrupted
attempts, cap failures and unrecorded advancement require review, not an
automatic retry, replacement chain or selectively retained tail.

The CLI requires a nonempty human approval note for execution. This is an
audit field, not a security token or evidence that a user actually approved:
an agent must still obtain the real confirmation required by AGENTS.md.

## Native diagnostics and interpretation

[`analyze_localized_campaign.py`](../Supercoiling/analyze_localized_campaign.py)
authenticates the manifest, parents, native histories and completed block
ledger. It removes exactly steps <=50,000 and requires four equal retained
grids; it never trims unequal chains to a convenient common tail.

For each of eight groups it applies the existing rank/folded Rhat, bulk/tail
ESS and no-stuck rules to all eight tracked scalars. It also retains diagnostics
for every quarter/half profile point: 1152 profile diagnostics plus 64 tracked
ones across both meshes. Origins remain coordinates within each polygon,
not extra independent chains. Distinct quarter/half material midpoint grids
are retained. These are means of Euclidean norms, not RMS distances or norms
of mean vectors.

Incomplete matrices are descriptive and cannot produce inferential intervals.
For complete matrices, a point's contrast requires every contributing group's
tracked-scalar gates AND its pointwise gate. Report Delta_fixed, Delta_relaxed
and I, independent conditional numerical MCSE, pointwise +/-two-MCSE intervals
and the predeclared interaction resolution target. A negative I cannot set
the fixed-compaction flag. See the
[response derivation/counterexample](LOCALIZED_RESPONSE_IDENTITIES_20261112.md).
No simultaneous biological interval, physical-time estimate, continuum proof
or GapR/Harju causal conclusion follows. Scalar gates can miss unvisited modes;
the original fine-baseline mixing failure remains a warning.

Native authentication/full analysis has a separate 1200-s wrapper cap, with
timeout/error logs and receipts. Existing result, wrapper or orphaned log
files are preserved rather than overwritten. Sampling completion is explicitly
recorded as awaiting analysis; it is not the completed scientific study.

## Observed validation

| Final component | Process wall | Cap |
|---|---:|---:|
| Eleven integration tests | 19.99 s | 120 s |
| Four-worker archived dispatch/restart | 27.59 s | 120 s |
| Native empty preparation and analysis | 6.51 s | 120 s |
| Full-size synthetic profile diagnostics | 35.81 s | 120 s |
| Entire final validation driver | 89.98 s | Per-component caps above |

Python 3.12.13, NumPy 2.3.5, SQLite 3.53.1 on Windows; pinned sampling
environment, one BLAS/OpenMP thread per process. All 21 source snapshots and
exact commands accompany the receipt. The existing mechanics and recorder
were not edited.

The dispatch fixture reuses the eight archived 200-proposal streams, first to
100 and then from 100 to 200 in newly spawned workers. All original scalar
arrays, profiles, 32 saved XYZ polygons, final coordinates and counters agree
exactly, with the 100-step prefixes intact. Wrong worker boundaries are rejected
and an expired dispatch leaves its archive unchanged. The negative worker's
intentional traceback is retained in a successful validation log; it is an
expected rejection fixture, not a hidden production failure. Different target
labels are used for dispatcher testing, not pooled as independent replicas.

The native empty example verifies the actual 32-chain parent/genesis wiring.
It stays incomplete/descriptive, with no intervals. Other tests reject source,
brief, plan, duplicate/path and forged-completion changes, concurrent controllers,
stale attempts and synthetic failed-block retries. A passing local point cannot
override a failed global gate or an incomplete matrix.

The synthetic profile fixture uses four independent IID arrays of 8000 draws
per group at both meshes. It checks all 1216 diagnostic calls and complete
profile contrast arithmetic. Maximum discrepancy from direct array-mean
contrasts is `5.06e-15 L`. Its quarter-chord shifts deliberately give positive
distance changes but negative interaction, which must not be called compaction.
These arrays are not physical conformations or new rod trajectories. The
32.04-s internal synthetic timing excludes native-chain authentication and
does not predict physical mixing, steric cost or full production analysis time.

The [first software version](../Supercoiling/results/localized_campaign_software_20261113/receipt.json)
also passed, with ten tests at source `db59261`. A subsequent artifact audit
added protection for orphaned analysis logs and its regression test, producing
the eleven-test final version. Both receipts are retained; counts are not pooled.

## Reviewable launch and remaining approval

The [updated production brief](LOCALIZED_SAMPLING_BRIEF_20261112.md) retains
the uncertain 1.94/4.41-hour sampling projections. The 36 sampling-block caps
sum to 6 h; the separate native-analysis cap adds 20 min, giving **6 h 20 min
of nominal command caps**, excluding preparation and small termination/receipt
overhead. Full native authentication cost is not established by synthetic
timings. No paid/remote resource is used. Any cap or diagnostic failure must
be reported without automatic extension.

After actual human confirmation, prepare a fresh output root and use:

```bash
python Supercoiling/localized_campaign.py --root Supercoiling/results/localized_production_20261113 --prepare
python Supercoiling/localized_campaign.py --root Supercoiling/results/localized_production_20261113 --run --approval-note "VERBATIM HUMAN CONFIRMATION OF UPDATED BRIEF"
python Supercoiling/analyze_localized_campaign.py --root Supercoiling/results/localized_production_20261113 --output Supercoiling/results/localized_production_20261113/analysis.json
```

The placeholder is not an approval. No command above was executed as a
production run here. Keep historical fixtures intact and retain the exact
source inventory or checkout when reproducing source-bound native archives.
To reproduce this software gate without new independent physical sampling:

```bash
python Supercoiling/validate_localized_campaign.py --output .cache/localized_campaign_gate_new
```
