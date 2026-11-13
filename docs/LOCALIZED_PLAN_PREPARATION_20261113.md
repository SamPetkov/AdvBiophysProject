# Localized campaign plan and contrast preparation

13 November 2026. Bounded continuation of the existing
[sampling brief](LOCALIZED_SAMPLING_BRIEF_20261112.md).
**Seven deterministic tests pass; no physical proposals were executed.**
This completes the fixed schedule and contrast-arithmetic helpers, not the
full campaign runner, native-data aggregator or production comparison.

[Receipt](../Supercoiling/results/localized_plan_preparation_20261113/receipt.json) ·
[machine-readable schedule](../Supercoiling/results/localized_plan_preparation_20261113/plan.json) ·
[test log](../Supercoiling/results/localized_plan_preparation_20261113/tests.txt).
Source was frozen at `2468ede38535df2e9cd5997f03050747585b915e`; four source
snapshots and digests accompany the receipt. The seven tests took 0.40 s
process wall under a 120-s cap, using the existing pinned environment.

`localized_campaign_plan.py` specifies the existing 36 blocks: 12 at n=48
and 24 at n=96, four independent chains per condition, 50k warmup and 400k
retained proposals per chain. Tests check all 32 distinct streams, contiguous
histories, exact warmup/retained totals, 1000-step checkpoint alignment and
the unchanged 600-s/four-worker caps. Blocks continue histories rather than
creating new independent chains. The exported plan is explicitly unexecuted
and is not an authorization token.

The contrast helper reports Delta_fixed, Delta_relaxed and their interaction
with coefficients fixed by the [response note](LOCALIZED_RESPONSE_IDENTITIES_20261112.md).
Units are L, the arbitrary contour unit. For independent conditional numerical
mean errors it propagates MCSE as `sqrt(sum c_i^2*MCSE_i^2)`, then reports a
pointwise estimate +/- two MCSE. The proposed 0.005 L resolution target is
implemented as a two-MCSE half-width criterion for the interaction. This
defines prospective numerical resolution, not biological significance.

A point's interval is withheld unless every contributing group's global
tracked-scalar gate AND the point's own diagnostic gate pass. Missing,
nonfinite, negative or zero/undefined uncertainty is not turned into an exact
equilibrium estimate. Tests include a failed relaxed-group global gate despite
passing local inputs; independent error propagation; missing/stuck inputs;
actual fixed-target compaction; and a negative interaction when both distance
changes are positive. The last case cannot set the compaction flag.

These are synthetic diagnostic-summary fixtures, not measured rod outcomes.
The helper trusts supplied gate results; it does not compute or independently
authenticate Rhat/ESS, establish group independence, diagnose unvisited modes,
or prove equilibrium. The forthcoming native-data loader must wire all eight
tracked scalars and every requested profile point to the frozen diagnostic
implementation without treating overlapping origins as independent samples.
Shared starting shapes do not supply biological replication. Conditional
numerical MCSE does not cover initialization bias, biological uncertainty,
simultaneous-profile coverage or continuum convergence.

Next: implement the bounded four-worker block runner with exact source/parent
authentication, partial/failure receipts and continuation handling, then the
native-data aggregator and meaningful archived/synthetic integration checks.
The frozen recorder and historical evidence remain unchanged. The separate
long-production confirmation boundary still applies; this preparation does
not launch or complete the proposed 14.4-million-proposal comparison.

Reproduce without sampling into a fresh directory:

```bash
python Supercoiling/validate_localized_campaign_plan.py --output .cache/localized_plan_new
```
