# Mechanistic extensions (separate from paper reproduction)

This folder is an **index**, intentionally keeping tested historical modules
in their existing `analysis/` locations and preserving imports/workflows.
Moving code immediately would invalidate existing CI and execution paths.

| Extension | Implementation | Interpretation |
| --- | --- | --- |
| Source profile and structural target | [`analysis/chromosome_profile_audit`](../analysis/chromosome_profile_audit/README.md) | Downstream inferred-mean comparison, not new source inference |
| Finite-pool NAP kinetics | [`analysis/kinetic_channels`](../analysis/kinetic_channels/README.md) | Conservative binding, eviction, synthesis, route identifiability |
| Generic 3D crosslink comparator | [`analysis/reproduction_bridge_tests`](../analysis/reproduction_bridge_tests/README.md) | Explicit *hypothetical* crosslink; NOT an identified GapR mechanism |
| Explicit overlapping short contacts | [`analysis/explicit_loop_readout`](../analysis/explicit_loop_readout/README.md) | Phantom Gaussian network, not topology-resolved |
| Shrinking parental domain | [`analysis/shrinking_parent`](../analysis/shrinking_parent/README.md) | Conservative turn-equivalent inventory, no resolved writhe |
| Turnover controls | [`analysis/topological_turnover`](../analysis/topological_turnover/README.md) | Turn budget and clearance sensitivity |
| Research comparison guide | [`analysis/discussion_synthesis_20261107`](../analysis/discussion_synthesis_20261107/README.md) | Error decomposition on retained inferred means |

The active candidate mechanism is implemented in [**`Supercoiling/`**](../Supercoiling/README.md),
with separate GapR–topoisomerase coupling, SMC pushing, phenomenological
plectoneme contacts, a video, ablation tests and exact mean-distance readout.
No pre-existing extension has been silently renamed as a source result.
