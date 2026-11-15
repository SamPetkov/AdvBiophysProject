# Group update — 15 November

I checked the proposed fork/GapR feedback against the papers. It is a credible
route to test, with two corrections: stiffening does not automatically mean
shrinking, and GapR is experimentally shown to stimulate existing
topoisomerase activity. The genomic scale also needs an explicit mapping;
48/96 segments alone does not specify it.

The next sampler test is now complete: sixteen chains and 1.8 million total
attempts. Cyclic moves improved descriptive local-distance ESS per second by
about 5–6 times in the patched case and 16–43 times in the fine homogeneous
case. Global shape sampling still fails our gates, so this is a useful
method improvement rather than a resolved compaction result.

I also explored the torque inverse in the existing tether model. A concrete
example gives the same 5% extension increase at either -3.344 or +3.344 pN nm,
after respectively 0.449 or 62.980 added turns. Both increments are positive.
This shows why extension alone cannot uniquely identify torque without extra
information about the state/history. These are model predictions, not inferred
cellular torques or a fit to Harju.

[Full report, derivations and figures](https://github.com/SamPetkov/AdvBiophysProject/blob/main/docs/CYCLIC_PILOT_AND_INVERSE_RESULTS_20261115.md)
