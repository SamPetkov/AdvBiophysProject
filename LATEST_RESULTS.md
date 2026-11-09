# Latest chromosome-project work — 9 November 2026

[Current progress](docs/PROGRESS_20261109.md) ·
[Numerical figure gallery](Reproduction/GALLERY.md) ·
[GapR model comparisons](docs/MODEL_COMPARISON_20261109.md) ·
[Approved closed-domain 3D brief](docs/NEXT_3D_BRIEF_20261109.md).

Fresh postprocessing of 83,000 deposited conformations reproduces local-distance
and organisation summaries in all 18 model/time conditions. Microscopy-table,
strand-density and Figure 4/Table S2 checks pass. One Hi-C-only contact-map
control retains a 0.00025 discrepancy; original inference and production
mechanistic ensembles remain unfinished.

The reduced GapR candidates fail the chosen profile test or lose parameter
identifiability; a molecular explanation is not established. The original CUDA
3D polymer is running separately from the newly approved closed-domain
geometry/energy benchmarks. See dated receipts for actual completion status.

The broader retained test sweep reports 577 tests with one Windows symlink
skip. Hosted CI is blocked before execution by account billing/spending status.

## Historical checkpoint — 29 October 2026

**[Scientific report and derivations](docs/kinetic_channels_20261029.md)** · **[Code and reproduction commands](analysis/kinetic_channels/README.md)** · **[Typeset paper source](paper/kinetic_channels.tex)**

A topology-dependent affinity does not identify its kinetic implementation. We compare faster association, slower dissociation and a split route with identical hypothetical clamped-load equilibrium binding. An exact finite-pool calculation establishes the matched equilibrium; finite pulses and moving forks produce different transients.

With removal feedback, the finest tested moving-fork local occupancy contrasts are 0.70421 and 0.84044 percentage points for retention and association routes. Both retain enrichment. Independent time and space refinements and matched inherited-state controls are documented. These are uncalibrated protein-occupancy results, not chromosome-extension predictions.

27 new tests, 31 retained kinetic/robustness tests and 10 retained source-profile tests passed locally (68 in total). No hosted green CI or full-repository test run is claimed. The source HDF5 was not newly acquired. Geometry coupling and daughter-load dynamics remain unresolved.

The 28 October source-profile/kinetics report and all other research branches are preserved. This is an additive control, not a replacement of the main chromosome question or a claim that the molecular mechanism is established.

[Shared scientific document](https://docs.google.com/document/d/1LNOUIqiOGy5YaHzvDvolrYv2Q8FcbrZSsT0eOIjE5Y4) · [Drive release folder](https://drive.google.com/drive/folders/1U1sLobzYpQ2zij317rJi1K4bRUpa2M3T)
