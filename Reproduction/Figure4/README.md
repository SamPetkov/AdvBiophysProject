# Figure 4 — local extension/relaxation

Two executed subpanels reuse the retained inferred-model means:

- [`Figure4C/run.py`](../Figure4C/run.py): 100-kb averaging half-window
  centered at 400 kb, 40-kb genomic endpoint separation; post-replication
  integral-fit time constant **15.9632040469 min**. Independently, PDF-vector
  digitization gives **15.963191 min**.
- [`Figure4D/run.py`](../Figure4D/run.py): recovered 100-kb ahead-of-fork
  profiles with an explicit `t > 10 min` time filter and a documented `>=`
  control. The choice changes the average, not a biological uncertainty bar.

Source convention comes from the pinned authors' `src/Plots.jl` and old
`analysis/reproduction_bridge_tests/reproduce.py`; no raw HDF5/Hi-C data
have been rerun in these wrappers. Full panel-level inferential uncertainty
and cross-version alignment remain outstanding.
