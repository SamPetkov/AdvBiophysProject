# Supplementary Table S2 — 58 entries

```bash
python Reproduction/SupplementaryTableS2/run.py
```

Reuses `analysis/reproduction_bridge_tests/reproduce.py` and pinned CSV input
hashes, rather than copying or silently modifying the source calculation.
All **58 entries**, including **three negative inferred fit times**, were
previously reproduced from retained model-summary exports with a maximum
discrepancy of approximately `1.72e-12 min`; a later interrupted run reported
`8.3e-13 min` using a fresh copy of the authors' released MaxEnt statistics.
Those are different provenance levels and **neither is a new MaxEnt fit**.

The authoritative rerun here records its own error, written to
`results/reproduction_summary.json`; it must not be advertised as a fresh
source-HDF5 acquisition.
