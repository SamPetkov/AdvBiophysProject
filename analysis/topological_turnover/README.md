# Source-informed helical-turn budget (31 October 2026)

A standalone conditional physics calculation in the Harju *Caulobacter* replication project. It complements the existing fork-speed feedback and NAP kinetics modules; it does not replace their equations or claim to fit the inferred chromosome distance.

From the repo root:

```bash
python -m pip install numpy scipy matplotlib
python -W error::RuntimeWarning -m unittest discover -s analysis/topological_turnover -p 'test*.py' -v
python analysis/topological_turnover/run.py
python analysis/topological_turnover/make_figures.py
```

The numerical model accounts for potential helical turns produced by the moving fork, topoisomerase removal, and export/transfer out of a fixed representative window. This is a **turn-equivalent** accounting model, not exact conserved linking number at a moving replication junction. All fractional retention, total clearance and effective domain sizes are assumptions; the quoted *Caulobacter* speeds are obtained from the source literature under different experimental windows and are used only for conditional sensitivity.

The source-derived structural mean-distance profiles are **not** used or fitted. Four dark Okabe–Ito figures and all numeric records are in `figures/` and `results/`. See [full scientific note](../../docs/topological_turnover_20261031.md).
