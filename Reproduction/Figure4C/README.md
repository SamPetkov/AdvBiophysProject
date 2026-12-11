# Figure 4C — same statistic, two source levels

From the repo root run:

```bash
python Reproduction/Figure4C/run.py
```

This verifies SHA-256 checksums for the **recovered inferred-model mean**
CSV inputs through the retained `analysis/reproduction_bridge_tests` routine,
selects centre 400 kb and halfwidth 100 kb, uses the pinned `t>threshold`
mask, then computes the authors' CurveFit-like integral-exponential estimator.
Expected result **15.963204046922559 min**, rounded by the paper to 16 min.

The separate PDF-vector check in
[`analysis/harju_figure_reproduction`](../../analysis/harju_figure_reproduction/README.md)
gives approximately 15.963191 min; this distinction measures extraction
precision, **not biological confidence**.
