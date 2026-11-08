# Figure 4D — fork-ahead average and strict-time convention

```bash
python Reproduction/Figure4D/run.py
```

The source export uses halfwidth 100 kb and **strictly** `t>10 min`
(30/45/60/75 min). The retained mean of both arms is -5.3844469%.
Including `t=10` changes the numerical mean; it must not be conflated
with sampling uncertainty or interpreted as new raw-data reanalysis.
The 75-minute windows can overlap, another source-level caveat.

Inputs are the retained `ahead_window_exports.csv` with its recorded SHA-256.
