# C1 results: the authors' own inference with the measured fork spread

18 November 2026. This follows [C0](HARJU_CODE_C0_RESULTS_20261118.md) and the brief's C1 item.
- Code and inputs: [`analysis/harju_code_c1_20261118/`](../analysis/harju_code_c1_20261118/).
- Bulky outputs: Procida `~/harju_c1/runs/` (about 3 GB), not copied.
- Summary data: `results/c1_readout.json`.

## Question

Harju et al. infer a fork-local pattern from Hi-C with **one sharp fork pair per time point**: compaction ahead of the fork and extension behind it. Does this pattern survive when **their own inference code** is given the fork positions spread as measured from their own input data (audit item 7b)?

## What was run

**Code and fixes.** `ChromMaxEnt4D` HEAD `13183a8` with the two C0 build fixes, plus:
- per-thread forks: four `lin_length[l % stages]` lookups changed to `lin_length[l]`;
- the authors' own `read_fork_distribution()` call restored (removed in `8b8ca43`).

Nothing else was changed (`c1_make.py` asserts each edit).

**Learning.** The authors' Hi-C learning rate (0.05), update cap and 80-round schedule, after a 1e9-move burn-in.
- Warm start from the energies that generated each published ensemble: 10 min iteration 49 (deposited run input), 30 min 100, 45 min 47.
- The ori-separation energy is kept fixed.

**Fork spread.** 30 threads; thread k carries the mid-quantile initiation time of the fitted distribution N(12.2 min, 6.4 min²), at fork speed 35.2 kb/min. Forks are rounded to 10-kb bins; forks under 20 kb are set to 0, and forks are capped at 2000 kb.
- 10 min: 20 of 30 threads not yet replicating, which matches the 37 % initiated.
- **All cells replicate**: the read-count gain a = 0.44 (non-replicating fraction) is *not* included.

**Readout.**
- Each thread's local extensions are taken relative to **its own fork**, using the project's verified translation of the authors' statistics code, relative to the deposited t = 0 ensemble.
- Band means (near 25–105 kb ahead, far 195–305 kb ahead, behind 40–300 kb) are averaged over threads.
- Two windows are reported: the last 20 rounds, and the 20 before. The difference between windows measures run-to-run stability.

**Runs** (one Procida cluster node each, about 1–1.4 h).

| Run | Forks |
|---|---|
| `theirs_10/30/45` | their single fork, learning on (procedure control) |
| `spread_10/30/45` | measured spread (30-min centre = fit median, 630 kb) |
| `spreadc_30` | same spread, centred on their fork (730 kb; the data's copy-number step) |
| `median_30` | single fork at 630 kb |
| `spread_30_cont`, `spread_45_cont` | 80 more learning rounds of the spread runs |

## Results (40 kb; "near − far" and "behind − far" remove the global level)

| Run | Near − far (R / L), last window | Previous window | Behind − far (R / L), last window | Previous window |
|---|---|---|---|---|
| **Published 10 min** | +3.7 / +2.8 | | +30.6 / +34.0 | |
| `theirs_10` | +3.8 / +4.0 | +2.1 / +5.9 | +31.2 / +33.5 | +31.4 / +36.4 |
| `spread_10` | +0.4 / +2.2 | +4.3 / −2.5 | +25.1 / +30.6 | +27.4 / +29.0 |
| **Published 30 min** | −0.9 / −3.1 | | +12.3 / +10.4 | |
| `theirs_30` | −1.3 / −3.8 | −2.0 / −3.1 | +12.8 / +10.6 | +12.3 / +10.4 |
| `median_30` | +2.0 / +3.7 | +3.5 / +2.5 | +11.3 / +14.1 | +12.2 / +10.8 |
| `spread_30` | +1.5 / −0.1 | +0.6 / +3.1 | +4.6 / +5.7 | +5.6 / +6.6 |
| `spread_30_cont` | +1.1 / −0.8 | −1.4 / +1.6 | +4.6 / +4.8 | +2.3 / +5.5 |
| `spreadc_30` | +0.9 / +1.0 | +1.9 / −0.1 | +4.1 / +5.5 | +4.1 / +4.7 |
| **Published 45 min** | **−7.0 / −3.9** | | **+3.3 / +8.3** | |
| `theirs_45` | −9.6 / −3.6 | −5.2 / −4.7 | +2.7 / +8.4 | +4.1 / +8.2 |
| `spread_45` | **−0.9 / +0.8** | −0.1 / +0.6 | **−3.6 / −1.4** | −1.9 / −2.3 |
| `spread_45_cont` | **−1.9 / +0.3** | +0.2 / −0.6 | **−4.3 / −2.1** | −1.6 / −3.3 |

**Absolute near-band values.** 45 min: published −7.3 / −7.7 %, `theirs_45` −9.0 / −7.5 %, `spread_45` +2.9 / +2.8 %. 30 min: published −4.9 / −5.0 %, `spreadc_30` +2.3 / +2.6 %. The thread SEM is about 1 pp. The single-fork controls vary by up to about 4 pp between windows.

## What this shows

1. **The procedure is stable.** With their single fork, re-learning reproduces the published contrasts (mostly within ~1 pp; up to 2.6 pp, 45-min right arm).
2. **45 min, the clean test** (the fit median and their fork agree: 1150 vs 1140 kb). Spreading the forks as measured removes the **compaction ahead** (near − far from −7.0 / −3.9 to between −1.9 and +0.8) and the **extension behind** (from +3.3 / +8.3 to between −4.3 and −1.4). This holds in both windows and after 80 more rounds.
3. **30 min.** Spreading the forks, whether centred on the fit median or on their fork, removes the compaction ahead and roughly halves the extension behind (+12 / +10 → +4 to +6). A single fork moved 100 kb toward ori (`median_30`) also removes the compaction ahead but keeps the extension behind. So at 30 min the ahead feature depends on both fork position and spread.
4. **10 min.**
   - The large extension behind the fork survives the spread (+25 / +31 vs +31 / +34). This is consistent with audit item 7g: it comes mainly from the ori-separation constraint.
   - The near-band contrast varies by several pp between windows, with only 10 replicating threads, so the 10-min ahead feature is **inconclusive** here.

**Conclusion (believed, with the caveats below).** In the authors' own inference, the fork-local compaction ahead at 30–45 min and the extension behind at 45 min are not robust to replacing one sharp fork with the measured fork spread. They are largely produced by the single-fork assumption, not required by the Hi-C data.

## Caveats (stated plainly)

- **The spread models fit the Hi-C less well and have not settled.**
  - Near-diagonal (20–80 kb) RMS log error to the Hi-C target at the last round: single fork 0.045–0.063; spread 0.12 (30 min), 0.13–0.19 (45 min), 0.26 (`spreadc_30`).
  - Their fit fluctuates from round to round (e.g. `spread_45_cont`: 0.13–0.23).
  - So this shows the pattern **depends on** the fork model. It does not show that the spread model is the better description. A model that fits as well as theirs, with the fork spread included, has not been obtained.
- **Not tested:** the non-replicating fraction (read gain a = 0.44) or a causal initiation distribution. With all cells replicating, the model has more two-copy DNA than the coverage profile indicates, which may explain part of the worse fit.
- **The ori-separation energy was kept fixed** at the published values; it was not re-learned for the spread.
- **Fork table discretisation:** 30 threads, 10-kb bins. Forks under 20 kb are dropped (affects 10 min).
- **Window-to-window variation** of single contrasts is up to ~4 pp. The 45-min conclusion (a change of 5–10 pp, the same sign in all four spread windows) exceeds it; the 30-min ahead change (~2–4 pp) is borderline.

## Not done

- the gain-mixture variant;
- re-learning the ori-separation energy;
- longer runs until the spread fits settle;
- 60 and 75 min;
- C2 (the authors' inference on simulated no-mechanics Hi-C).
