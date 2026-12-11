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

- **The spread models fit the Hi-C less well.**
  - *Corrected 19 Nov:* the per-round fit is noisy (round-to-round SD 0.04–0.07), so means over the last 40 rounds replace the single last-round values first quoted here (0.045–0.063 vs 0.12–0.26).
  - Near-diagonal (20–80 kb) RMS log error, mean of the last 40 rounds:

    | Time | Single fork | Spread |
    |---|---|---|
    | 10 min | 0.046 | 0.085 |
    | 30 min | 0.067 | 0.149–0.187 |
    | 45 min | 0.131 | 0.207 |

    The gap is about 0.04–0.10.
  - So this shows the pattern **depends on** the fork model. It does not show that the spread model is the better description. A model that fits as well as theirs, with the fork spread included, has not been obtained.
- **Not tested:** the non-replicating fraction (read gain a = 0.44) or a causal initiation distribution. With all cells replicating, the model has more two-copy DNA than the coverage profile indicates, which may explain part of the worse fit.
- **The ori-separation energy was kept fixed** at the published values; it was not re-learned for the spread.
- **Fork table discretisation:** 30 threads, 10-kb bins. Forks under 20 kb are dropped (affects 10 min).
- **Window-to-window variation** of single contrasts is up to ~4 pp. The 45-min conclusion (a change of 5–10 pp, the same sign in all four spread windows) exceeds it; the 30-min ahead change (~2–4 pp) is borderline.

## Round 3, "settling" (19 Nov)

**What changed.**
- **Ori-separation learning on**, at the authors' rate (0.5), towards the microscopy targets (0.791 / 0.852 of cell length).
  - The released code averages the measured separation over *all* threads, which dilutes it once some threads carry no fork. The average is restricted to replicated threads, as the authors' removed weighting code did.
  - This is identical when all threads replicate.
- **80-round continuations** (2e7 moves per round) of `spread_45_cont`, `spreadc_30`, `theirs_45` and `theirs_30`.
- **New read-gain mixture runs** (120 rounds): 13 replicating threads spread as measured, plus 17 non-replicating threads (a = 0.44). `mix_45` uses the fit median; `mixc_30` is centred on their fork.

**Settled?** The criterion, declared before the runs: over the last 40 rounds, fit slope below 0.001 per round and the two 20-round windows agreeing within 2 pp.

| Run | Ori separation (target) | Fit, last-40 mean ± SD (slope per round) | Settled |
|---|---|---|---|
| `theirs_30__sep` | 0.770 (0.791) | 0.084 ± 0.048 (−0.0005) | no (behind-band windows differ by 2.05 pp > 2.0 pp) |
| `spreadc_30__sep` | 0.784 | 0.169 ± 0.047 (+0.0010) | borderline (left near − far windows differ by 2.9 pp) |
| `mixc_30__sep` | 0.822 | 0.164 ± 0.085 (−0.0012) | no (right near − far windows differ by 3.0 pp) |
| `theirs_45__sep` | 0.836 (0.852) | 0.155 ± 0.062 (−0.0011) | no (right near − far windows differ by 3.7 pp) |
| `spread_45__sep` | 0.857 | 0.198 ± 0.068 (−0.0007) | **yes** |
| `mix_45__sep` | 0.867 | 0.209 ± 0.094 (+0.0025) | no |

**40-kb contrasts (last window | previous window; published in brackets).**

| Run | Near − far, R | Near − far, L | Behind − far, R | Behind − far, L |
|---|---|---|---|---|
| `theirs_30__sep` | −0.0 \| +1.8 (−0.9) | −2.3 \| −3.3 (−3.1) | +11.2 \| +13.3 (+12.3) | +9.8 \| +9.1 (+10.4) |
| `spreadc_30__sep` | +1.3 \| −0.2 | +0.5 \| −2.4 | **+2.8 \| +3.9** | **+2.5 \| +2.9** |
| `mixc_30__sep` | +1.6 \| −1.4 | +0.1 \| −1.7 | **+1.9 \| +2.5** | **+2.1 \| +2.0** |
| `theirs_45__sep` | −3.0 \| −6.6 (−7.0) | −4.3 \| −5.2 (−3.9) | +5.7 \| +4.1 (+3.3) | +6.1 \| +5.9 (+8.3) |
| `spread_45__sep` | **−1.3 \| −1.6** | **−0.5 \| −1.1** | **−2.5 \| −2.8** | **−2.7 \| −3.7** |
| `mix_45__sep` | +0.5 \| −1.6 | −2.4 \| +2.4 | −6.5 \| −5.0 | −1.8 \| −1.1 |

**What changes, and what does not.**
- **45 min.** The settled spread run (`spread_45__sep`) confirms the earlier result under ori-separation learning:
  - compaction ahead −1.3 / −0.5, against −3.0 to −6.6 / −4.3 to −5.2 in the matching single-fork control;
  - the extension behind turns negative: −2.5 / −2.7 against +5.7 / +6.1.
- **30 min.** The extension behind collapses robustly with the spread, with or without the mixture: +1.9 to +3.9 against +9.1 to +13.3 in the control. The compaction ahead is too small at 30 min, even in the control, to tell apart from the 2–3 pp difference between windows.
- **Read-gain mixture.** It does not improve the fit (0.164 / 0.209 vs 0.169 / 0.198 with all cells replicating) and does not change the conclusions. The single-fork model still fits the near-diagonal Hi-C better, by about 0.04–0.07.

So **a spread-fork model that fits as well as their single fork has still not been found**. The C1 conclusion therefore stays as stated: the published pattern **depends on** the single-fork assumption.

**Update, 24 Nov: [spread sensitivity](HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md).**
- **Holds:** the 30-min collapse with gDNA-based spreads centred near the Hi-C copy-number step (+2.8 and +3.4 pp, both settled).
- **Does not hold:** with the uncentred gDNA spread (mean fork 564 kb), +9 pp persists. That run did not settle after 240 rounds, and the extension comes only from threads with forks under 600 kb.
- **So:** the 30-min result is conditional on fork position, where Hi-C and gDNA disagree.
- **Follow-up, 24 Nov:** that +9 pp disappears when the ori-separation energy is removed (threads with forks under 600 kb: +15.8 → +2.1 pp). The single-fork control keeps +11.4 pp. Pre-declared verdict: the residual comes from the imposed ori separation (audit 7g). Reproduced with three seeds per run, references included: +17.3 ± 1.6 → +1.8 ± 0.6 pp; single fork +11.6 ± 0.6 → +11.7 ± 0.3 pp. Fork-coupled separation (25 Nov): restricting the separation to threads with forks ≥ 600 kb removes it (−0.3 ± 1.9 pp); a graded coupling leaves +9.1 ± 0.9 pp, which post hoc tracks arm stretch (verdict mixed; see the spread-sensitivity doc).

## Not done

- 60 and 75 min.
- Longer runs for the unsettled spread variants.
- C2 (the authors' inference on Hi-C simulated by their own model with no mechanics): launched 19 Nov, see the C2 note when complete.
