# Phase 13C hypothesis campaign — research brief (draft for approval, 5 Dec 2026)

Our review, not Gemini's. Nothing below has been run yet except the check in §0.

## 0. What the existing data already says (checked 5 Dec)

- **Replicas are independent by construction.** In `track12c_fwd_3d_lef.cpp` (lines 556–584), each replica has its own `mt19937_64(seed + 1000003·(rep+1))`, its own initial ring, LEF state and burn-in. Nothing is drawn once per run and shared.
- **No between-run excess variance overall.** One-way ANOVA (replicas grouped by run), pooled over the 7 run sets × 4 runs × 16 replicas:
  - `z_R − z_L`: F(21, 420) = 1.25, p = 0.21;
  - `p_R`: F = 1.09, p = 0.36;
  - `R_arm 110–125`: F = 1.14, p = 0.31.
- **`B_hk^2` alone shows excess** on `z_R − z_L` (F(3, 60) = 3.37, p = 0.024). That is 1 of 21 per-set tests, so it is consistent with chance.
- **Consequence for the 30 Nov correction.** The 30 Nov correction said the pooled-replica test (p = 0.0009) understates the noise and that the run-level test (p = 0.084) should be used for `B_hk^2` vs `p=1`. Given the two facts above, the pooled test is not clearly invalid. With four runs the honest status is **undecided**. H1 below decides it.

## 1. Question and deliverable

**Question.** Which of the Phase 13C claims survive when every model has 16 independent runs instead of 4, and what drives the 3D cliff drop?

**Deliverable.** All four items are ours; Gemini's files are touched only by regenerating the corrections, after a yes.
- A results JSON and a short report (§10 of the review doc).
- An updated Phase 13 corrections section, regenerated after a yes.
- A figure for each hypothesis.

**Acceptance.**
- Every hypothesis gets a verdict, judged by the rule fixed in §4 before scoring: resolved, not resolved (with the minimum detectable difference), or falsified.
- Every number is reproducible from the scripts.

## 2. Fixed settings (unchanged from Gemini)

- **Simulator:** Gemini's `track12c_fwd_3d_lef.exe` (Windows build; reproduces seed 601 byte for byte).
- **Per run:** 16 replicas × 200 samples, `--burnin 25000 --sweeps 2500`, exact Z2.
- **Models (`L = 46.8`):** `B_hk p=1` κ26, `B_hk^2` κ26, `B_smooth` κ32, `B_smooth` κ26, `B_hk_no38` κ26.
- **Static denominators (`L = 18`):** `B_hk p=1` κ1.5, `B_hk^2` κ0.75.
- **Scoring:** CtrA 3h vs 0h, seven regularisers, the same scoring code as `score_reseeds_20261127.py`.
- **Not changed:** no change to the simulator, parameters, regularisers or the data.

## 3. Hypotheses

| | Hypothesis | Test | Prediction if true | Falsified / not supported if |
|---|---|---|---|---|
| **H1** | `B_hk^2` localizes more than `B_hk p=1` at equal κ (`z_R − z_L`, `p_R`, `R_arm`) | 16 runs each; run-level Welch on run means, plus a mixed model (replica nested in run) | Diff ≈ +1.0 lu, run-level p < 0.05 after Holm | 95% CI of the diff includes 0 |
| **H2** | Runs add no variance beyond the replicas (independence) | Pooled one-way ANOVA on all new run sets | F ≈ 1 | p < 0.01 pooled. Then the run-level test is the valid one and the pooled tests in §7 are withdrawn |
| **H3** | The 3D cliff drop is set by barrier mass at bin 38, not by cooperativity as such | (a) dose series `B_hk^p`, p = 1, 1.5, 2, 2.5, 3, at κ26 against a common static denominator, plus `B_hk^2` with bin 38 removed; (b) relation of the drop to bin-38 barrier share across all models | Drop monotone in bin-38 share; the 4-seed order already fits (`no38` 0.14 < κ26 0.28 < κ32 0.31 < `p=1` 0.39 < `p=2` 0.55, soft22 `w=0.04`) | Non-monotone in p, or models with similar bin-38 share differ beyond noise |
| **H4** | Mean per-run RMS is biased upward by sampling noise, which penalizes noisier models | Score maps pooled over n = 1, 2, 4, 8, 16 runs; regress score on 1/n | Pooled-map RMS < mean per-run RMS, gap ∝ 1/n; extrapolated (n → ∞) scores may reorder models | No 1/n trend |
| **H5** | No model is best on 81-blk (Gemini ranked them) | 16-run means and n → ∞ extrapolated scores, bootstrap over runs | Best − second unresolved; report the minimum detectable difference | A model resolved best in ≥ 5/7 regularisers after Holm |
| **H6** | `B_hk^2` is worse than both `B_smooth` models on SEC7 (resolved with 4 seeds) | Same 16 runs; no extra cost | Still resolved | Unresolved with 16 runs |

**Multiple comparisons:** Holm within each hypothesis family.

## 4. Decision rules (fixed before any new run is scored)

- **Unit:** the run. Score-level SE = SD across runs / √n. Localization uses a run-level Welch test; the mixed model is reported alongside.
- **Resolved:** Holm-adjusted p < 0.05 and 95% CI excluding 0.
- **Minimum detectable difference:** reported for every unresolved contrast (80% power, α = 0.05).
- **Power for H1 at 16 runs:** with the observed run SD (about 0.5–0.8 lu), a true difference of 0.5 lu is detected about 80% of the time, and 1.0 lu almost always.
- **Reproduction checks:**
  - seed 601 must reproduce byte for byte;
  - the 210 stored values are asserted again.

## 5. Runs and cost

The cost is measured: about 3.2 minutes per run locally (16 OpenMP threads of 24, Gemini's binary), from the 28 Nov runs.

| Tier | Runs | Purpose | Time (local, sequential) | Needs |
|---|---|---|---|---|
| A | 12 new seeds × 7 existing run types = 84 | H1, H2, H4, H5, H6 | ~4.5 h | yes |
| B | p = 1.5, 2.5, 3, plus Gemini's `B_hk_p2p0_no38` (p = 2 with bin 38 removed) × 8 seeds = 32. All at κ26, scored against `static_p1`. Barrier files from Gemini's `phase13_engine.build_phase13_barrier_fields` (sum-normalised to `sum(B_hk)`), unchanged | H3a, plus a within-family bin-38 knockout | ~1.7 h | yes |
| C (optional) | 2 new barrier profiles × 8 seeds = 16: `B_hk p=1` with bin 38 raised to its `p=2` value, and `B_smooth` + the same bin-38 spike | H3: separates bin-38 mass from profile shape | ~0.9 h | **New models**; explicit yes |

- **Disk:** about 6.6 MB per run, so ~0.8 GB for A+B.
- **Optional, Procida:** the same runs in parallel (job array) as a second, independent stratum. It is not mixed into the primary analysis; it re-tests cross-build equivalence with more power.

## 6. Failure modes and checks

- **Hard regularisers:** SD heterogeneity (max/min up to 19) makes pooled rules rough there. Report per-model SDs and use Welch-type contrasts.
- **H4 extrapolation:** it assumes noise is independent across runs, which H2 tests. If H2 fails, H4 is reported as descriptive only.
- **H3 confound:** the dose series changes the whole profile, not only bin 38, so H3a alone cannot separate mass from shape. Tier C exists for that.
- **The PC must stay awake** for about 6 h; I can request keep-awake.
- **Disk location:** new runs would go outside OneDrive (proposed `C:\Users\petko\sim_runs\phase13_campaign_20261205\`) to avoid syncing ~0.8 GB. Only scores, scripts and JSON go into the project folder.

## 7. Not in scope

- No change to Gemini's simulator, κ calibration, L, J_load, regularisers or data.
- No sym or DnaA runs.
- No new models unless Tier C is approved.
- Doc wording (§7/§9, Phase 13 item 7) is updated only after the runs, from the 16-run result.

## 8. Approval and operational rules (written 5 Dec 2026, after approval, before any new run was scored)

The user approved Tiers A + B on 5 Dec 2026. Tier C is not run. Procida is not used.

### 8.1 Runs

- **Folder:** `C:\Users\petko\sim_runs\phase13_campaign_20261205\`. It holds byte-identical copies of the exe (sha256 `4de35553…c520`) and of every input file.
- **Order:** `runlist_campaign.tsv` has 117 rows.
  - Row 1 reruns seed 601. The runner stops unless all four contact maps and the replica table are byte-identical to Gemini's `f13_ks020_L46p8_z2`.
  - The remaining rows run round-robin, so a partial campaign stays balanced:
    - rounds 1–8 run all 11 types;
    - rounds 9–12 run only the 7 Tier A types.
- **Seeds:** p1 81xx, p2 82xx, κ32 83xx, κ26 84xx, no38 85xx, `static_p1` 86xx, `static_p2` 87xx, p1.5 88xx, p2.5 89xx, p3 90xx, p2-no38 91xx, with xx = round (01–12).
- **Run index per type:** 0 = Gemini's original, 1–3 = the 28 Nov reseeds, 4–15 = campaign rounds 1–12.
- **Tier B:** campaign round j is paired with `static_p1` round j.

### 8.2 Tests (all hypotheses)

- **Unit:** the run.
- **Contrast test:** Welch t-test on per-run values (scores or run means).
  - This ignores the shared static denominator, so it is conservative for pairs with the same denominator. A paired t-test is reported alongside for those pairs.
- **Resolved:** Holm-adjusted p < 0.05 within the family stated below, and the unadjusted Welch 95% CI excludes 0.
- **Minimum detectable difference (MDD):** (t₀.₉₇₅,df + t₀.₈₀,df) · SE, at 80% power with two-sided unadjusted α = 0.05.
- **Score pairing:** elongated run i is paired with static run i of its denominator.
  - The denominator is `static_p2` for `B_hk^2` in H4–H6, and `static_p1` otherwise.
  - In H3, every model uses `static_p1`. For `B_hk^2` this is a new scoring of the same runs.

### 8.3 Per-hypothesis rules

- **H1** (family: `z_R − z_L`, `p_R`, `R_arm 110–125`; Holm over 3):
  - **Test:** contrast `B_hk^2 − B_hk p=1` on 16 run means each.
  - **Supported** if `z_R − z_L` is resolved and positive. Otherwise not supported.
  - **Mixed model:** a balanced nested ANOVA (replica within run within model). Its model-effect F test equals Student's t on run means. Variance components σ²_run and σ²_rep come from ANOVA estimators.
  - **Secondary:** the same test on the 12 new runs only.
- **H2** (family: the same 3 columns; Holm over 3):
  - **Test:** pooled one-way ANOVA, run as group, on the new runs only. That is 11 sets: 12 runs per Tier A type and 8 per Tier B type.
  - **F** = (Σ SS_between / Σ df_between) / (Σ SS_within / Σ df_within).
  - **Falsified** if any column has Holm p < 0.01. In that case, pooled-replica tests are withdrawn and the run-level tests stand.
  - **Descriptive only:** per-set F, and the same test on all 16 runs.
- **H3** (cliff drop; all 7 regularisers; all models vs `static_p1`), in three parts:
  - **(a) Dose series.** Models p = 1 (16 runs), 1.5 (8), 2 (16), 2.5 (8), 3 (8).
    - Trend: Spearman ρ of per-run cliff drop vs p, Holm over 7 regularisers.
    - Reversal: a resolved negative difference between adjacent p, Holm over 4 pairs × 7 = 28.
    - (a) **supports** if ρ > 0 is resolved in ≥ 5/7 regularisers and no regulariser has a reversal. It **falsifies** if a reversal occurs in ≥ 5/7.
  - **(b) Knockout fraction** f = (d_p2 − d_p2no38) / (d_p2 − d_no38): the share of `B_hk^2`'s excess over `B_hk_no38` that removing bin 38 takes away.
    - 95% CI from a run bootstrap (10,000 resamples within each model, rng seed 20261205).
    - (b) **supports** if the CI lower bound is > 0.5 in ≥ 5/7 regularisers, and **falsifies** if the upper bound is < 0.5 in ≥ 5/7.
  - **(c) Similar-share models.** These are the models with bin-38 share < 0.01: `B_hk_no38` (0), `B_hk_p2p0_no38` (0) and `B_smooth` κ26 (0.0043). Shares are in `results/barrier_bin38_share.json`.
    - Pairwise Welch, Holm over 3 pairs × 7 = 21.
    - (c) **falsifies** if any pair is resolved in ≥ 5/7 regularisers. It **supports** if no pair is resolved in any regulariser.
  - **Overall:** H3 is supported only if all of (a)–(c) support. It is falsified if any part falsifies. Otherwise it is not resolved.
  - **Recorded before scoring:** on the existing four runs, `B_smooth` κ26 and `B_hk_no38` already differ, with drop 0.28 vs 0.14 (soft22 `w=0.04`, z = 4.0). Part (c) is therefore expected to falsify H3 as worded in §3.
    - The §3 claim that "the 4-seed order already fits" compared the ordering only, not the bin-38 shares.
    - `B_smooth` puts almost nothing at bin 38 but has more total mass than `B_hk_no38` (10.28 vs 7.87).
    - Parts (a) and (b), the within-family test, stand on their own.
- **H4** (Tier A models; 6 RMS metrics × 7 regularisers = 42 cells per model, 210 over the 5 models [count corrected 6 Dec]):
  - **Pooled maps:** n = 1, 2, 4, 8, 16, from disjoint consecutive index blocks with elongated and static blocks matched.
    - The raw maps are averaged.
    - The hard pseudo-count is ε/(n·3200), which is Gemini's ε/n_configs with the pooled number of configurations.
  - **Fit:** RMS² = a + c/n by least squares over the 31 subset scores.
    - The brief said "score on 1/n". RMS² is the form that is linear in 1/n when the noise is independent.
  - **Supported** if c > 0 has a 95% CI excluding 0 in ≥ 50% of cells.
  - **Reported:** the extrapolated score √max(a, 0), and every best-model change between the n = 1 mean ranking and the extrapolated ranking.
- **H5** (`grid81_rms`, 5 models, own denominators):
  - **Test:** best minus second by mean, Welch, Holm over 7 regularisers.
  - **Falsified** if the best model is resolved in ≥ 5/7. Otherwise supported, with the MDD reported.
- **H6** (`sec7_rms`, `B_hk^2 − B_smooth κ32` and `B_hk^2 − B_smooth κ26`, Holm over 14):
  - All 14 cells were resolved with 4 seeds.
  - **Holds** if ≥ 12/14 remain resolved and positive. Otherwise not supported.
- **Checks:**
  - the 210 stored 13C values are asserted again;
  - the seed-601 rerun must be byte-identical (checked by the runner) and its scores identical.
