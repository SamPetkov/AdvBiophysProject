# C1 spread sensitivity: does the 30-min result depend on the fork-spread model?

23 November 2026.
- **Go-ahead:** launched on the user's go-ahead of 23 Nov ("do next round whatever is good"), after the [round-4 review](CARBON_REVIEW_ROUND4_20261123.md).
- **Pre-declaration:** the brief and decision rules below were written, and the fork tables built, **before** any run was submitted.
- **Code:** `analysis/harju_code_c1_spread_sens_20261123/`.

## Why

C1 ([results](HARJU_CODE_C1_RESULTS_20261118.md), round 3) gave the authors' own inference the fork spread fitted to the Hi-C column sums:
- initiation N(12.2, 6.4²) min;
- fork speed 35.2 kb/min;
- fork SD across cells ≈ 220 kb.

**At 30 min** the inferred extension behind the fork collapsed: behind − far +1.9 to +3.9 pp, against +9.1 to +13.3 pp for the single-fork control.

**Matched gDNA** (GSE45966) gives a different spread, but that fit is window-dependent:

| gDNA fit window | Initiation | Speed | Fork SD | Initiated at 30 min |
|---|---|---|---|---|
| 30/45/60 min | N(20.8, 11.0²) min | 43 kb/min | ≈ 355 kb | ~80 % |
| 10–75 min | N(8.4, 10.5²) min | 31 kb/min | | |

**Gemini's runs with a gDNA spread** kept part of the 30-min extension (+8.3 vs +10.0 pp real), but they had not settled and used an unvalidated input. This round asks the question with our validated C1 harness.

## Question

With the C1 protocol unchanged, does the 30-min collapse of the extension behind the fork survive when the fork spread comes from the matched gDNA instead of the Hi-C column sums?

## Runs

**Protocol:** identical to C1 round 3 (`*__sep` runs).
- **Code:** the authors' `ChromMaxEnt4D` with the C1 per-thread fork edits (`c1_make.py`, unchanged).
- **Starting energies:** warm start from the authors' energies (30 min: iteration 100; 45 min: iteration 47).
- **Learning:**
  - Hi-C learning rate 0.05, constant;
  - ori-separation learning 0.5 towards the microscopy targets (0.791 / 0.852), averaged over replicated threads.
- **Sampling:** 1e9-move burn-in, then **160 rounds** × 2e7 moves.
- **Target:** the real SI §2.1 maps, unchanged.

**Fork tables** use the C1 conventions: 30 thread quantiles, 10-kb rounding, forks under 20 kb set to 0, threads with a fork listed first.

| Run | Spread model | Replicating threads | Mean fork | Fork SD |
|---|---|---|---|---|
| `gdna_30__sep` | gDNA fit, 30/45/60 min: m 20.75, sd 11.04, v 43.1 | 24 / 30 | 564 kb | 355 kb |
| `gdnac_30__sep` | Same, replicating threads shifted to the authors' fork (as C1's `spreadc`) | 24 / 30 | 734 kb | 355 kb |
| `gdnaw_30__sep` | gDNA fit, 10–75 min window: m 8.36, sd 10.53, v 31.0 | 29 / 30 | 696 kb | 298 kb |
| `gdna_45__sep` | gDNA fit, 30/45/60 min | 30 / 30 | 1044 kb | 462 kb |

**Controls**, existing from C1 round 3: `theirs_30__sep`, `spreadc_30__sep`, `mixc_30__sep`, `theirs_45__sep`, `spread_45__sep`.

**Copy-number consistency** (`results/prepare.json`): the RMS of each table's implied copy-number profile against the 30-min Hi-C column-sum ratio is:
- gDNA tables: 0.122 / 0.132 / 0.176;
- C1's `spreadc_30`: 0.203;
- single fork: 0.260.

So the gDNA tables are no less consistent with the inference's input marginals than C1's table.

## Readout and decision rules (declared before the runs)

**Readout:** the C1 readout.
- Fork-registered per thread, relative to the deposited t = 0 ensemble.
- 40-kb bands: near 25–105 kb ahead, far 195–305 kb ahead, behind 40–300 kb behind.
- Two 20-round windows (last 40 rounds).

**Settled** (round-3 criterion): over the last 40 rounds, the fit slope is below 0.001 per round, and the two windows agree within 2 pp on the 40-kb contrasts.

**Decision** at 30 min, 40 kb. The quantity is behind − far, averaged over both arms and both windows.

| Outcome | Rule |
|---|---|
| **Robust** | Every settled gDNA run is ≤ +5 pp. C1's 30-min conclusion holds across spread models |
| **Spread-dependent** | Any settled gDNA run is ≥ +8 pp. The 30-min conclusion depends on the spread model and is reported as such |
| **Partial** | Anything else. The numbers are reported |
| **Inconclusive** | A run that does not settle. Reported, not used for the decision |

**Also reported:**
- near − far;
- the near-diagonal fit (RMS log error, mean of the last 40 rounds) against the controls;
- the 45-min run against `spread_45__sep`. That run is a check, not part of the decision.

**Not in scope:**
- changing the input maps (no "gDNA-ICE");
- 10 and 60 min;
- the C2 cold-start protocol;
- seed replicates.

**Cost:** 4 runs, about 3 h each, in parallel on idle Procida nodes.

## Results (24 Nov; jobs 69283–69286 and 69293, about 2.2 h each)

**Data and code:** `results/c1s_readout.json`, `results/compare.json` (`compare.py` applies the rules above).

**Settled column:** the round-3 rule, strict. Under the same rule, the round-3 controls mostly fail too (e.g. `theirs_30__sep` by 0.1 pp).

**40-kb contrasts, pp: last window (previous window), right / left.** The "mean" column averages behind − far over both arms and both windows.

| Run | Rounds | Fit (last 40) | Window diff | Settled | Near − far | Behind − far | Mean |
|---|---|---|---|---|---|---|---|
| `theirs_30__sep` (C1 control) | 160* | 0.084 | 2.1 | no | −0.0 (+1.8) / −2.3 (−3.3) | +11.2 (+13.3) / +9.8 (+9.1) | **+10.8** |
| `spreadc_30__sep` (C1, Hi-C spread) | 160* | 0.169 | 2.9 | no | +1.3 (−0.2) / +0.5 (−2.3) | +2.8 (+3.9) / +2.5 (+2.9) | **+3.0** |
| `gdnac_30__sep` | 160 | 0.219 | 2.0 | **yes** | −2.4 (−0.4) / −1.2 (−2.8) | +2.6 (+3.2) / +3.3 (+2.2) | **+2.8** |
| `gdnaw_30__sep` | 160 | 0.200 | 1.7 | **yes** | −1.1 (+0.6) / +0.0 (−0.6) | +2.8 (+2.3) / +4.8 (+3.9) | **+3.4** |
| `gdna_30__sep` | 160 | 0.224 (slope −0.0017) | 5.7 | no | −0.6 (−1.2) / −0.1 (−0.8) | +8.8 (+6.7) / +13.6 (+7.9) | **+9.2** |
| `gdna_30__sepcont` (+80 rounds) | 240 | 0.209 (slope −0.0020) | 2.4 | no | −2.1 (+0.3) / −2.5 (−1.4) | +6.7 (+7.3) / +9.9 (+12.0) | **+9.0** |
| `theirs_45__sep` (C1 control) | 160* | 0.155 | 3.7 | no | −3.0 (−6.6) / −4.3 (−5.2) | +5.7 (+4.1) / +6.1 (+5.9) | +5.4 |
| `spread_45__sep` (C1) | 160* | 0.198 | 1.1 | yes | −1.3 (−1.6) / −0.5 (−1.1) | −2.5 (−2.8) / −2.7 (−3.7) | −2.9 |
| `gdna_45__sep` | 160 | 0.222 | 2.5 | no | +1.8 (−0.7) / +0.5 (−0.6) | −1.0 (−1.7) / −1.3 (−0.9) | −1.2 |

\* For the C1 round-3 runs: 80 rounds without separation learning, then 80 with it.

**Ori separation** reached its target in every run: 0.79 at 30 min, 0.85 at 45 min.

**The continuation** (`continue.sh`) was declared **after** the first readout. It is judged by the same rule and replaces `gdna_30__sep` in the decision.

### Decision (pre-declared rule)

- **"Robust."** Both settled 30-min gDNA runs are at ≤ +5 pp:
  - `gdnac_30`: gDNA width, centred on the authors' fork: +2.8;
  - `gdnaw_30`: 10–75-min gDNA fit, mean fork 696 kb: +3.4.
- **The rule leaves one run out as inconclusive:** `gdna_30`, the uncentred gDNA spread (mean fork 564 kb, 6 of 30 threads unreplicated).
  - After 240 rounds it still has not settled: the fit is still falling, and the windows differ by 2.4 pp.
  - Its value is stable at **+9 pp**, close to the single-fork control.
  - This reproduces Gemini's Track B number (+8.3 pp).

### What this means

1. **C1's 30-min collapse holds when the fork spread is centred near the Hi-C copy-number step.** This holds:
   - for widths from 220 kb (Hi-C) to 355 kb (gDNA);
   - with up to 20 % of threads unreplicated.
2. **The collapse does not hold when the forks sit where the gDNA fit puts them**, about 170 kb nearer ori.
   - There the extension behind stays at about +9 pp. That run has not settled.
   - The two data sources disagree on the fork position by exactly this amount. The disagreement comes from the ori-to-ter gradient between the t = 0 Hi-C sample and the later samples ([round-4 review](CARBON_REVIEW_ROUND4_20261123.md)). So the 30-min result is **conditional on fork position**, which the data do not settle.
3. **Where the +9 pp comes from** (descriptive, not pre-declared):

   | Run | Threads with fork < 600 kb | Threads with fork ≥ 600 kb |
   |---|---|---|
   | `gdna_30__sepcont` | +15.8 pp (n = 13) | −1.4 pp (n = 10) |
   | `gdnac_30` | +10.3 pp (n = 10) | −2.3 pp (n = 14) |
   | `gdnaw_30` | +11.3 pp (n = 11) | −0.8 pp (n = 18) |

   - In every variant the extension behind comes **only from threads with short replicated arms**, where the 40–300-kb "behind" band reaches the ori region.
   - The uncentred spread has the most such threads, which is why its thread average stays high.
   - We **believe, but did not test here**, that this is the imposed ori separation (0.79 of cell length) stretching a short replicated region. That is the mechanism of the 10-min extension (audit 7g).
   - Gemini's no-separation ablation is consistent with this. It is not validated: ori separation collapsed to 0.05.
   - Either way, the residual is not a fork-local signal: threads with long arms show none.
4. **At 45 min** the gDNA spread also removes the extension behind (−1.2 pp two-window unpaired, against +5.4 for the single fork; on the last window, paired within-thread `behind − far` over the `n = 27` threads carrying both bands is `−0.12 pp` [`+0.30 / −0.53` R/L] vs `−1.16 pp` unpaired across `n_beh = 29` and `n_far = 28`, because `1` thread lacks `behind` and `2` lack `far`; on 30-min runs the unpaired-vs-paired difference is `≤ 0.22 pp`), consistent with C1.
5. **Fit cost:** every gDNA-spread run fits the Hi-C less well (0.20–0.22) than C1's Hi-C spread (0.17), and much less well than the single fork (0.08).

### Not done

- seed replicates;
- a test of the ori-separation explanation for the short-arm threads (the same runs with separation learning off would be the next step);
- 10 and 60 min;
- deciding which fork position (Hi-C or gDNA) is right. That needs the t = 0 Hi-C sample issue resolved.

## Follow-up: does the imposed ori separation cause the short-arm extension?

**Declared 24 Nov, before the runs.** The user approved the test ("Yes, test it").

**Hypothesis H.** In threads whose fork is under 600 kb, the inferred extension behind the fork comes from the imposed ori separation (about 0.79 of cell length) stretching a short replicated region. This is the 10-min mechanism of audit 7g.

**Why not "learning off".** The fixed warm-start separation energy (−1.042) already gives ori separation 0.75–0.81 (C1 rounds 1–2), so switching learning off would barely change the constraint. The manipulation is therefore the separation energy itself.

**Setup.** Learning off (`C1_SEP_LR` unset), so the separation energy stays at the value set below. Everything else is as above:
- warm start from the authors' 30-min energies;
- Hi-C learning 0.05, constant;
- 1e9-move burn-in, 160 rounds × 2e7 moves.

| Run | Forks | Separation energy | Role |
|---|---|---|---|
| `gdna_30__sep0` | uncentred gDNA spread | 0 | constraint removed |
| `gdna_30__seph` | uncentred gDNA spread | −0.521 (half) | dose |
| `theirs_30__sep0` | authors' single fork (730 kb) | 0 | specificity control |

**References** (full separation):
- `gdna_30__sepcont`: ori separation 0.79; behind − far +9.0 overall, +15.8 in threads with forks < 600 kb, −1.4 in the others.
- `theirs_30` (C1, fixed −1.042): ori separation 0.81; +11.5.

**Predictions under H** (40 kb behind − far; threads averaged over both arms and both windows):

| | Prediction |
|---|---|
| **P1** | In `gdna_30__sep0`, the short-arm threads (fork < 600 kb) lose at least 60 % of their +15.8 pp, i.e. they fall to ≤ +6.3 pp |
| **P2** (specificity) | `theirs_30__sep0` keeps at least 70 % of its +11.5 pp (≥ +8.0 pp). Its behind band (430–690 kb from ori) does not reach the ori region |
| **P3** (descriptive) | `gdna_30__seph` falls between the two, in both ori separation and short-arm extension |

**Verdicts:**

| Verdict | Condition |
|---|---|
| **H supported** | P1 and P2 both hold |
| **H rejected** | Short-arm threads in `gdna_30__sep0` stay ≥ +10 pp |
| **Non-specific** | P1 holds but P2 fails: removing the separation changes everything, so the test cannot attribute the effect |
| **Otherwise** | Partial |

**Caveat.** C0 showed that with fixed Hi-C energies, removing the separation energy collapses the sisters. Here the Hi-C energies are learned and can adapt, but fit and settling are reported.

### Results (24 Nov)

All three runs completed 160 rounds on Procida (jobs 69299–69301). Script: `septest.py`, output `results/septest.json`.

**Verdict by the pre-declared rules: H supported.** P1 and P2 both hold.

| Run | Separation energy | Ori separation (last 40 rounds) | Behind − far, both windows | Last window: all threads | Fork < 600 kb | Fork ≥ 600 kb |
|---|---|---|---|---|---|---|
| `gdna_30__sepcont` (reference) | −1.042, learned | 0.79 | +9.0 | +8.3 (n = 23) | +15.8 (n = 13) | −1.4 (n = 10) |
| `gdna_30__seph` | −0.521 | 0.33 | +1.0 | +2.2 | +4.4 | −0.5 |
| `gdna_30__sep0` | 0 | 0.08 | −0.3 | −1.1 | **+2.1** | −5.2 |
| `theirs_30` (C1 reference) | −1.042 | 0.81 | +11.5 | +11.7 (n = 30) | — | +11.7 |
| `theirs_30__sep0` | 0 | 0.10 | **+11.4** | +11.4 (n = 30) | — | +11.4 |

All values in pp, 40 kb, averaged over both arms.

- **P1: holds.** Short-arm threads in `gdna_30__sep0` give +2.1 pp (threshold ≤ +6.3), down 87 % from +15.8.
- **P2: holds.** `theirs_30__sep0` keeps +11.4 pp (threshold ≥ +8.0), 99 % of +11.5.
- **P3: holds (descriptive).** Half the separation energy gives intermediate values for both ori separation (0.33) and short-arm extension (+4.4).
- **Rejection condition** (short-arm ≥ +10): not met.

**Deviation from the declaration.** Per-thread values exist only for the last 20-round window. P1 therefore uses the last window, not the two-window average. The +15.8 reference was computed the same way. The run-level behind − far (both windows) is also near zero: −0.8 / +0.7 (right arm, last / previous window) and −1.8 / +0.9 (left arm).

**Fit and settling.**

| Run | Near-diagonal fit, last 40 rounds | Slope per round | Max window difference (pp) | Settled (round-3 criterion) | Full-map fit, last 40 rounds |
|---|---|---|---|---|---|
| `gdna_30__sepcont` | 0.209 | −0.0020 | 2.4 | no | 0.224 |
| `gdna_30__seph` | 0.190 | +0.0006 | 4.0 | no | 0.244 |
| `gdna_30__sep0` | 0.184 | +0.0001 | 3.4 | no | 0.321 |
| `theirs_30` | 0.067 | +0.0013 | 0.7 | no (slope) | 0.204 |
| `theirs_30__sep0` | 0.056 | +0.0002 | 1.3 | yes | 0.342 |

- In `gdna_30__sep0` the window differences that fail the criterion are in near − far (+0.9 vs +3.6 right, +0.1 vs +3.5 left), not in behind − far.
- Removing the separation slightly improves the near-diagonal fit, but makes the full-map fit much worse: 0.30–0.34 against 0.20–0.22 with separation. It was still falling over the last 40 rounds (−0.0006 and −0.0009 per round).
- An ori separation of 0.08–0.10 contradicts the imaging target (0.79). The zero-separation runs are a diagnostic manipulation, not a candidate model.

**What this means.**
- **Verified (one seed per run):** with forks placed where the matched gDNA puts them, the +9 pp extension behind the fork at 30 min comes from threads whose fork is under 600 kb. It disappears when the imposed ori separation is removed. (A graded response to half the separation did not reproduce cleanly across seeds; see Seed results.)
- **Verified:** the authors' single-fork configuration keeps its extension behind without the ori separation.
- **Believed (interpretation):** the residual +9 pp is the audit-7g mechanism: pulling the two sister oris apart stretches a short replicated region. It is not a fork-local signal the inference extracts from the Hi-C. Together with the settled centred runs (+2.8 and +3.4 pp), no gDNA-based fork placement tested here supports a large (≥ +8 pp) Hi-C-derived extension behind the fork at 30 min.
- **Open:** where the single-fork extension behind comes from, since it does not depend on the separation. Fork-spread averaging (7b) accounts for part of it: 20–70 % of the extension behind in C2, about 0.93 of the behind − far contact anomaly in the contact-space test. Seed replicates have not been run.

### Seed replicates (declared 24 Nov, before submission)

The user asked for seed replicates of the three test runs ("Yes, run seeds").

**How seeds work in the authors' code.** `main.cpp` seeds thread *i*'s generator with the start time in seconds plus *i*, across 30 threads. Runs that start less than 30 s apart therefore share generator streams, offset by thread. The three first-seed runs started 5–6 s apart (09:34:45, :51 and :56), so their streams overlap. They are different configurations, so this does not invalidate any single run, but their noise is not fully independent.

**Runs.** Two new seeds for each test run, `_s2` and `_s3`:
- `gdna_30__sep0`;
- `gdna_30__seph`;
- `theirs_30__sep0`.

The configuration is identical to the first seed. Only the start time changes. Starts are staggered at least 45 s apart through a lock in the job script, and each start time is logged in `~/harju_c1s/seedlog.txt`. The code is not modified.

**Rule.** P1, P2 and P3 are as above, with the same thresholds, applied to each new seed:

| Verdict | Condition |
|---|---|
| **Reproduced** | P1 holds in both new `gdna_30__sep0` seeds, and P2 holds in both new `theirs_30__sep0` seeds |
| **Not reproduced** | Any new `gdna_30__sep0` seed has short-arm threads ≥ +10 pp, or any new `theirs_30__sep0` seed falls below +8.0 pp |
| **Mixed** | Otherwise |

- For each run, the mean and SD over the three seeds is reported, along with ori separation, fit and settling.
- The full-separation references (`gdna_30__sepcont`, `theirs_30`) stay single-seed. This round does not test their reproducibility.

Script: `septest_seeds.py`, output `results/septest_seeds.json`.

#### Seed results (24 Nov)

All six jobs (69316–69321) completed 160 rounds. Logged start times are 48–3565 s apart, so no generator streams overlap. Output: `results/septest_seeds.json`.

**Verdict by the pre-declared rule: reproduced.** P1 and P2 hold in both new seeds.

| Run | Seed | Ori separation | Short-arm threads (< 600 kb) | Long-arm threads (≥ 600 kb) | Behind − far, both windows | Max window difference (pp) | Settled |
|---|---|---|---|---|---|---|---|
| `gdna_30__sep0` | 1 | 0.077 | +2.1 | −5.2 | −0.3 | 3.4 | no |
| | 2 | 0.076 | +2.2 | −1.3 | +0.1 | 1.8 | yes |
| | 3 | 0.070 | +1.2 | −2.1 | −0.2 | 2.6 | no |
| `gdna_30__seph` | 1 | 0.330 | +4.4 | −0.5 | +1.0 | 4.0 | no |
| | 2 | 0.283 | +5.2 | −1.9 | +1.2 | 1.9 | yes |
| | 3 | 0.350 | +0.7 | −2.7 | +0.0 | 4.7 | no |
| `theirs_30__sep0` | 1 | 0.097 | — | +11.4 | +11.4 | 1.3 | yes |
| | 2 | 0.116 | — | +11.8 | +12.1 | 3.5 | no |
| | 3 | 0.092 | — | +11.8 | +11.7 | 2.8 | no |

Values are in pp, 40 kb, mean of both arms. Thread groups use the last window only (13 short-arm threads).

**Mean ± SD over the three seeds:**
- `gdna_30__sep0` short-arm threads: +1.8 ± 0.6 pp (P1 threshold ≤ +6.3; reference with full separation +15.8).
- `gdna_30__seph` short-arm threads: +3.4 ± 2.4 pp.
- `theirs_30__sep0`: +11.7 ± 0.3 pp (P2 threshold ≥ +8.0; reference with full separation +11.5).

**Checks:**
- **P1:** holds in all three seeds.
- **P2:** holds in all three seeds.
- **Rejection condition** (short-arm ≥ +10): not met in any seed.
- **P3** (descriptive): holds in seeds 1 and 2. In seed 3, half separation gives +0.7, below the zero-separation +1.2. Across seeds, half separation is on average between the two, but its seed spread (±2.4) is about as large as its gap from zero separation (+1.6).

**Fit.**
- Near-diagonal fit, last 40 rounds: 0.18–0.19 (gDNA) and 0.06 (single fork) in every seed.
- Full-map fit without separation: 0.33–0.37 (gDNA) and 0.30–0.35 (single fork), against 0.20–0.22 with separation. The zero-separation runs remain a diagnostic, not a model.

**What this adds.**
- **Verified across three seeds:** the result is not a seed artefact.
  - With the uncentred gDNA forks and no separation, the short-arm extension is +1.2 to +2.2 pp in every seed.
  - The single-fork control keeps +11.4 to +12.1 pp in every seed.
- **Not tested:** the full-separation references (+15.8 and +11.5) remain single-seed.
- **Not resolved:** whether half separation gives a graded dose response. Seed noise is too large to separate it from zero separation.

### Seed replicates of the full-separation references (declared 24 Nov, before submission)

The user asked to run these too ("yes try them").

**Runs.** Two new seeds (`_s2`, `_s3`) of each reference, each with its exact original protocol:

| Replicate | Original | Protocol |
|---|---|---|
| `gdna_30__sep_sN`, then `gdna_30__sepcont_sN` | `gdna_30__sep` → `gdna_30__sepcont` | Stage 1 as `submit.sh`: separation learning 0.5, 160 rounds × 2e7, 1e9 burn-in. Stage 2 as `continue.sh`: 80 rounds from stage-1 iteration 159, 1e7 burn-in. Stage 2 starts automatically when stage 1 succeeds |
| `theirs_30__ref_sN` | `theirs_30` (C1 round 1) | As `c1_submit.sh`: separation energy fixed at −1.042, 80 rounds × 4e6 moves, sqrt schedule, 1e9 burn-in |

- Starts are staggered at least 45 s apart and logged, as for the test seeds.
- Runs go to `~/harju_c1s/runs_ref`, with a separate readout (`results/c1s_ref_readout.json`).

**Already known before these runs.** In the original chain, the 160-round stage gave +21.8 pp in the short-arm threads (n = 13), and the continuation gave +15.8. The 160-round stage is the one with the same length as the zero-separation test runs, so it is reported alongside.

**Rule.** The test is recomputed with three-seed reference means, keeping the declared fractions:

| Check | Condition |
|---|---|
| **P1′** | The three-seed mean of `gdna_30__sep0` short-arm threads (+1.8) ≤ 0.4 × the three-seed mean of `gdna_30__sepcont` short-arm threads |
| **P2′** | The three-seed mean of `theirs_30__sep0` (+11.7) ≥ 0.7 × the three-seed mean of `theirs_30` |

| Verdict | Condition |
|---|---|
| **H supported with three-seed references** | P1′ and P2′ |
| **Effect not established** | P1′ fails |
| **Non-specific** | P2′ fails and P1′ holds |

Also reported:
- whether each new continuation seed's short-arm value is ≥ +10 pp;
- per-seed values, mean and SD for both gDNA stages and the single fork;
- ori separation, fit and settling.

Script: `septest_refs.py`, output `results/septest_refs.json`.

#### Reference seed results (24 Nov)

All six jobs (69384–69389) completed on Procida:
- stage 1: 160 rounds;
- continuation: 80 rounds;
- single fork: 81 rounds, as the C1 original.

Logged start times are at least 45 s apart (seeds use start-time seconds + thread index 0–29), so no generator streams overlap. The readout ran on Procida after the last job; output `results/c1s_ref_readout.json`, applied by `septest_refs.py` → `results/septest_refs.json`.

**Verdict by the pre-declared rule: H supported with three-seed references.** P1′ and P2′ both hold.

| Run | Seed | Rounds | Ori separation | Short-arm threads (< 600 kb) | Long-arm threads (≥ 600 kb) | Behind − far, both windows | Max window difference (pp) | Settled |
|---|---|---|---|---|---|---|---|---|
| `gdna_30__sep` (stage 1) | 1 | 160 | 0.791 | +21.8 | −2.8 | +9.2 | 5.7 | no |
| | 2 | 160 | 0.789 | +15.6 | +0.2 | +9.6 | 4.3 | no |
| | 3 | 160 | 0.792 | +21.1 | −0.7 | +10.5 | 2.0 | yes |
| `gdna_30__sepcont` (continuation) | 1 | 80 | 0.792 | +15.8 | −1.4 | +9.0 | 2.4 | no |
| | 2 | 80 | 0.788 | +17.2 | −2.8 | +8.9 | 1.2 | yes |
| | 3 | 80 | 0.793 | +19.0 | −2.7 | +10.0 | 2.5 | no |
| `theirs_30` (C1 round 1) | 1 | 81 | 0.807 | — | +11.7 | +11.5 | 0.7 | no (slope) |
| | 2 | 81 | 0.793 | — | +11.0 | +12.2 | 2.7 | no |
| | 3 | 81 | 0.797 | — | +11.6 | +11.2 | 3.0 | no |

Values in pp, 40 kb, mean of both arms; thread groups use the last window only (13 short-arm threads). Seed 1 is the original run.

**Mean ± SD over three seeds:**

| Run | Short-arm threads | Behind − far, both windows |
|---|---|---|
| `gdna_30__sep` (stage 1) | +19.5 ± 3.4 | +9.8 ± 0.7 |
| `gdna_30__sepcont` (reference) | +17.3 ± 1.6 | +9.3 ± 0.6 |
| `gdna_30__sep0` | +1.8 ± 0.6 | −0.1 ± 0.2 |
| `theirs_30` (reference) | — | +11.6 ± 0.6 |
| `theirs_30__sep0` | — | +11.7 ± 0.3 |

**Checks:**
- **P1′: holds.** The zero-separation value is +1.8, against a threshold of 0.4 × 17.3 = +6.9, so 90 % of the short-arm extension is lost.
- **P2′: holds.** The single-fork control without separation keeps +11.7, against a threshold of 0.7 × 11.6 = +8.1, so it keeps 101 %.
- **Each new continuation seed's short-arm value ≥ +10:** yes, in both (+17.2 and +19.0).
- **Stage 1 vs zero separation, same length (160 rounds):** +19.5 ± 3.4 vs +1.8 ± 0.6.

**Fit** (last 40 rounds):

| Run | Near-diagonal fit | Full-map fit |
|---|---|---|
| `gdna_30__sep` | 0.224–0.230 | 0.246–0.254 |
| `gdna_30__sepcont` | 0.192–0.209 | 0.224–0.232 |
| `theirs_30` | 0.064–0.067 | 0.190–0.204 |

The two new `theirs_30` seeds fit as the original. Two of the six new gDNA runs meet the settling criterion (stage-1 seed 3 and continuation seed 2); the others fail on slope or window difference, as the originals did.

**What this adds:**
- **Verified across three seeds per run:** the full-separation references reproduce.
  - The single first seed was not an outlier: the gDNA short-arm value is +15.8 / +17.2 / +19.0, and the single fork is +11.5 / +12.2 / +11.2.
  - The test therefore holds with every reference value as a three-seed mean.
- **Still believed, not verified:** that the short-arm extension is the audit-7g stretching mechanism. The test shows dependence on the separation energy, not the geometric mechanism itself.
- **Unchanged:** the half-separation dose response is unresolved, and the single-fork extension behind remains unexplained by the separation.

## Mechanism check: are the short replicated arms stretched? (declared 25 Nov, before analysis)

The user asked to check further ("ok check try etc"). This check analyses existing runs only; no new simulations.

**Mechanism M** (audit 7g). The imposed ori separation (0.79 of cell length) pulls the two sister oris apart. Each sister's replicated arms run from its ori to the forks. When the replicated length is short, these arms must span that distance, so they are stretched, and the inference reports this as extension behind the fork.

The dependence on the separation energy is already established (three seeds per run). What is not yet shown is that the arms themselves are stretched, and that the stretch tracks the extension.

**Data.**
- Threads with forks in 80–580 kb: the 13 short-arm threads.
- Runs, three seeds each:
  - `gdna_30__sepcont` (full separation);
  - `gdna_30__sep0` (no separation);
  - `gdna_30__seph` and `gdna_30__sep` (descriptive);
  - `theirs_30` and `theirs_30__sep0` (single fork at 730 kb).
- Fork positions are identical across seeds, so per-thread values are averaged over the three seeds.

**A. Gradient**, from the per-thread 40-kb behind − far values already in the readouts:

| | Prediction under M |
|---|---|
| **A1** | In `gdna_30__sepcont`, the short-arm extension decreases with fork position: Spearman ρ(fork_kb, behind − far) ≤ −0.5 |
| **A2** | The drop from full to zero separation (`sepcont` − `sep0`) also decreases with fork position: ρ ≤ −0.5 |

**B. Geometry**, computed on Procida from the saved configurations of the last 20 rounds, reoriented as in the readout.

The **arm span** is the 3D distance between the ori bin and the fork bin along each sister's own chain, averaged over both sisters, both arms and all configurations. Its long-axis (z) component is reported too. The *span ratio* compares the same thread, and so the same genomic segment, between two runs.

| | Prediction under M |
|---|---|
| **B1** | Short-arm threads: mean span ratio `sepcont` / `sep0` ≥ 1.2, and larger than the mean ratio of the long-arm threads (fork ≥ 600 kb) |
| **B2** | Across short-arm threads, the span ratio correlates with the extension drop from A2: Spearman ρ ≥ +0.5 |
| **B3** (specificity) | The single fork's span ratio (`theirs_30` / `theirs_30__sep0`) is below the short-arm mean ratio |

**Verdicts:**

| Verdict | Condition |
|---|---|
| **M supported** | A1, A2, B1 and B2 all hold |
| **M not supported** | B1 fails: the arms are not stretched beyond the no-separation runs, so the extension is not an arm stretch |
| **Partial** | Otherwise |

Also reported (descriptive): `seph` and the 160-round stage, all 23 forked threads, and spans in the deposited t = 0 ensemble for the same segments.

**Caveat.** C0 showed that sisters collapse without separation when the Hi-C energies are fixed. Here they are learned, but a compacted `sep0` would inflate the span ratio. The t = 0 spans are reported so that this can be seen.

Scripts: `mech_gradient.py` (A) and `procida_scripts/arm_span.py` (B); outputs `results/mech_check.json` and `results/arm_span.json`.

### Mechanism check results (25 Nov)

Sources:
- Check A: `mech_gradient.py`, from the existing readouts.
- Check B: `procida_scripts/arm_span.py`, run on Procida over the last 20 rounds of all 18 runs (3 min), giving `results/arm_span.json`. `mech_gradient.py` then applies B1–B3.
- t = 0 spans: from the deposited ensemble (4000 configurations), in `results/arm_span_t0.json`.

All outputs are summarised in `results/mech_check.json`.

**Verdict by the pre-declared rules: M supported.** A1, A2, B1 and B2 hold; B3 holds as well.

| Check | Value | Threshold | Holds |
|---|---|---|---|
| A1: ρ(fork, extension), `sepcont` short-arm threads | −0.92 | ≤ −0.5 | yes |
| A2: ρ(fork, `sepcont` − `sep0`), short-arm threads | −0.95 | ≤ −0.5 | yes |
| B1: span ratio `sepcont` / `sep0`, short-arm mean | 2.25 (long-arm threads 1.13) | ≥ 1.2 and > long-arm | yes |
| B2: ρ(span ratio, extension drop), short-arm threads | +0.83 | ≥ +0.5 | yes |
| B3: single-fork span ratio (`theirs_30` / `theirs_30__sep0`) | 1.12 | < 2.25 | yes |

**Per thread** (mean of three seeds). Extension is 40-kb behind − far in pp. Arm span is ori-to-fork distance in lattice units.

| Fork (kb) | Extension, full sep. | Extension, no sep. | Span, full sep. | Span, half sep. | Span, no sep. | Span, t = 0 | Sister-ori distance, full sep. |
|---|---|---|---|---|---|---|---|
| 1415 | −10.0 | −12.1 | 12.5 | 11.2 | 14.5 | 11.3 | 24.5 |
| 975 | −2.9 | −4.9 | 12.4 | 11.7 | 11.4 | 8.3 | 24.5 |
| 725 | −1.4 | +3.2 | 12.4 | 10.8 | 10.0 | 6.6 | 24.4 |
| 585 | +8.7 | +5.0 | 12.3 | 8.9 | 9.0 | 5.8 | 24.2 |
| 465 | +9.1 | +1.2 | 12.2 | 7.2 | 7.0 | 4.9 | 24.3 |
| 345 | +12.8 | −0.0 | 12.0 | 5.4 | 4.8 | 4.3 | 23.8 |
| 265 | +20.1 | +3.6 | 11.7 | 4.6 | 4.1 | 3.8 | 23.3 |
| 225 | +27.8 | +2.9 | 11.9 | 4.7 | 4.0 | 3.6 | 23.7 |
| 175 | +41.0 | −1.9 | 10.1 | 3.8 | 3.1 | 3.3 | 20.0 |
| 135 | +20.8 | −4.2 | 7.7 | 3.9 | 3.0 | 3.2 | 15.2 |
| 85 | +42.5 | +0.7 | 6.3 | 3.3 | 2.9 | 2.8 | 12.6 |

All 23 forked threads are in `results/mech_check.json` and `results/arm_span.json`. Without separation, the sister-ori distance is 3–5 in every thread.

**Observations** (verified, within the model):
- **Fixed span with full separation.** Each sister's replicated arm spans 11.7–12.6 lattice units for every fork from 225 to 1415 kb.
  - That span is about half the sister-ori distance (23–25), so the forks sit midway between the separated oris.
  - The span is almost entirely along the long axis: for short-arm threads, the z ratio is 2.83.
- **Natural span without separation.** The span grows with replicated length: 2.9 at 85 kb, 14.5 at 1415 kb.
  - It is at or above the t = 0 span of the same segment, so the zero-separation runs are not compacted. The span ratio is not inflated by a sister collapse (the declared caveat).
- **Stretch factor for short arms.** A 225–585 kb arm is stretched 1.4–3.0× relative to zero separation (3.3× relative to t = 0 at 225 kb). The extension behind rises with that stretch.
- **Forks ≤ 175 kb.** The arms cannot reach mid-cell: span 6–10. The sister-ori separation target is not met in those threads (distance 13–20).
- **Half separation (`seph`).** Spans are intermediate, but its per-thread extension shows no fork gradient (ρ = +0.10). The dose question remains open.
- **Single fork (730 kb).** It is stretched only 1.12× by the separation, consistent with its extension behind not depending on it.

**What this means:**
- **Verified, within the model:** with gDNA-placed forks at 30 min, the extension behind short-arm forks is a stretch of the replicated arms between the separated sister oris and forks that sit midway between them.
  - This is the audit-7g mechanism, now shown geometrically and per thread, not only through the dependence on the separation energy.
- **Believed (reasoning, not tested):** the artefact arises because the authors' code applies one separation energy to every thread.
  - That energy is learned to the population-mean imaging target, so threads whose replicated region is short are pulled apart as far as the others.
  - In real cells, ori separation plausibly increases with replication progress. A single energy cannot represent that.
- **Not tested:**
  - whether a fork-coupled separation keeps the imaging target and removes the artefact;
  - whether any Hi-C-derived extension behind the fork remains at 30 min after that.

## Fork-coupled ori separation (declared 25 Nov, before submission)

The user approved the brief ("Yes, run it").

**Question.** If the ori separation depends on how far replication has gone, does any extension behind the fork remain at 30 min with the gDNA fork placement?

**Why.** The authors' code applies one separation energy to every thread (`energy_changes.h`, the separation term of `delta_E_other`). That energy is learned so that the mean over replicated threads reaches the imaging target, 0.791 of cell length. The mechanism check showed that this stretches short replicated arms between the separated oris.

**Model change.** This changes the authors' model; it is a diagnostic, not a proposed model of segregation.
- Each thread *l* gets a fixed factor *f_l*, read from `sep_factor.txt` in the run directory, that multiplies its separation energy.
- The separation energy is learned at rate 0.5, as in `gdna_30__sep`. The measured separation is averaged over replicated threads with *f_l* > 0 (all replicated threads when every *f_l* > 0, which is the current C1 averaging).
- Nothing else changes. With every *f_l* = 1, the build is arithmetically identical to the original, since x × 1.0 = x exactly.

| Variant | Factor *f_l* | Target averaged over |
|---|---|---|
| **V1** gated (`gdna_30__gate`) | 1 if fork ≥ 600 kb, else 0 | the 10 threads with forks ≥ 600 kb |
| **V2** graded (`gdna_30__grad`) | min(1, fork / 600 kb) | all 24 replicated threads, as now |

**Deviation from the brief, V1.** The brief said the target is averaged as now. For V1 that is unreachable. The 14 ungated replicated threads sit near 0.1 (as in `gdna_30__sep0`), which would require the 10 gated threads to reach (0.791 × 24 − 0.1 × 14) / 10 ≈ 1.76 cell lengths. V1 therefore averages over its gated threads, and its population mean separation will lie below 0.791; it is reported. V2 keeps the authors' averaging.

**Protocol.** Identical to `gdna_30__sep` → `gdna_30__sepcont`:
- forks: uncentred gDNA spread;
- warm start from the authors' 30-min energies (separation −1.042);
- Hi-C learning 0.05, constant;
- stage 1: 1e9-move burn-in, 160 rounds × 2e7 moves;
- stage 2: 80 rounds continued from stage-1 iteration 159, 1e7 burn-in;
- three seeds per variant: 12 jobs, with starts staggered at least 45 s apart and logged as before.

**Validation before submission.**
- Two short runs with a fixed seed (2 rounds): the original build, and the patched build with all factors set to 1.
- Their Energies, Contacts and separation files must be byte-identical.
- A V2-factor build must log its factors and give different output.
- If validation fails, nothing is submitted.

**Readout.** As before:
- per-thread values from the last 20-round window;
- the 13 short-arm threads (fork < 600 kb), 40-kb behind − far, mean of three seeds;
- the decision uses stage 2, as with `gdna_30__sepcont`.

**Per-variant verdict:**

| Verdict | Condition |
|---|---|
| **Artefact** | Target met (code-reported separation, last 40 rounds of stage 2, within 0.05 of 0.791), full-map fit ≤ 0.25 (same window), and short-arm ≤ +6 pp |
| **Hi-C component remains** | Target met, fit ≤ 0.25, short-arm ≥ +10 pp |
| **Intermediate** | Target met, fit ≤ 0.25, short-arm between +6 and +10 pp |
| **Inconclusive** | Target not met, or fit > 0.25 |

**Overall:**
- Both variants "artefact": within this model, the 30-min extension behind the fork with gDNA forks is an artefact of the uniform separation.
- Either variant "Hi-C component remains": that variant leaves an extension the uniform-separation artefact does not explain.
- Otherwise: mixed.

**Reference values** (three seeds):
- full separation: `sepcont` +17.3 ± 1.6 pp; stage 1 +19.5 ± 3.4;
- no separation: +1.8 ± 0.6 pp.

**Also reported (descriptive):**
- stage-1 values;
- per-thread extension and arm span against `sep0` and `sepcont`;
- long-arm threads, run-level behind − far and near − far;
- the mean separation over all replicated threads, computed from configurations;
- the learned separation energy, fit and settling.

**Cost.** About 2.2 h for stage 1 and 1 h for stage 2, run in parallel on Procida; about 3.5 h of wall time.

Scripts: `procida_scripts/sep_factor_patch.py`, `submit_fc.sh`, `validate_fc.sh`, `watch_fc.sh`, and `fc_verdict.py`; output `results/fc_verdict.json`.

**Validation (25 Nov, before submission): passed.** `validate_fc.sh` was run in one Slurm allocation. Each run used a fixed seed, 2 rounds of 2e5 moves, and separation learning 0.5.
- The unpatched build run twice is byte-identical, so a fixed seed is deterministic.
- The patched build with all factors 1 is byte-identical to the unpatched build in Energies (14 files), Contacts (2), Positions (12) and Configurations (120).
- The V2 build logs its factors (1 for forks ≥ 600 kb, then 0.967 down to 0.05) and gives different output.

**Submitted.** Jobs 69474–69485 on Procida:
- stage 1: `gdna_30__{gate,grad}_s{1,2,3}`;
- stage 2: `..cont_s{1,2,3}`, each started on successful completion of its stage-1 run.

Both variants' run logs print their factors as declared. A head-node watcher (`watch_fc.sh`) runs the readout and the arm-span geometry when all jobs end.

### Fork-coupled separation results (25 Nov)

All 12 jobs completed (stage 1 about 2h10, stage 2 about 1 h). Readout and arm span ran on Procida (`results/c1s_fc_readout.json`, `results/arm_span_fc.json`, `results/fc_done.txt`). `fc_verdict.py` then applied the rule, giving `results/fc_verdict.json`.

**Verdict by the pre-declared rule: mixed.** V1 is "artefact", V2 is "intermediate".

| Variant | Code-reported separation (target 0.791) | Full-map fit | Short-arm extension, stage 2 (pp) | Verdict |
|---|---|---|---|---|
| V1 gated | 0.792 ± 0.002 (gated threads) | 0.236 ± 0.001 | −0.3 ± 1.9 | **artefact** |
| V2 graded | 0.790 ± 0.001 (all replicated) | 0.227 ± 0.006 | +9.1 ± 0.9 | **intermediate** (below the +10 threshold) |
| full separation, `sepcont` | 0.791 ± 0.003 | 0.227 ± 0.005 | +17.3 ± 1.6 | reference |
| no separation, `sep0` (stage 1) | 0.074 ± 0.004 | 0.340 ± 0.023 | +1.8 ± 0.5 | reference |

Values are three-seed means ± SD. Short-arm means threads with forks < 600 kb, 40-kb behind − far, last window. The separation and fit are for the last 40 rounds.

**Per seed, stage 2**, short-arm extension (pp):
- V1: +1.8, −2.0, −0.7.
- V2: +9.6, +9.7, +8.0.

**Stage 1** gives the same picture:
- V1 −0.4 ± 1.3 pp, fit 0.269.
- V2 +9.3 ± 0.8 pp, fit 0.243.

**Descriptive values**, three-seed means, stage 2 (`sep0`: stage 1, its only stage):

| | V1 gated | V2 graded | `sepcont` | `sep0` |
|---|---|---|---|---|
| Long-arm threads (fork ≥ 600 kb), pp | −3.2 ± 2.2 | −1.9 ± 0.7 | −2.3 ± 0.8 | −2.9 ± 2.1 |
| Run-level behind − far, both windows, pp | −1.6 ± 0.4 | +4.4 ± 0.5 | +9.3 ± 0.6 | −0.1 ± 0.2 |
| Near-diagonal fit | 0.180 ± 0.014 | 0.201 ± 0.006 | 0.201 ± 0.009 | 0.187 ± 0.002 |
| Population mean ori separation, all replicated threads | 0.37 | 0.79 | 0.79 | 0.07 |
| Learned separation energy (last value) | −0.79 | −3.63 | −1.56 | 0 (fixed) |
| Settled (round-3 criterion), seeds | 2 of 3 | 1 of 3 | 1 of 3 | 1 of 3 (stage 1) |

Population separation for V1 = code value × (mean sister-ori \|dz\| over all replicated threads ÷ mean over gated threads), from configurations.

**Separation energies.** The fork-coupled values are from `fc_done.txt`. The `sepcont` values (−1.541, −1.591, −1.551) were read on Procida on 25 Nov in the same way and are recorded in `results/sep_energy_refs.txt`.

**Per thread**, three-seed means:
- Extension is 40-kb behind − far, in pp.
- Span ratio is arm span ÷ the `sep0` span of the same thread.
- Effective energy is the learned energy × *f_l*.

| Fork (kb) | Eff. energy V1 / V2 / full | Span ratio V1 / V2 / full | Extension V1 / V2 / full / none |
|---|---|---|---|
| 1415 | −0.79 / −3.63 / −1.56 | 0.80 / 0.94 / 0.86 | −10.8 / −10.9 / −10.0 / −12.1 |
| 975 | −0.79 / −3.63 / −1.56 | 1.03 / 1.20 / 1.09 | −7.4 / −6.5 / −2.9 / −4.9 |
| 725 | −0.79 / −3.63 / −1.56 | 1.13 / 1.36 / 1.24 | +0.7 / −1.2 / −1.4 / +3.2 |
| 585 | 0 / −3.51 / −1.56 | 0.90 / 1.49 / 1.36 | −2.7 / +7.2 / +8.7 / +5.0 |
| 465 | 0 / −2.78 / −1.56 | 0.88 / 1.89 / 1.76 | −0.2 / +6.2 / +9.1 / +1.2 |
| 345 | 0 / −2.06 / −1.56 | 1.00 / 2.60 / 2.49 | −0.3 / +14.7 / +12.8 / −0.0 |
| 265 | 0 / −1.57 / −1.56 | 0.90 / 2.85 / 2.84 | +0.5 / +24.4 / +20.1 / +3.6 |
| 225 | 0 / −1.33 / −1.56 | 0.89 / 2.34 / 2.94 | −0.4 / +20.0 / +27.8 / +2.9 |
| 175 | 0 / −1.03 / −1.56 | 1.02 / 1.78 / 3.21 | −6.1 / +1.2 / +41.0 / −1.9 |
| 135 | 0 / −0.79 / −1.56 | 1.01 / 1.27 / 2.55 | +0.9 / −4.3 / +20.8 / −4.2 |
| 85 | 0 / −0.48 / −1.56 | 1.03 / 1.00 / 2.17 | +4.5 / +0.9 / +42.5 / +0.7 |

All 23 forked threads are in `results/fc_posthoc.json`.

**Why V2 left +9 pp (post hoc, not pre-declared; `fc_posthoc.py`).**
- **The learned energy compensated for the factors.** The shortest arms cannot separate, so the code raised the single learned energy to −3.63, 2.3× the uniform value, to reach the population target.
  - As a result, 8 of the 13 short-arm threads (forks 305–585 kb) felt a *stronger* separation pull than under uniform separation: −1.82 to −3.51 against −1.56.
  - The 265-kb thread felt the same pull (−1.57).
  - The four with forks ≤ 225 kb felt a weaker one (−1.33 to −0.48).
  - I did not anticipate this when writing the brief. V2 therefore did not reduce the pull on most short arms.
  - *(Corrected 26 Nov: this first said "265 to 585 kb … stronger".)*
- **Extension follows the pull.**
  - **At least uniform pull** (forks 265–585 kb): the arms are stretched at least as much as with uniform separation (span ratio 1.49–2.85 against 1.36–2.84).
    - The extension is similar on average: 11.2 against 10.4 pp over those 9 threads.
    - Single threads differ by up to 5.3 pp.
    - *(Corrected 26 Nov: this first said the extension "matches it thread by thread".)*
  - **225 kb** (pull −1.33, weaker): still stretched (2.34) and extended (+20.0 pp).
  - **Forks ≤ 175 kb** (pull −1.03 or less): the span falls toward the no-separation value, and so does the extension.
- **Stretch tracks extension across conditions.** Over the 13 short-arm threads in V1, V2 and full separation (39 points, not independent), Spearman ρ between span ratio and extension above `sep0` is +0.91.
  - Unstretched short arms (span ratio < 1.2) have no extension: all 13 threads in V1, mean −0.3 pp; one thread in V2, +0.9 pp.
  - Stretched ones carry it: 12 threads in V2, mean +9.8 pp; 13 in full separation, +17.3 pp.

**What this means:**
- **Verified, within the model (pre-declared, three seeds):** when the separation acts only on threads with forks ≥ 600 kb (V1), the short-arm extension behind the fork disappears (−0.3 ± 1.9 pp, at or below the no-separation value).
  - The code-reported target is met over the gated threads.
  - The full-map fit stays within the pre-declared bound (0.236 against 0.227 with uniform separation).
  - Within this model, a fit within the pre-declared bound is reached without an extension behind short-arm forks at 30 min.
  - The full-map fit is still 0.009 worse than with uniform separation, in every seed. This run cannot tell whether that comes from the missing extension or from the missing separation in short-fork cells. *(Corrected 26 Nov: this first said "the Hi-C does not require an extension".)*
- **Verified, within the model:** V1 does not satisfy the authors' constraint as they apply it. Its population mean ori separation over all replicated threads is 0.37, not 0.791.
- **Not established (pre-declared verdict "intermediate"):** V2 keeps the authors' averaging and leaves +9.1 ± 0.9 pp.
  - The post-hoc analysis above attributes this to the same stretch mechanism, because the learned energy rose to compensate.
  - That attribution is descriptive and was not declared in advance.
  - No run so far shows an extension behind short-arm forks without stretched arms.
- **Believed (reasoning, not tested):** within this model, the 30-min extension behind the fork with gDNA forks is a consequence of how the separation constraint is imposed, not a feature the Hi-C demands.
  - Testing this further requires a separation constraint whose strength cannot exceed the uniform one in any thread, for example a per-thread separation target as a function of replication progress.
  - That is a further model change. It would need data on ori separation against fork position, which we have not checked for.
- **Descriptive:**
  - Applying the separation to every thread improves the full-map fit slightly over V1: 0.227 against 0.236, consistent across seeds (V1 0.235–0.237; `sepcont` 0.224–0.232).
  - It worsens the near-diagonal fit: 0.201 against 0.180.
