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

## Results

Pending.
