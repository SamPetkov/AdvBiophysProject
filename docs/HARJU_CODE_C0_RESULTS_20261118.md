# C0 results: the authors' inference code reproduces their 30-min model

18 November 2026. This follows [the C0 brief](HARJU_CODE_C_BRIEF_20261117.md)
and supersedes [the interrupted status note](HARJU_CODE_C0_STATUS_20261117.md).
Code and settings are in
[`analysis/harju_code_c0_20261118/`](../analysis/harju_code_c0_20261118/).
Bulky outputs (configurations, contact maps) stay in `.cache/harju_c0/` and on
Procida in `~/harju_c0/`.

## What was run

**Code.** `github.com/JorisJBM/ChromMaxEnt4D` at HEAD `13183a8`, built on
Procida (Debian 10, g++ 8.3, `-O2`). Two minimal fixes were needed to build:

1. The leading Python-style `"""` docstring in `main.cpp` was turned into a
   C++ comment (introduced in commit `305e9dd`).
2. `bool use_fork_distribution = false;` was defined. Commit `8b8ca43`
   deleted it, but it is still referenced in `files.h`.

No physics was changed (`c0_make.py` asserts each edit).

**Run settings.**

| Setting | Value |
|---|---|
| Stage | 30 min, fork `lin_length` 292 monomers (73 bins), cell length 22, radius 3.2 |
| Hi-C target | the authors' processed 30-min map |
| Energies | the authors' converged energies (`Converged_energies/Full MaxEnt model/30/*_100`). These are identical to the inputs of the deposited 30-min sampling run (maximum difference 0) |
| Ori-separation energy | −1.042 |
| Learning rates | all 0 (sampling only) |
| Moves per round | constant |
| Configurations | every round kept |

**Runs.**

| Run | Threads | Burn-in moves per thread | Rounds × moves | Wall time |
|---|---|---|---|---|
| `sep` (short) | 16 | 2e8 | 24 × 2e7 | 24 min |
| `nosep` (separation energy off) | 16 | 2e8 | 24 × 2e7 | 24 min |
| **`sep_long`** | 30 | 1.5e9 | 40 × 2e7 | 61 min |

Throughput is about 0.4 M moves/s per thread.

**Comparison.** `sep_long` uses rounds 20–39: 600 configurations, about 1.2e10
duration-weighted moves. Local extensions are computed with the project's
verified translation of the authors' statistics code
(`Reproduction/recompute_ensembles.py`), relative to the deposited t = 0
ensemble.

## Results (`sep_long`)

| Check | Result |
|---|---|
| Equilibration (contacts, 3rd vs 4th quarter of rounds) | near-diagonal RMS log ratio 0.025, median +0.006: **equilibrated**. The first vs second half differ (median −0.17), so the first half is discarded |
| Fit to their Hi-C target, \|i−j\| = 2–8 | RMS log ratio **0.043**, correlation 0.993. All pairs: 0.133 |
| Extension bands vs deposited, 20 kb | all six bands (near/far/behind × 2 arms) within **±0.62 pp** |
| Extension bands vs deposited, 40 kb | within **±0.49 pp**. Near −4.57 / −5.19 vs −4.92 / −4.99; behind +8.43 / +7.97 vs +8.31 / +8.46 |
| Extension bands vs deposited, 80 kb | within **±1.30 pp** |
| Whole extension profile, 20 / 40 / 80 kb | RMS difference 2.0 / 2.1 / 2.9 pp; correlation 0.87 / 0.92 / 0.92. The scatter is per window; band means agree much better |

**Verdict.** The released inference code, with their converged energies,
reproduces the published 30-min extension pattern. It can be used for C1 and
C2.

## Unexplained discrepancies

1. **The deposited contact file** (`Raw_ME_configs/.../2022-02-10_140214_30/Contacts/`,
   ring + strand + inter-copy, same normalisation) differs systematically
   from both their Hi-C target (near-diagonal RMS log ratio 0.41) and our
   run (0.44, median +0.38).
   - Our run matches the target to 0.04, so the deposited file is probably
     defined differently, e.g. counted by the older code version that wrote
     these runs. It has a different output layout and a `Correlations/`
     folder.
   - Not resolved.
2. **Mean 3D distance between sister origins** (first 5 bins): 21.1 lattice
   units in our run vs 16.2 in the deposited ensemble.
   - Without the separation energy the sisters collapse (0.85), and nothing
     matches: contacts RMS 0.97, extension profile RMS 18.6 pp. So the
     deposited run did use a separation energy, although its
     `sim_params.txt` lists none.
   - The 30 % difference suggests the energy, or the way it is applied,
     differs from the released code.
   - The extension bands agree regardless.
3. **The short run** (2e8 burn-in) was not equilibrated. Its right-arm near
   band was off by up to +6.6 pp. Their default burn-in (3e7 moves) relies on
   starting from saved, equilibrated configurations. Starting from the
   built-in straight configuration needs ≳ 1e9 moves per thread.

## Not done

- **C1** (their inference with the measured fork spread) and **C2** (their
  inference on simulated no-mechanics Hi-C). Both need a go-ahead.
  - Per-thread fork positions are still supported by the code, but
    `clean_up()` and the ori statistics use `lin_length[l % stages]`
    rather than the per-thread value. This must be fixed before forks
    differ between threads.
  - Learning runs: about 1 h per 80 learning rounds with 30 threads, per
    time point.
- **Learning check** (that the energies are a fixed point under learning).
  Not run. The sampled contacts already match the target to 4 %, which is
  consistent with convergence.
- **Other time points.** Not run.
