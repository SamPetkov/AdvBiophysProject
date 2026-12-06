---
title: "Harju et al.: what our checks show"
subtitle: "Status 6 December, 15:30. TM4b is partial (18 of 30 runs)"
aspectratio: 169
fontsize: 10pt
---

## 1. The single-fork assumption can create compaction ahead of the fork

![](_s_tm4b.pdf){width=92%}

Synthetic maps with no mechanics, cells not synchronised (measured fork spread). Analysed as one fork, the authors' inference returns −4.7 / −7.8 pp ahead of the fork at 30 min. Given the fork spread, it returns −0.2 / −0.4 pp (45 min: reduced, −2.1 / −0.9 pp). The paper reports −5.4 %. The spread-aware analysis has its own bias behind the fork at 45 min (−6 to −8 pp).

## 2. The inference does not recover the authors' own springs

- Truth put in every cell: −4.5 pp ahead, +8.5 pp behind (the authors' MD springs).
- Recovered with the fork spread given (3 runs each): ahead +1.3 ± 0.3 and +0.4 ± 0.5 pp; behind +0.2 ± 0.7 and +0.4 ± 0.4 pp (30, 45 min).
- Decision rule fixed before the runs: fails on 4 of 4 contrasts.
- Seed-to-seed noise of one contrast: 0.7 pp (median), far below the expected 4.5 and 8.5 pp.
- Likely reason (read in their code, not proven): one energy matrix in genomic coordinates is shared by all 30 threads, so a fork-relative effect is averaged over forks spread over about 1 Mb (SD 220 kb).

Limits: Gaussian synthetic truth; 3 replicates; real-map runs under the same protocol finish tonight.

## 3. Ten candidate mechanisms cannot be told apart (single-fork inference)

![](_s_score.pdf){width=100%}

No candidate matches the real maps on all 8 contrasts. Candidates differ from each other by 1.4–4.1 pp; differences between analysis windows of one run reach 2.4 pp.

## 4. The teammates' supercoiling model

- Derivation reproduced. With corrected sampling of barrier positions: −4.2 % at the fork, but 10-kb domains give about −1.3 % over the 0–100 kb window against −5.4 % measured.
- Broad domain sizes (log-normal, mean 10 kb) or 100-kb domains reach −5.4 % with a smaller supercoiling density.
- After inference its effect is within about 0.5 pp of zero. With the positive control failing, the method can neither confirm nor exclude it.
- Global compaction far ahead of the fork explains the 30-min level (−2.8 %), not 45 and 60 min.

## 5. What is still open

- Behind the fork the real maps sit about +7 pp above every synthetic run at 30 min; no mechanism moved that level by more than about 1 pp. Hypothesis under test tonight: it reflects sister-chromatid contact time, not stretching (4 runs queued).
- The two sisters differ in the deposited profiles (30 min: +3.4 % vs +6.6 % behind the fork).
- No mechanism is confirmed. A fork-relative inference or a single-cell readout is needed to separate mechanics from cell-to-cell spread.
- Not shown here because not yet audited by us: 3D precatenane Monte Carlo, NAP-pool model (produced today by another agent).
