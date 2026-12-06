# Two-minute script and question preparation (oral, 8 Dec 2026)

Status 6 Dec, 21:40. Numbers marked (ours) were computed in `analysis/review_teammate_supercoiling_20261205/`. TM4b: all 30 runs read out (BRIEF 10.2). Claims from Gemini's Phase 23 / Phase 24 are not used below unless audited.

## Script (three slides, about 40 s each, about 290 words)

**Slide 4, supercoiling ahead of the fork.**
Our teammates modelled positive supercoils ahead of the fork compacting the DNA. We reproduced their derivation. Two points. First, the gyrase-to-fork ratio is fitted: six gyrases, where the literature value from another bacterium is twelve. Second, the range. With 10-kb topological domains the compaction sits within about 10 kb of the fork. Averaged over the 100 kb where the paper measures minus 5.4 percent, the model gives about minus 1.3. A broad distribution of domain sizes could reach it. So supercoiling has the right sign, but as it stands not the range.

**Slide 5, can the method tell mechanisms apart?**
We then asked whether the authors' inference can distinguish mechanisms. We built synthetic Hi-C maps for ten candidates: supercoiling, protein eviction, pulling on one sister, and the authors' own springs. We ran the authors' unmodified code on each. None matches the real maps on all eight contrasts, and they differ from each other by one to four points, in single runs. The authors' own springs add zero to two percentage points.

**Slide 6, why: cells are not synchronised.**
The fork position varies between cells by about 220 kb, but the inference assumes one fork. A map with no mechanics at all, analysed that way, shows 5 to 8 points of apparent compaction ahead of the fork at 30 minutes, the size the paper reports. When we give the inference the measured spread, this disappears at 30 minutes and shrinks to one or two points at 45. The real maps then show nothing ahead of the fork beyond that reference. But even then the method does not recover springs of plus or minus 10 percent that we put in. What survives in the real maps is about 4 points more extension behind the fork than the reference, which the three mechanisms we ran this way do not reproduce. Separating mechanics from cell-to-cell spread needs a fork-relative inference or a single-cell readout.

## Numbers to have ready (ours)

- No mechanics, single-fork inference, near − far ahead of fork: −4.7 / −7.8 pp (30 min, right / left arm), −5.0 / −8.2 pp (45 min). One run each.
- No mechanics, spread-aware inference (3 runs): −0.2 / −0.4 pp (30 min), −2.1 / −0.9 pp (45 min).
- Real maps, spread-aware inference (3 runs each): ahead −0.3 / +0.1 pp (30 min), −2.1 / −0.3 pp (45 min). Difference to no mechanics: within 0.62 pp on all four. One-fork inference of the real maps: −1.0 / −3.5 pp at 30 min.
- Real maps minus no mechanics, behind the fork: +4.0 / +4.5 pp (30 min), +3.8 / +4.5 pp (45 min).
- Positive control (truth −4.5 pp ahead, +8.5 pp behind), spread-aware, springs − no mechanics: ahead +1.3 ± 0.3 and +0.4 ± 0.5; behind +0.2 ± 0.7 and +0.4 ± 0.4 (30, 45 min). Rule fixed before the runs: 0 of 4.
- Seed-to-seed SD of one contrast: 0.8 pp median, 2.0 pp maximum (15 groups of 3 runs).
- Single-fork test of ten candidates: none 8/8 within 3 pp of the real maps; best 5/8 (+5 % on replicated DNA).
- Supercoiling model: −2.1 % at the fork (their value), −4.2 % with length-biased sampling; 0–100 kb average about −1.3 % (10-kb domains) against −5.4 % measured.
- Far ahead of the fork (global): −2.8 %, −1.6 %, +0.5 % at 30, 45, 60 min.

## Likely questions and short answers

1. **Is your synthetic map realistic?** No: it is a Gaussian polymer with the measured fork spread and sister cohesion. It tests the inference, not the chromosome. The real-map runs under the same protocol give the same answer ahead of the fork.
2. **Does "disappears" mean the paper's result is wrong?** It means the compaction ahead of the fork is not needed once the fork spread is modelled. The spread-aware fit is worse near the diagonal (real maps 0.21–0.24 against 0.12–0.14), and it has its own bias behind the fork at 45 min (−6 to −8 pp with no mechanics), so we say "not required by the data", not "absent".
3. **Why does the inference fail to recover the springs?** Likely because the code keeps one interaction-energy matrix in genomic coordinates for all 30 forks, so a fork-relative effect is averaged over forks spread across about 1 Mb. We read this in the code; we did not prove it is the cause.
4. **How do you know the fork spread?** From the copy-number profile of the Hi-C maps: initiation-time SD fitted earlier in the project (about 220 kb in fork position).
5. **Three replicates is few.** Yes. Standard errors are 0.2–0.7 pp against expected effects of 4.5 and 8.5 pp, so the conclusion does not hinge on the exact error.
6. **What is the +4 pp behind the fork?** Unknown. Extension by a mechanism is not excluded. The method returned under 1 pp from a true +8.5 pp, so the size of a real extension cannot be read from the 4 pp. Sister-contact time explains part at most: a 16-fold change in cohesion time moves the behind-fork level by about 2 pp (single runs).
7. **Does your result kill the supercoiling model?** No. The method can neither confirm nor exclude it. Its own difficulties are the fitted gyrase number and the 10-kb range.
8. **Exponential or E1 for the domain sampling?** A moving fork is found in long domains more often; for exponential domain lengths the remaining distance to the next barrier is again exponential with the same mean. E1 corresponds to choosing a domain by number, which under-weights long domains.
9. **Precatenanes, NAPs?** We have no validated result. A toy Monte Carlo of two catenated rings gives no support for extension by braiding, but it is not the in-vivo regime. Do not say "falsified".

## Wording on the integrated deck that should change before the talk

- Slide 5 title "Every molecular mechanism fails the quantitative tests" → "Ten candidate mechanisms cannot be told apart by the inference".
- Slide 5 precatenane box "WRONG SIGN" and "Verified" badge: remove or soften (see question 9). NAP box: "0.0 pp fork-local ahead" is a hard-coded zero in the script, and "+13.8 %" is one of eight parameter sets.
- Slide 6 "L4 code proof" → "likely reason (read in the code)". "TM4b (18/30)" → update with the real-map result above.
- Slide 6 subtitle "generates the signal with zero mechanics": true ahead of the fork at 30 min; behind the fork the real maps keep about +4 pp.
- Slide 4 "Dynamic H1b kills long-domain rescue": overstated (audited 6 Dec evening). The result depends on the gyrase assumption: if gyrase capacity scales with domain length the rescue drops below 1 %; with a fixed number of gyrases per domain the same script gives −8.6 % (a run in Gemini's own output, left off the slide). The red and purple curves also use different supercoiling densities. Say: "the long-domain rescue survives only if a fixed, small number of gyrases serves each domain".
- Slide 4 "+26.1 % (expands!)": arithmetic reproduced, physics conditional. It holds only if all resting supercoiling is free and obeys the model's Eq. 11; with the teammates' own sampling it is +13.9 %. Say: "expands by 14–26 % if the model's own equation is applied to the resting state".
- Slide 4 "violates rigid-ring bending", "Stirling fails": say "the loop is 23 persistence lengths, so not a rigid ring"; the Stirling error is about 11 %.
- Slide 5 precatenanes (audited 6 Dec evening): "6/6 strict equilibration" does not cover the confined runs; under 0.1–0.5 pN the sign reverses. Say: "in a 7-kb two-ring toy model at zero tension braiding compacts by about 15–30 %; under 0.1–0.5 pN the sign reverses; no support for tension-free extension, not excluded in vivo".
