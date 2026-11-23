# Review of Gemini ("Gemini 4 Carbon") work, round 4: 21–23 November 2026

23 November 2026. Earlier rounds: [1](CARBON_UTCT_REVIEW_20261118.md), [2](CARBON_REVIEW_ROUND2_20261118.md), [3](CARBON_REVIEW_ROUND3_20261119.md). Our verification scripts: `analysis/carbon_review4_20261123/`.

**Labels:** **ran** = we recomputed it; **read** = checked against the documents, code or JSON only.

## Bottom line

- **One substantive finding holds.** Matched genomic-DNA sequencing in GSE45966 shows near-complete replication of oriC by 45 min.
  - That rules out our reading of the coverage gain *a* = 0.44 as "56 % of cells do not replicate". Our own Hi-C contradicts it too.
  - Gemini's headline numbers for it (*a* = 0.96, initiation mean 20.8 min, SD 11 min) are **not robust**: they depend on the fit window, the parameters are poorly identified, and the model fails at 10 min.
- **No mechanism claim is established.** None of these holds up:
  - "ParABS + SMC" re-zipping;
  - "L_parS = 350 kb";
  - "chiral slip";
  - "zero-parameter" and "prospective" validations.

  The calibration and held-out data overlap. Choices were made after seeing results (grids extended once the best value hit the edge). The audits were done by the same Gemini workstream.
- **Most of the work is no longer about the question.**
  - Phases 2 and 5–8 study the inter-arm secondary diagonal, P(s), CIDs and elongated non-replicating cells.
  - Only Track B and Phase 1 address the fork-local pattern, and Track B's 30-min runs did not settle.
- **Integrity: clean.** Our files and runs are unchanged, locally and on Procida. The authors' C++ code was not modified. The cluster launcher handles no credentials.
- **Still active.** Five Gemini jobs are running on Procida (Track C), and `docs/PHASE8_CHIRAL_SLIP_AND_TRACKC_20261123.md` appeared during this review (21:45). That document is **not** reviewed here; only its script parameters were checked.

## What Gemini produced since 20 Nov

**Documents (docs/):**
- `SCALE_MECHANISMS_PHASE1_20261121.md`
- `LIT_MECHANISMS_PHASE2_20261121.md`
- `EXTERNAL_VALIDATION_PHASE3_20261121.md`
- `CONFINED_ROD_AND_TRACKB_PHASE4_20261122.md`
- `PROSPECTIVE_GSE74364_PHASE5_20261123.md`
- `PHASE6_MECHANISTIC_CLOSURE_AND_TRACKC_20261123.md`
- `PHASE7_AND_TRACKC_RESULTS_20261123.md`
- `PHASE8_…` (new)

**Analysis folders (analysis/):** `scale_mechanisms_20261121`, `lit_mechanisms_20261121`, `external_validation_20261121`, `confined_rod_20261122`, `track_b_procida_20261122`, `gse74364_prospective_20261123`, `phase6_…`, `phase7_…`, `track_c_procida_20261123`, `phase8_…`.

**GEO downloads:** GSE45966, GSE97330 and GSE74364 matrices, plus the NC_011916.1 GFF.

**Cluster runs:**
- Track B: `~/harju_tb`, 9 runs.
- Track C: `~/harju_tc`, jobs 69228–69237 and 69254–69256, some still running.

## Integrity (ran)

| Check | Result |
|---|---|
| Our merged folders and docs (`harju_code_c0/c1/c2`, `fork_mechanisms`, `physical_model`, `fork_dispersion`, all PR-merged docs) vs `main` | Identical |
| `~/harju_c1`, `~/harju_c2` on Procida | No file changed after 20 Nov; `c1_make.py` md5 equals ours |
| Track B `main.cpp` vs our validated `inf_real_30` | Differs only by our own C1 fork-distribution line |
| `track_c_procida_20261123/RUN_WHEN_PROCIDA_OPEN.ps1` | BatchMode ssh/scp through the existing alias; no credentials; writes only in `~/harju_tc` |
| Other users' jobs | Untouched |

## Item by item

### Phase 1: per-time coverage "cov_t" explains our Stage-1 residual

Gemini's headline numbers reproduce exactly (**ran**): T1 with *a* = 1, T1 with *a* = 0.44, and cov_t (calibration 0.0553, held out 0.1516).

**Verdict: the interpretation is wrong.**
- **"Held-out" is not independent.**
  - cov_t is fitted per time to the same raw column sums. SI §2.1 normalisation then imposes those column sums as the marginals of the scored real maps.
  - Predicting the contrasts from the data's column sums alone, with no contact model, already beats T1 with *a* = 0.44: 0.093 / 0.177 vs 0.152 / 0.193.
  - **Oracle test:** balance every synthetic map to the real marginals and the three brackets become equal (held out 0.164 / 0.162 / 0.161).
  - The "held-out = noise floor" result therefore comes entirely from the 30-min 20/80-kb contrasts. These share the maps and the 30-min marginal with the calibration set.
  - At 45 and 60 min, cov_t is no better: 60 min is worse, 0.143 vs 0.104.
- **"0 pairwise-shape parameters":** literally true but misleading. The per-time fits have 12 marginal parameters, not 9.
- **"Exact Sinkhorn" decomposition:** approximate only.
  - The 30-min, 40-kb terms sum to 0.160, not to the stated 0.204.
  - The relation is a property of the normalisation itself: it holds equally for synthetic maps.
- **"Our 30-min residual was coverage kinematics":** does not follow.
  - Our residual is in the authors' inference units, and no cov_t truth has been run through that inference.
  - In contact space, cov_t still misses the scale trend: the real 120 − 20 kb slope is −0.155; cov_t gives +0.023.
- **"M2 fails the scale slope":** contradicted by Gemini's own JSON.
  - M2 gives −0.148 at *a* = 0.44 (real −0.155), one of the closest of all runs.
  - Under cov_t, M2 (−0.058) equals the model Gemini promotes (−0.059).
  - The slope test was added after seeing the results.

**Applies to us too.** Our Stage-1 ranking among the T1 variants rests on the same marginal channel: our *a* also comes from a column-sum fit at 30/45/60 min. Our Stage-2 verdict is not affected ("no mechanism distinguishable from no mechanics").

### Phase 3, item 1: matched gDNA resolves *a* = 0.44 vs 0.96

**Verified (ran):**
- **Files:** six RPKPM files on a 1-kb grid that starts at oriC, in the same orientation as the Hi-C bins.
- **Spikes:** the eight 0-min spike bins are exactly as stated.
- **Fit:** an independent fit reproduces *a* = 0.961, m = 20.75 min, sd = 11.04 min, v = 43.9 / 42.3 kb/min.
- **A model-light bound** supports the main point. In direct gDNA at 45 min, ori/ter = 1.99, so at least about 93 % of cells have replicated oriC if the read gain is ≤ 1.
- **Our own Hi-C contradicts our reading too:** its 45-min ori/ter is 1.60, above the 1 + 0.438 = 1.44 that "56 % non-replicating" allows.

**Wrong or overstated:**
- **Not robust.**
  - Fitting gDNA over 10–75 min gives *a* = 0.75 (m = 8.4 min); this is in Gemini's own JSON.
  - Over 30/45 min only: 0.86.
  - Along the fit's ridge, rms changes by < 0.6 % for *a* = 0.80–1.30 while m runs 16.5–26.4 min and v 37–54 kb/min.
  - The standard errors are about 1.2× too small (residual autocorrelation 0.21).
- **Fails out of sample at 10 min:** it predicts ori coverage 1.12; the data show 1.56.
- **Normalisation bug** (`test3a_gdna_and_perturbations.py` l. 161–162): the ratio data are normalised over the fitted bins but the model over all 405. Corrected: *a* = 0.87 (clean) / 0.90.
- **The "time-invariant, ori-localised Hi-C capture dip":**
  - It is a smooth gradient over about 0–800 kb.
  - It is constant only from 30 to 75 min.
  - It is **absent at t = 0**: h₀/g₀ ori/ter is 1.06, against 0.82–0.91 at later times.
  - It is therefore a difference between the t = 0 Hi-C sample and all later ones, and an anomaly in the reference sample explains it as well as "capture".
  - With another reference time, Hi-C gives *a* = 1.09 (10 min) or 0.84 (75 min).
  - It is quantitatively large enough to turn *a* ≈ 0.4 into ≈ 1.
- **Not checkable without GEO access:** that the gDNA comes from the same synchrony as the Hi-C.

### Phases 2–3: SMC re-zipping, perturbations, Tran 2017 (read)

- **The observable has changed.**
  - The headline models (L1 replisome-blocked SMC, L2 ori–ter tension) are scored on the inter-arm secondary diagonal.
  - They gain 0.01 on fork-band SI §2.1 RMS (0.183 vs 0.193), and the noise floor is 0.153.
- **ΔhupAB and novobiocin "falsify" HU / supercoiling** — overstated.
  - The comparison is between whole-cell changes in non-replicating swarmer cells and the scale trend of the fork-local extension. That is indirect evidence, not a falsification.
  - The HU-loss shape (strongest at 20 kb) is nonetheless worth noting for M2-type models.
- **Out-of-dataset test on GSE97330 (Tran 2017):** not significant (p = 0.26–0.45). Gemini reports this itself.
- **"Prospective unseen 75 min":** uses parameters chosen at 30 min. The 7-zone sign tests (p = 0.016) treat overlapping zones as independent.

### Track B (Procida): ChromMaxEnt4D with "gDNA-ICE" input and gDNA fork spread (ran, read)

- **Spread runs did not settle.** Over the last 25 rounds, fit_near median is 0.25–0.31 and sd up to 0.14. Our validated C2 runs: 0.11–0.19.
- **The "gDNA-ICE" input mode has never been validated:**
  - there is no truth → target → inference test;
  - its unit tests check properties that hold by construction.
- **The spread model is Gemini's gDNA fit**, not our C1 spread: at 30 min, 7 of 30 threads are unreplicated.
- **Noise exceeds the effects claimed:**
  - between windows of the same run, 40 kb moves +8.8 → +3.6 pp;
  - an identical rerun (job 69233) differs from Track B by 2–6 pp;
  - the input-mode effect is ≤ 3 pp.
- **"+22.8 pp at 120 kb" and "ParABS causal role": unsupported.**
  - The 120-kb band was never validated.
  - The ablation collapses ori separation to 0.05–0.10 (microscopy 0.79). It tests the inference's constraint, not cell biology.
- **What holds:** fork spread removes the compaction ahead of the fork and the 45-min extension behind it. This repeats our C1.
- **Open point for us.** At 30 min, with Gemini's gDNA spread, the 40-kb extension partly survives (+8.3 vs +10.0 pp, unsettled runs). Our C1 removed most of it with the Hi-C-based spread. The 30-min magnitude may depend on the spread model; see "Consequences".

### Track C and Phases 4–8 (ran: cluster status, inputs; read: models)

- **ΔE readout (C-1): not usable.**
  - It is read from runs that had not settled.
  - Its 5-round "average" is not a noise estimate.
  - The "83.9 % collapse" is a 0.02 kT difference between runs under different constraints.
- **Single-ring stage-0 inference on GSE74364 / Δsmc (C-3): never validated.**
  - Neither the deposited t = 0 ensemble nor a synthetic test has been reproduced in this mode.
  - Simulated contacts miss the target by +29 to +43 % in the zones it interprets.
  - "PopZ pinning α = 0.2406" is the deposited `alpha_0.txt`, held fixed.
- **False docstring:** `tc_prepare.py` says the 60-min stage file is copied from `~/harju_c0`. It is not, and that path does not exist.
- **"Zero-parameter" models are not zero-parameter.**
  - Phase 8 hard-codes R_STALL = 38 (read off the GSE74364 data) and f_R = 0.6655 (from Track C-3 on the same data).
  - Phase 5 fits γ per map.
- **Choices made after seeing results:**
  - Phase 4D: every β scan hits its grid edge.
  - Phase 4G: added after the 60–75 min failures.
  - β₀ grid extended to 14–30; calibration then picks 14. The headline "unseen 75 min" numbers (r 0.96–0.97) come from β₀ = 10. At 14, the held-out errors get worse (e.g. 0.112 → 0.142).
- **"Prospective" GSE74364 tests:** the free-fold model was built after the pinned model failed on the same data, and it does not beat no-SMC (0.432 vs 0.441, p = 0.89).
- **"Independent audits":** `@phase3-verifier` is "Gemini 4 Carbon (High)". It matched document numbers against its own JSON (402/402 etc.). It did not check whether the methods are valid.

### Citations (read; web)

**No fabricated papers.** All checked papers exist, including Liao 2025 (*Nat Commun*), Wei 2026 (*NAR*, GapR), Brahmachari 2026 (*PNAS*), Sathe & Chatterji (arXiv 2610.03118) and Zhang 2024. The numbers from Wei 2026, Zhang 2024 and Delafrouz 2026 are verified.

**Misattributions:**

| Item | Problem |
|---|---|
| Liao 2025, "30 s unload / 120 s bypass, literature-fixed" | Simulation combinations that "can explain" the data; neither unique nor measured. The organism is *B. subtilis* at 42 °C |
| Tran 2017, "v_smc = 17.5 kb/min" | Mean of arm-alignment rates (~16 / 19 kb/min) after ParB re-induction; the paper gives no SMC speed |
| Tran 2017, "L_parS = 350 kb" | The text gives ≈ 345 kb on one side |
| Tran 2017 time points | The paper text lists 0, 5, 10, 15, 25, 30 min. The downloaded GEO file names say 0, 5, 10, 15, 20, 25. Unresolved |
| "Harju et al. (2024)" for ChromMaxEnt4D | The 2024 paper is a different one; the inference paper is bioRxiv 2025 |
| Kundukad 2013 / Guttula 2018, "τ_p = 18 min" | In-vitro work; 18 min is Gemini's choice |
| GEO sample IDs | Not checkable (GEO pages blocked) |

## Consequences for our work

1. **Our interpretation of *a* = 0.44 is wrong and should be corrected.**
   - Affected: `FORK_MECHANISMS_RESULTS_20261120.md` and the 20-Nov sentence in audit 7b.
   - The "T1 + gain" baseline remains valid as an empirical coverage (marginal) match, not as a non-replicating cell fraction.
   - Our results doc already listed this as an open caveat; the gDNA, and our own Hi-C ori/ter, now decide it.
2. **Stage 1 discriminates mainly through column sums.** That supports the audit's point that the SI §2.1 input carries the copy-number signal. It also means Stage 1 cannot separate coverage from mechanics on its own; Stage 2 is the relevant test.
3. **Fork-spread uncertainty.** Hi-C-based (ours) and gDNA-based (Gemini) fits disagree: initiation 12 vs 21 min, SD 6 vs 11 min, mean fork at 30 min 628 vs 566 kb. Both are window-dependent, so C1's 30-min magnitude needs a sensitivity check with settled runs.
4. **Candidate audit item, not yet checked against the paper.** The t = 0 Hi-C sample differs from all later samples by a smooth ori-to-ter gradient of about 15 % that gDNA does not show. SI §2.1 uses t = 0 as the reference, so the gradient would enter every contrast.

## Gemini files

None of Gemini's files were modified, annotated, deleted or committed. Correction notes, as in round 3, will be added only if asked.
