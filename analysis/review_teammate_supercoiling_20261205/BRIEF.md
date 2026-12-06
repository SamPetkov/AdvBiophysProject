# Teammates' supercoiling model, our models, and slide videos: brief for approval

5 December 2026. Written by our review (Claude). Nothing below beyond §2 has been run.

## 0. What was read

- **`Biophysics.pdf`**: 4 pages, "Supercoiling-Induced Compaction Ahead of a Replication Fork", Eqs. 1–20 and a parameter table.
- **`Slides_Harju.pptx`**: 8 slides with 7 videos:
  1. title;
  2. MaxEnt with ori-separation constraint;
  3. MD: ori pulling and loop extrusion;
  4. the fork changes local extension: −5 % ahead, +10 % behind; MD springs −10 % with 100 kb decay, +10 % with 600 kb decay;
  5. plectonemes;
  6. precatenanes;
  7. eviction of bending NAPs;
  8. topoisomerase.
- **The message:**
  - Their claim: the model gives about 2.1 % compression against about 5 % in Fig. 4D, and the rest is the global compression of Fig. 4A.
  - Their view of our work: complementary, but we "don't compute the compression profile in front of the fork".
  - Plan: at most 6 slides, 2–3 of them on theory and simulation. Slides ready tomorrow evening, a call tomorrow afternoon, rehearsal on Monday.

## 1. Their model, in one paragraph

1. Fork twist injection balances gyrase, giving a steady positive σ\* (Eq. 4).
2. σ\* sets a plectoneme loop density n_s = cσ\*/b.
3. Minimising loop bending energy against placement entropy gives the plectoneme fraction s̄ (Eq. 11).
4. The non-plectonemic DNA is a Gaussian chain with Kuhn length 2l_p, and plectonemes are given zero span. Relative to a baseline uncoiled fraction α = 0.8, the 40-kb distance inside the domain changes by √((1−s̄)/α) − 1 (Eq. 15).
5. This is averaged over the domain length left in front of the fork. Domain sizes are taken as exponential with mean L₀ = 10 kb, giving p(L) = E₁(L/L₀)/L₀ (Eq. 18), over a 40-kb window (Eq. 20).

## 2. Quick check, already done

This was a small calculation (seconds). It uses their table values, l_p = 50 nm and w = 40 kb.

- **Code:** `check_model.py` and `band_check.py`.
- **Output:** `check_model_output.txt` and `band_check_output.txt`.
- **Status:** verified = I ran it; believed = reasoning I did not test.

| ρ = k_z/k_g | σ\* (Eq. 4) | s̄ | inside the domain, α = 0.8 | window at the fork, their E₁ | window at the fork, exponential | inside the domain, self-consistent baseline |
|---|---|---|---|---|---|---|
| 0.40 | −0.0001 | — | Eq. 4 premise fails (σ\* ≤ 0) | | | |
| 0.45 | +0.0050 | 0.612 | −30.3 % | −3.35 % | −6.78 % | **+61 %** |
| 0.50 | +0.0100 | 0.727 | −41.6 % | −4.36 % | −8.89 % | **+35 %** |
| 0.60 | +0.0201 | 0.825 | −53.3 % | −5.26 % | −10.8 % | +8 % |
| 0.70 | +0.0312 | 0.874 | −60.2 % | −5.72 % | −11.8 % | −8 % |
| 0.90 | +0.0649 | 0.931 | −70.6 % | −6.28 % | −13.1 % | −32 % |

**Findings:**

- **F1. The result hangs on ρ, which the PDF does not give** (verified).
  - k_z and k_g are not in the parameter table.
  - Eq. 4 gives σ\* ≤ 0 for ρ ≤ 0.40, so its own premise (positive σ, Topo I negligible) fails there.
  - Their 2.1 % is reproduced with σ\* = 0.0021, which means ρ ≈ 0.41, at the window starting at the fork. I do not know which ρ or position they used; we need to ask them.
- **F2. The domain-remaining distribution (Eqs. 17–18) is wrong** (verified by derivation and Monte Carlo).
  - Suppose the fork is at a random time, at constant speed, or at any fixed position, with domain boundaries placed as a Poisson process (exponential sizes). Then the length remaining ahead is exponential with mean L₀ (memoryless), not E₁ with mean L₀/2.
  - The PDF's sentence "not multiplied by L′/L₀" has it backwards: sampling at a random time is length-biased.
  - Monte Carlo gives a mean remaining length of 9976 bp, against 10 000 for the exponential and 5000 for E₁.
  - Effect: at the same σ\* the compression doubles, −2.1 % → −4.2 %.
- **F3. The baseline is inconsistent and decides the sign** (verified).
  - α = 0.8 is put in by hand. The model's own s̄ at the resting σ₀ = −0.025 is 0.85, an uncoiled fraction of 0.15.
  - With a self-consistent baseline, the region ahead **expands** unless σ\* > |σ₀| = 0.025 (ρ > 0.65). For example, +35 % inside the domain at ρ = 0.5.
  - Physical reason: positive supercoils first cancel the resting negative supercoiling.
- **F4. The range is too short for the measured readout** (verified).
  - The compression is confined to roughly the first 10–20 kb. At σ\* = 0.01 with E₁, it falls from −4.4 % for the window starting at the fork to −1.0 % at 10 kb and −0.3 % at 20 kb.
  - In the band our earlier runs used for "ahead of the fork" (40-kb pairs centred 25–105 kb ahead; C1/C2 readout), the model predicts only −0.10 to −0.74 pp against the far band.
  - The paper's MD uses a 100 kb decay length ahead.
- **F5. Other assumptions that need stating:**
  - E. coli values (L₀ from Postow 2004, σ₀ from Zechiedrich 2000) are applied to Caulobacter.
  - There is no swivelling of twist behind the fork, although precatenanes are their own slide 6.
  - k_z = v/L per unit Lk₀ depends on the remaining L, so σ\* should too.
  - A quasi-steady state is assumed.
  - The chain is naked DNA, Gaussian with a 100 nm Kuhn length, at 40 kb inside a confined nucleoid.
  - Plectonemes are given zero span.
  - I have not verified their references [2] and the attribution of α ≈ 0.8 to [3].

**Overall:**
- Within their own equations the prediction ranges from +61 % expansion to −13 % compression, depending on choices the PDF does not pin down.
- "2.1 %" is not a robust number. "A good part of the compression is explained by supercoiling" is a hypothesis, not yet a result.

## 3. What our project already has that bears on this

These are earlier results, not rerun today.

**Fork-spread artefact (C1/C2, our runs of the authors' own `ChromMaxEnt4D`, 18–24 Nov):**
- **Setup:**
  - "Truths" are no-mechanics Hi-C maps with the measured fork spread across cells (SD about 220–355 kb).
  - The authors' single-fork inference is then applied to them.
- **Results** (`docs/HARJU_CODE_C2_RESULTS_20261119.md`):
  - The inference produces compaction ahead: near − far is −4 to −7 pp relative to the single-fork null.
  - It also produces extension behind: +2 to +5 pp.
  - Ahead of the fork, the artefact is "as large as the real signal or larger".
- **Caveat:** these are single runs, with 2–4 pp noise between windows.
- **What this means for them:** part or all of the 5 % they try to explain may not be a mechanical signal.
- **Believed, not tested:** a 10–20 kb effect at each cell's own fork, averaged over a fork spread of about 220 kb, would be strongly diluted in the population map.
- **The other direction (C1, `docs/HARJU_CODE_C1_RESULTS_20261118.md`).** Giving the inference the measured fork spread, the real 45-min data give near − far between −1.9 and +0.8 pp, against −7.0 / −3.9 published.
  - The doc's conclusion, marked "believed": the pattern is "largely produced by the single-fork assumption, not required by the Hi-C data".
  - The 30-min result is conditional on fork position (`docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md`).

**We have computed supercoiling profiles ahead of the fork before.** The message says we have not.
- **Signed-σ 1D model** (`docs/SIGNED_SIGMA_1D_RESULTS_20261117.md`):
  - Regime B (barriers every 200 kb) gives near-band −5.9 to −6.8 pp.
  - Its declared calibration protocol **failed**, and "Behind the fork: not explained".
- **Gemini's UTCT, as reviewed** (`docs/CARBON_REVIEW_ROUND3_20261119.md`): with the corrected supercoil diffusion constant, the wave ahead "decays within ~2 kb and cannot reach the 25–105 kb band". This is the same conclusion as F4, reached from a different model.
- **Linking-number argument** (`docs/LINKING_NUMBER_ARGUMENT_20261117.md`): set-point and torque estimates, not a fitted profile.

**Data for T2 exist on disk.** All were checked to exist:
- `Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv`: 40-kb distance per bin, times 0–75 min, from the authors' deposited conformations.
- `analysis/reproduction_bridge_tests/inputs/fork_positions.csv`: fork bins per time.
- `analysis/chromosome_profile_audit/inputs/fork_profiles.csv`: ahead-of-fork profiles in 10-kb steps.

Our model inventory follows in §5.

## 4. Proposed work (each needs a yes)

**Tests**

| | What | Cost | Deliverable |
|---|---|---|---|
| **T1** | Audit note on their model. Profiles vs distance for: as written; corrected sampling (F2); self-consistent baseline (F3); a ρ scan. Mark the 25–105 kb band and the 100 kb decay | ~1 h, seconds of CPU | A 1-page note for the team (md + PDF) and 1 figure |
| **T2** | Their profile against the measured fork-registered 40-kb profile: fit (σ\*, L₀) and report whether any domain size ≤ 20 kb gives the measured amplitude and range. Then convolve with the measured fork spread to see what survives | ~1–2 h, minutes of CPU | Figure and numbers |
| **T3** (optional) | Put their predicted profile into a polymer as fork-registered compaction, make Hi-C with the measured fork spread, and run the authors' inference (our C2 harness on Procida). This is the real end-to-end test | ~2 h setup plus several hours on Procida | Not before tomorrow's call. I recommend deferring it |

**Videos** (mp4, 1440×810, 24 fps, about 10–15 s, their palette: teal, berry, grey, orange)

| | What | Cost |
|---|---|---|
| **V1** | Their mechanism, corrected. A fork moves through topological domains, σ ahead builds to σ\*, plectonemes appear, and the compression profile updates underneath | ~1.5 h |
| **V2** | Our key finding, the fork-spread artefact. Cells with forks at different positions are averaged, then read as one fork, and apparent compaction ahead and extension behind appear from no mechanics | ~1.5 h |
| **V3** (optional) | A 3D polymer movie from one of our existing simulations, if a suitable saved trajectory exists (see §5) | depends |

**Summary for the team:**
- "Our models on one page": each model family in one line, with its result and status.
- A table mapping their slide mechanisms (plectonemes, precatenanes, NAP eviction, topoisomerase, springs) to what we tested.
- A proposed outline for the 2–3 theory + simulation slides.
- Format: md + PDF in `presentation/`.

**Order, given tomorrow's call:** T1, V2 and the summary first; then V1 and T2. The Phase 13 campaign keeps running in the background and is scored when it ends.

**Not done in any case:**
- No edits to their PDF or slides: corrections are proposals to them.
- No message is sent to them; you forward what you want.

## 5. Our model inventory

Compiled from the docs by a read-only search. The key quotes and files were spot-checked: C1 conclusion, Round-3 review, signed-σ verdict, and the data files above. Verdicts are as the docs state them.

**Our own models (October – November)**

| Model | Result as recorded | Verdict | Doc |
|---|---|---|---|
| Authors' code with the fork spread (C1/C2) | The ahead pattern is removed by the spread (C1) and created from no mechanics (C2) | Strongest result; single runs; 30 min depends on fork position | `HARJU_CODE_C1_*`, `HARJU_CODE_C2_*` |
| NAP/GapR recruitment kinetics | Occupancy contrast 0.70 / 0.84 pp; "not chromosome-extension predictions" | Inconclusive for geometry | `kinetic_channels_20261029.md` |
| Collective capture (Gaussian readout) | −1.51 pp vs source −5.55 / −2.70 at 60 min | Fails on amplitude | `analysis/collective_capture/RESULTS.md` |
| Explicit loop readout | −0.30 pp | Fails; not a general no-go | `explicit_loop_readout_20261105.md` |
| 1D GapR/SMC supercoiling | Frozen: −18.8 pp vs −6.6 / −3.2; calibrated: rank-zero Jacobian | Failed | `MODEL_COMPARISON_20261109.md` |
| Signed-σ 1D model | Near band about −6 pp in regime B | Declared protocol failed | `SIGNED_SIGMA_1D_RESULTS_20261117.md` |
| Signed-supercoiling mathematics | Exact symmetry: \|n\|, not the sign, sets extension; cancellation inequality | Proven, conditional on the model | `SIGNED_SUPERCOILING_DERIVATIONS_20261115.md`, `TORQUE_INVERSE_DERIVATION_20261115.md` |
| Closed-domain / localized 3D rod sampling | Supercoiling interactions inconclusive; relaxed patch expands | Inconclusive | `LOCALIZED_PRODUCTION_RESULTS_20261113.md` |
| Fork mechanisms M1–M3 | "not distinguishable from no mechanics" | Not resolved | `FORK_MECHANISMS_RESULTS_20261120.md` |
| Procida inheritance | Control only | No mechanism | `PROCIDA_INHERITANCE_RESULTS_20261109.md` |

**Gemini's models (Phases 1–22 and UTCT), as we reviewed them**

| Model | Review verdict | Review doc |
|---|---|---|
| UTCT-1 to UTCT-5 | "Do not adopt yet"; wave decays within ~2 kb | `CARBON_UTCT_REVIEW_20261118.md`, `CARBON_REVIEW_ROUND2/3_*` |
| Phases 1–9 | "No mechanism claim is established" | `CARBON_REVIEW_ROUND4_20261123.md` |
| Phases 10–13: B_hk loop-extrusion barriers, 50-kb cliff | Overall ranking does not hold. The cliff gain over B_smooth κ32 holds (1.75–1.94×); B_hk² localization not resolved. Being retested in the running campaign | `CARBON_REVIEW_PHASE11_12_20261126.md`, `CARBON_REVIEW_PHASE13_20261127.md` |
| Phases 14–21: forward 3D, S-phase, CID, ParB / Novobiocin | Key claims withdrawn or weak (e.g. "zero-parameter", "equilibrated"); pass windows selected on test data | `MATH_AUDIT_FOLLOWUP_2026-12-03_*`, `BEST_MODELS_PHYSICAL_NOTE_20261203_R4.tex` |
| Phase 22 | Proposed, awaiting confirmation | `PHASE22_RESEARCH_BRIEF_CHECKPOINT_20261205.md` |

**Existing movies, for V3**
- `Reproduction/Figure5/results/20261109/single_source_80min_trajectory.mp4`: the authors' CUDA 3D model as we reproduced it, 80 frames at 5 fps, 1.5 MB.
- `Supercoiling/results/gapr_smc_supercoiling.mp4`: a 1D schematic.
- `Supercoiling/results/source3d_inheritance_cpu_analysis_20261110/chromosome_pair.gif`.

V3 would re-render the first of these in their palette. It shows the authors' model, not a model of ours.

## 6. Approval

On 5 Dec 2026 the user answered "Approve as proposed".
- **Approved:** T1, T2, V1, V2 and the team summary.
- **Deferred:** T3.
- **Optional, not done:** V3.

## 7. Results (5 Dec 2026, after approval)

| Item | Done | Where |
|---|---|---|
| T1 audit note and figure | yes | `TEAM_NOTE_supercoiling_model.pdf`, `results/fig_teammate_supercoiling_audit.pdf` |
| T2 fit to the measured profile, fork-spread proxy | yes | `results/teammate_model_audit.json`; note §4 and the last section |
| V1 video | yes | `presentation/videos_20261205/V1_supercoiling_domains.mp4` |
| V2 video | yes | `presentation/videos_20261205/V2_fork_spread_artefact.mp4` |
| Team summary and slide outline | yes | `presentation/OUR_MODELS_FOR_TEAM_20261205.pdf` |
| T3 | no (deferred) | — |
| V3 | no (optional, not requested) | — |

**T2 numbers** (fit of c₀ + A·exp(−(d − 20)/λ) over 20–300 kb):

| time | right arm λ | left arm λ |
|---|---|---|
| 30 min | 28 ± 17 kb | not determined (± 4928) |
| 45 min | 136 ± 59 kb | 165 ± 228 kb |
| 60 min | 85 ± 26 kb | 163 ± 137 kb |

- **What the model needs:**
  - With exponential sampling the model's decay length equals L₀ = 10 kb (checked to 6·10⁻⁹).
  - Matching the measured range needs L₀ ≈ 100 kb; with that, σ\* = 0.0006–0.0016 gives the fitted amplitude.
- **Fork-spread proxy** (linear; not the inference):

  | | peak | near − far |
  |---|---|---|
  | single fork, corrected | −4.2 % | −0.38 pp |
  | spread, SD 220 kb | −0.25 % | −0.10 pp |
  | spread, SD 355 kb | −0.15 % | −0.03 pp |

## 8. Round 2 (6 Dec 2026): how good are their models, and what to test next

The user asked on 6 Dec: how good are the teammates' models, do we need more, and can we test each type of model they propose, so that the final presentation is solid research.

### 8.1 Everything they claim or propose

| # | Claim / mechanism | Source | Quantitative model given? |
|---|---|---|---|
| C1 | Supercoiling ahead of the fork (plectonemes) gives ≈2.1 % compression, "a good part" of the ≈5 % of Fig. 4D | `Biophysics.pdf`, message | yes (Eqs. 1–20) |
| C2 | The rest (≈3 %) is the **global compression present from the onset of replication (Fig. 4A)**, perhaps from an overabundance of NAPs | message | no |
| C3 | Precatenanes behind the fork | slide 6 | no (video only) |
| C4 | Eviction of bending NAPs (behind the fork) | slide 7 | no (video only) |
| C5 | Topoisomerases (gyrase ahead, Topo IV behind) | slide 8 | no (video only) |
| C6 | MD springs: −10 % / 100 kb ahead, +10 % / 600 kb behind | slide 4 | the authors' phenomenological MD, not a mechanism |
| C7 | "You don't compute the compression profile in front of the fork" | message | — (we did: signed-σ 1D, UTCT review, and T2 now) |

### 8.2 Two checks run this morning (seconds of CPU; verified)

**Check A: C2, "the remainder is global compression".** Code `check_global_compression.py`; output `check_global_compression_output.txt`, `results/global_compression_check.json`. Data: the authors' deposited 40-kb profiles (mean of the two copies) and fork bins.

| t (min) | 0–100 kb ahead (Fig. 4D quantity, mean of arms) | far ahead (> 200 kb, unreplicated) | fork-local excess |
|---|---|---|---|
| 10 | +2.12 % | −2.64 % | (fork near ori) |
| 30 | −4.09 % | −2.81 % | **−1.3 %** |
| 45 | −6.94 % | −1.57 % | **−5.4 %** |
| 60 | −5.29 % | +0.52 % (51 bins) | **−5.8 %** |
| 75 | −5.22 % | no unreplicated bin > 200 kb | — |

- **The global compression is real but transient:** unreplicated DNA far from the forks is 2.6–2.8 % shorter at 10–30 min, 1.6 % at 45 min, and back to +0.5 % at 60 min.
- **C2 holds at 30 min only.** At 30 min most of the 4 % is global and the fork-local part (−1.3 %) is close to their 2.1 %. At 45 and 60 min the fork-local part is 5–6 %, and the global part is 1.6 % or less.
- The first column reproduces the exported Fig. 4D values exactly. It uses the authors' convention, which includes the fork bin (fork bin to +100 kb). A first version of the script excluded the fork bin and came out 0.4–0.6 pp more negative (found in the code review of 6 Dec).

**Check B: C1, like for like.** Their 2.1 % is the 40-kb window that *starts at the fork* (a peak value). Fig. 4D averages over 100 kb ahead. Their model averaged over pairs centred 10–100 kb ahead, at σ\* = 0.0021:
- as written (E₁ sampling): **−0.41 %**;
- corrected (exponential sampling): **−0.97 %** (33-point grid of `band_check.py`; the 19-point grid of `tm3_range_variants.py` gives −1.00 %);
- against a fork-local excess of −1.3 % (30 min) and −5.4 to −5.8 % (45, 60 min), and −5.4 % for Fig. 4D overall.

So, in the same window as the data, their supercoiling model gives roughly 0.4–1 % of the 4–7 % ahead of the fork, before any fork-spread dilution.

### 8.3 How good their models are (verdict so far)

| Claim | Verdict | Status |
|---|---|---|
| C1 supercoiling ahead | Right physics, wrong range: ~10 kb vs the measured 30–165 kb. In the Fig. 4D window it gives 0.4–1 %, not 2.1 %. Sign depends on the baseline (F3); amplitude on an unstated ρ (F1) | verified (T1, T2, check B) |
| C2 global compression | Real in the data (−2.8 % at 30 min) but it fades by 60 min, so it cannot be the remainder at 45–60 min | verified (check A) |
| C3 precatenanes | No model. Our M1 (relaxed behind, restored by gyrase) was indistinguishable from fork spread alone. Sign of the effect on single-sister 40-kb distance not established | not tested quantitatively |
| C4 NAP eviction | No model. Our M2 (eviction with slow reloading) equalled no mechanics on held-out data (3.16 vs 3.17 pp) | tested once, inconclusive |
| C5 topoisomerases | Only as the gyrase set point inside C1 | not tested separately |
| C6 springs | Phenomenology, not a mechanism. Never checked whether a real effect of this size survives the fork spread and the authors' inference | **not tested** |

### 8.4 Proposed tests (each needs a yes)

**Fixed readouts** (declared now, for every test):
- O1: 40-kb relative extension averaged over 0–100 kb ahead (Fig. 4D quantity), per time and arm.
- O2: fork-local excess, O1 minus the far-ahead level (> 200 kb).
- O3: decay length ahead λₐ and behind λ_b (fit c₀ + A·exp(−d/λ), as in T2).
- O4: the post-replication relaxation time, 15.96 min (Fig. 4C). Fork speed from the fork bins is 27.5 kb/min, so 600 kb behind corresponds to about 22 min and 15.96 min to about 440 kb.
- O5: near − far and behind − far after the authors' inference (C1/C2 bands: 25–105 and 195–305 kb).

| | Test | What it answers | Cost |
|---|---|---|---|
| **TM2** | **Behind the fork.** Fit the measured behind profile (λ_b, amplitude, per time and arm). A minimal NAP-eviction model: depleted DNA has a longer segment length b_dep and reloads with time constant τ, so the 40-kb change is √(1 + (b_dep/b₀ − 1)·e^(−d/vτ)) − 1. Fit τ and b_dep/b₀; compare τ with 15.96 min (Fig. 4C). Plausibility of b_dep/b₀ and τ only from references found in your Zotero library; otherwise stated as unverified | Can NAP eviction give +10 % behind with the right range and timing? | ~1 h, seconds of CPU |
| **TM3** | **Ahead of the fork: what would give a ~100-kb range.** Their model with (i) mean domain size L₀ scanned 10–200 kb; (ii) broad domain-size distributions at fixed mean 10 kb (log-normal, power-law tail); (iii) supercoil diffusion with a gyrase sink, range √(D/k_g), with D from our Round-3 review. Report the σ\* needed for the measured amplitude in each case | Is there any physically reasonable supercoiling variant with the right range? | ~1 h, seconds of CPU |
| **TM4** | **End-to-end through the authors' pipeline** (the deferred T3). Our Gaussian population layer with a fork-registered bond-length change in each cell (its own fork), the measured fork spread, then the authors' unmodified single-fork inference. This is the validated C2-B / `infM` harness on Procida. Truths: (m1) the authors' MD springs, −10 %/100 kb ahead and +10 %/600 kb behind, as a **positive control**; (m2) their supercoiling, corrected, L₀ = 10 kb; (m3) supercoiling with the TM3 range; (m4) m3 ahead + TM2 NAP eviction behind. 30 and 45 min, spread only; nulls from C2-B reused. 2 seeds each | Which mechanism, passed through the paper's own pipeline, reproduces the published numbers? Does a real fork-local effect even survive the fork spread? | ~2 h setup; 16 runs × 1 node (30 threads, Slurm Short), the same job size as the C2 runs. Results tonight or tomorrow, before Monday's rehearsal |
| **TM5** (optional) | **Precatenanes in 3D.** Two sister chains with a fixed intertwining number, coarse-grained, measure the single-sister 40-kb distance. Gives only the sign and rough size | Do precatenanes extend or compact a sister? | ~3–4 h setup, local CPU. I recommend deferring it |
| **S2** | Update the team note and summary with a **mechanism scorecard** (one figure: each mechanism against O1–O5), and a video V3 of the TM4 result if it is clear | Material for the 2–3 theory slides | ~1–2 h after TM2–TM4 |

**Acceptance rule for TM4** (declared before running): a mechanism "reproduces the data" if, after inference, its near − far and behind − far are within 3 pp (the C2 window noise) of the real-map inference (`inf_real`) on both arms at both times, and its truth profile matches O1 and O3 within the T2 fit errors. Anything else is reported as "does not reproduce", with the numbers.

**Non-goals:** no change to the authors' code or to the teammates' files; no claims about molecular parameters beyond the references we can verify; no messages to the teammates.

**Order:** TM2 and TM3 first (ready before this afternoon's call), then TM4 on Procida, then S2. The Phase 13 campaign keeps running locally and is scored when it ends.

### 8.5 Approval

On 6 Dec 2026 the user answered "TM2, TM3, TM4 + scorecard".
- **Approved:** TM2, TM3, TM4 and S2 (scorecard, note update, V3 video if TM4 is clear).
- **Deferred:** TM5.
- Later the same day the user added: Procida can be used freely for many hypotheses; what matters is that the candidates are physically sensible.

## 9. Round 2 results and the TM4 candidate set (6 Dec 2026)

### 9.1 TM2: behind the fork (verified; `tm2_behind_fork.py`, `tm2b_behind_global.py`)

- **The extension behind the fork is not a relaxation from the fork.** Per-arm exponential fits do not converge (decay length at the upper bound in 7 of 8 cases).
- **Shape of the measured profile** (deposited model means, mean of the two copies): a plateau of +6 to +9 % at 30 min and +3 to +5 % at 45–75 min over most of the replicated DNA, lower in the first 50 kb behind the fork at 45 and 60 min (−0.4 to +2.8 %) and falling to about 0 within roughly 250 kb of ori.
- **Global fits, 30–75 min, both arms** (n = 1068 bins; left-arm distances use the mirror convention, bin b ↔ 407 − b):

  | Description | parameters | RMS (pp) | AIC |
  |---|---|---|---|
  | age since replication, c + A·exp(−age/τ) | 3 | 2.43 | −7937 |
  | age with per-time amplitude | 5 | 2.36 | −7997 |
  | per-time plateau | 4 | 2.84 | −7601 |
  | per-time amplitude × (1 − exp(−x_ori/ℓ)) | 5 | **2.09** | **−8250** |

  The age fit gives τ = 66 min (76 min before the left-arm bin correction of the code review), not the 16 min of Fig. 4C. Position relative to ori describes the data better than age, but all four are close to the 2-pp noise.
- **The two sister copies differ in the deposited model:** copy 2 is longer than copy 1 behind the fork by 3.2 pp (30 min), 2.2 (45), 1.1 (60 and 75). Hi-C cannot tell sisters apart, so this asymmetry comes from the model (its ori-separation constraint), not directly from data. A symmetric mechanism (NAP eviction, supercoil relaxation) cannot produce it.
- **Verdict for the teammates' slide 7:** a NAP-eviction model with exponential reloading from the fork does not match the shape behind the fork.

### 9.2 TM3: supercoiling range (verified; `tm3_range_variants.py`)

Mean over pair centres 10–100 kb ahead (the Fig. 4D window), α = 0.8, corrected sampling:

| Variant | mean length left ahead | at σ\* = 0.0021 | σ\* needed for −5.4 % |
|---|---|---|---|
| exponential domains, 10 kb (theirs) | 10 kb | −1.0 % | **not reachable** (tested up to σ\* = 0.3) |
| exponential, 25 kb | 25 kb | −3.4 % | 0.0047 |
| exponential, 50 kb | 50 kb | −6.8 % | 0.0015 |
| exponential, 100 kb | 100 kb | −10.7 % | 0.0009 |
| log-normal, mean 10 kb, shape 1.0 | 14 kb | −1.6 % | 0.072 |
| log-normal, mean 10 kb, shape 1.5 | 47 kb | −4.2 % | 0.0031 |
| log-normal, mean 10 kb, shape 2.0 | 273 kb | −7.5 % | 0.0013 |

- With 10-kb exponential domains the model cannot give the Fig. 4D value at any σ\*.
- **A broad distribution of domain sizes with the same 10-kb mean can.** The fork is more likely to sit in a long domain (length-biased), so the range is set by E[L²]/2E[L], not by the mean.
- Diffusion through barriers with a gyrase sink (D = 60 kb²/min from our Round-3 review): a 100-kb range needs a supercoil lifetime of 167 min; 30 kb needs 15 min. Not pursued.

### 9.3 TM4 candidate set (declared before the runs; `tm4/tm4_prepare.py`)

Each is a per-cell length-factor field on the no-mechanics population layer (measured fork spread), turned into Hi-C and analysed by the authors' unmodified single-fork inference (the validated C2-B pipeline). 30 and 45 min; one run each (about 1 h 45 on one Procida node).

| Name | Mechanism | Parameters (fixed in advance) | Physical idea |
|---|---|---|---|
| N1 | Authors' MD springs | −10 %/100 kb ahead, +10 %/600 kb behind | positive control: does a real effect of this size survive? |
| SC10 | Teammates' supercoiling, corrected | σ\* = 0.0021, 10-kb domains | plectonemes ahead, as they wrote it |
| SC100 | Supercoiling, 100-kb domains | σ\* = 0.0009 | few, strong barriers |
| SCLN | Supercoiling, broad domain sizes | log-normal, mean 10 kb, shape 2; σ\* = 0.0013 | heterogeneous barriers (TM3) |
| NAP16 | NAP eviction with reload | +10 % at the fork, τ = 16 min | teammates' slide 7 with the Fig. 4C time |
| PLAT | Uniform +5 % on replicated DNA | — | the plateau seen in TM2 (e.g. compaction factors diluted over twice the DNA) |
| PULL | +10 % on one sister only | — | ori-pulling tension on the translocated sister; same mean as PLAT |
| GLOB | Unreplicated DNA shorter everywhere | −2.8 % (30 min), −1.6 % (45 min), measured far-ahead levels | teammates' "global compression"; no fork-local term |
| SCLN+NAP16 | combination | as above | their full story, best versions |
| SCLN+PLAT+GLOB | combination | as above | the shape the data show |

References from earlier runs: `infB_spread` (no mechanics), `infB_single` (single-fork null), `inf_real` (real maps), `infM_M2k04` (NAP titration).

**Approximations:** σ\* of SC100 and SCLN was tuned with TM3's estimator; the cell-averaged variance used in the truths gives about −5.2 % and −5.1 % in the Fig. 4D window instead of −5.4 % (code review, after submission); the Gaussian layer is not a real chromosome (C2-B caveat); supercoiling enters as the cell-averaged variance factor 1 + (r − 1)·P(domain reaches s), not as a random barrier per cell; literature values behind σ\*, domain sizes and NAP times were not checked.

### 9.4 TM4 results and the mechanism scorecard (6 Dec 2026, evening)

**Runs.** 20 of 20 inference jobs completed on Procida (120 rounds each, about 1 h 40 per run); readout with `c1_readout.py` as deployed on Procida on 20 Nov, the version that produced `c2_readout.json` (job 69846). Near-diagonal fit over the last 40 rounds is 0.148–0.182, inside the range of the reference runs (0.12–0.19). Scripts: `tm4/tm4_compare.py`, `tm4/tm4_scorecard.py`; numbers: `tm4/results/tm4_compare.json`; figure: `tm4/results/tm4_scorecard.png`.

**Declared rule: no candidate reproduces the data.** Contrasts within 3 pp of `inf_real`, out of 8 (near − far and behind − far, two arms, 30 and 45 min):

| Candidate | within 3 pp | largest difference | RMS difference |
|---|---|---|---|
| no mechanics, fork spread (`infB_spread`) | 2/8 | 6.2 pp | 4.6 pp |
| N1, authors' springs (positive control) | 3/8 | 5.2 | 3.7 |
| SC10 (teammates, corrected) | 3/8 | 6.3 | 4.2 |
| SC100 | 2/8 | 6.9 | 4.9 |
| SCLN | 3/8 | 7.4 | 4.7 |
| NAP16 | 4/8 | 5.4 | 3.3 |
| PLAT | 5/8 | 5.3 | 3.3 |
| PULL | 2/8 | 5.2 | 4.1 |
| GLOB | 2/8 | 7.3 | 4.8 |
| SCLN + NAP16 | 3/8 | 5.8 | 3.9 |
| SCLN + PLAT + GLOB | 4/8 | 5.7 | 3.6 |
| earlier run: M2, NAP titration κ = −0.4 | 6/8 | 3.9 | 2.7 |

**The positive control is strongly attenuated behind the fork and not detectable ahead.** N1 puts about −4.5 pp ahead and +8.5 pp behind in every cell (bands registered to the cell's own fork). After the inference, N1 differs from the no-mechanics run by −0.0 / +2.0 pp ahead and +0.4 / +0.8 pp behind at 30 min (right / left arm), and by −0.2 / +1.8 and +0.1 / +1.6 pp at 45 min. The positive left-arm values are shared by the candidates (mean over the ten: +1.3, +2.3 and +1.7 pp on three left-arm contrasts), so they most likely come from the single no-mechanics reference run, not from N1; relative to the other nine candidates N1 differs by at most 1.1 pp. Over all 10 candidates, the effect after inference regressed on the per-cell truth has slope 0.04 ± 0.15 ahead and 0.10 ± 0.05 behind (residual scatter 1.0–1.6 pp; the 40 points per fit share one reference run, so the errors are too small).

**Why (computed from the truths, not from the inference).** Averaged over the measured fork spread and registered to the authors' single fork, N1's −4.5 pp ahead becomes +1.5 to +1.7 pp (cells whose fork is further along put replicated, extended DNA into the "ahead" band), and its +8.5 pp behind becomes +4.3 pp. Against this population-mean truth the slope is 0.52 ± 0.30 ahead and 0.19 ± 0.09 behind. So ahead of the fork the output is compatible with the population-mean expectation (which has the opposite sign to the per-cell effect); behind the fork about a fifth of the expected +4.3 pp appears. The earlier M2 run fits this: its truth is +36 pp per cell and +20 pp in the population mean, and its effect after inference is +3.0 to +4.4 pp.

**Consequences.**
- In this test the ten candidates are not separable: per contrast they span 1.4–4.1 pp, and two candidates with identical copy-averaged truth (PLAT and PULL) differ by up to 4.1 pp. The window half-difference (up to 2.4 pp) is a lower bound on the run-to-run noise.
- O5 neither supports nor excludes any of the mechanisms. No ranking is claimed.
- The ten candidates and the no-mechanics run all miss the 30-min pattern of the real maps: behind +11.5 / +9.3 pp (real) against +3.0 to +6.5 pp, and ahead −1.0 / −3.5 pp against −3.9 to −8.4 pp. At 45 min the right arm of every candidate is within 2.1 pp of the real maps. M2 (a much larger effect, +36 pp per cell) matches at 30 min and misses at 45 min.
- PULL (one sister only): the readout averages the two copies, so whether the inference shows a sister asymmetry was not tested.
- The second clause of the acceptance rule (truth against O1 and O3) was not evaluated, because no candidate passes the first.

**Scorecard** (O1–O4 from the deposited profiles, TM2 and TM3; O5 from this section):

| Mechanism | Amplitude ahead (O1, O2) | Range (O3) | Behind: shape and timing (O3, O4) | After the authors' inference (O5) |
|---|---|---|---|---|
| Supercoiling, 10-kb domains (teammates) | −1.0 % in the Fig. 4D window; −5.4 % not reachable at any σ\* | 10 kb against 85–165 kb | none | 3/8; not separable from no mechanics |
| Supercoiling, 100-kb domains | −5.2 % at σ\* = 0.0009 (tuned) | 100 kb by construction | none | 2/8; not separable |
| Supercoiling, broad domain sizes | −5.1 % at σ\* = 0.0013 (tuned) | long tail, mean length left 273 kb | none | 3/8; not separable |
| NAP eviction, 16-min reload | none | — | exponential from the fork does not fit; age fit gives 66 min, not 16 | 4/8; not separable |
| Plateau +5 % on replicated DNA | none | — | matches the measured plateau by construction; not a mechanism | 5/8; not separable |
| One sister +10 % | none | — | same mean as the plateau; copy asymmetry in the deposited model is 1–3 pp | 2/8; asymmetry not tested |
| Global compaction of unreplicated DNA | explains 30 min (−2.8 of −4.1 %), not 45 or 60 min (−1.6 of −6.9 %, +0.5 of −5.3 %) | no fork-local term | none | 2/8; not separable |
| Authors' springs (their MD) | −10 % by construction | 100 kb by construction | +10 % over 600 kb by construction | 3/8; behind, about a fifth of the expected change appears; ahead, not detectable |

**Limits.** One run per candidate and time, and one no-mechanics reference run (the brief's "2 seeds" was reduced to one before submission, section 9.3); the Gaussian population layer is not a real chromosome; the 3-pp tolerance is the C2 window noise, not a confidence interval; the truth contrasts use Gaussian scaling (distance ∝ mean λ over the 40-kb window).

## 10. TM4b: the same targets through the fork-spread-aware inference (declared 6 Dec 2026, before the runs; approved "Yes, run it")

**Question.** TM4 could not separate the mechanisms because spread forks were analysed as one fork. Does the authors' inference, given the measured fork spread (the C1 switch: one fork per thread, 30 threads), recover a fork-local mechanism that is really there, and do the best candidates then match the real maps?

**Runs.** 5 targets × 2 times (30, 45 min) × 3 replicate runs = 30 jobs, one Procida node each, about 1 h 40 per job.

| Target | Hi-C map | Why |
|---|---|---|
| NOMECH | `infB_spread` (Gaussian truth, fork spread, no mechanics) | reference |
| N1 | TM4 N1 (authors' springs in every cell) | positive control: is there power? |
| SCLN | TM4 SCLN (supercoiling, broad domain sizes) | best version of the teammates' model |
| SCLNPLATGLOB | TM4 SCLN + plateau behind + global | the shape the deposited profiles show |
| REAL | the real processed maps (`inf_real` input) | comparator, same protocol |

**Protocol.** As TM4 / C2-B (cold start from the t = 0 energies, Hi-C learning rate 0.05, ori separation learned, 10⁹ burn-in + 120 × 2·10⁷ moves), with one change: the per-thread fork table of the C1/C2 spread runs (`fwd_spread_{30,45}`; 30 min centred on the authors' fork). The authors' code is not changed. Replicates differ only in the random seed, which the code takes from the start time; jobs are staggered by 45 s so no two share thread seeds. Script: `tm4b/procida_scripts/tm4b_submit.sh`.

**Readout.** The existing readout, bands registered to each thread's own fork (near 25–105 kb ahead, far 195–305 kb, behind 40–300 kb), 40 kb, mean of the last two 20-round windows per run, then mean and standard error over the 3 replicates. Effect of a mechanism = target − NOMECH. Expected values in this frame are the "own fork" truths of §9.4 (N1: −4.5 pp ahead, +8.5 pp behind).

**Decision rules (fixed now).**
- **Power:** the positive control is "recovered" if, at both times, the arm-averaged N1 effect is negative ahead and positive behind, each at least 2 standard errors from zero and at least half of the truth (−2.2 pp, +4.2 pp). If not, the pipeline has no power at this size and the other targets are reported without verdicts.
- **Detection:** SCLN and SCLNPLATGLOB are "detected" if their arm-averaged effect is at least 2 standard errors from zero with the sign of the truth, on each contrast where the truth is not zero.
- **Match to the data:** a target "reproduces the real maps" if all 8 contrasts (2 bands × 2 arms × 2 times) of its replicate mean are within 3 pp of the REAL replicate mean.
- The replicate standard deviation is reported as the run-to-run noise; it also tells how far the single-run TM4 numbers can be trusted.

**Limits known in advance.** Three replicates give rough standard errors; the Gaussian truth is not a real chromosome; the spread-aware model fitted the real maps less well than the single-fork model in C1.


### 10.1 Partial results, 6 Dec 2026, 14:30 (18 of 30 runs: NOMECH, N1, SCLN; 3 replicates each at 30 and 45 min)

Status: verified numerically (`tm4b/tm4b_compare.py`, output `tm4b/tm4b_compare_partial_output.txt`, readouts in `tm4b/results/tm4b_readout/`). SCLNPLATGLOB and REAL were still running; the match rule is therefore not evaluated here. All 18 runs completed 120 rounds; near-diagonal fit over the last 40 rounds 0.21–0.26 (the single-fork runs on the same maps: 0.17–0.18).

**Power rule: not met (0 of 4).** Arm-averaged N1 − NOMECH, mean ± SE over 3 replicates, pp [own-fork truth]:

| | 30 min | 45 min |
|---|---|---|
| ahead (near − far) [−4.5] | +1.26 ± 0.32 | +0.43 ± 0.45 |
| behind (behind − far) [+8.5] | +0.18 ± 0.65 | +0.42 ± 0.40 |

By the rule declared above, the pipeline has no power at this size and SCLN is reported without a verdict: SCLN − NOMECH = +0.42 ± 0.25, −0.53 ± 0.62 (30 min ahead, behind), +0.11 ± 0.19, +0.28 ± 0.10 (45 min) against truths −2.7 and +2.0.

**Run-to-run noise.** Replicate SD of one contrast: median 0.71 pp, maximum 1.68 pp. This is seed-to-seed noise only (the replicates share one input map; n = 3); the resulting standard errors (0.2–0.7 pp) are far below the expected 4.5 and 8.5 pp.

**No-mechanics reference under the two protocols** (near − far, right / left arm): single-fork inference (TM4, `infB_spread`, one run) −4.71 / −7.81 pp at 30 min and −5.04 / −8.17 pp at 45 min; spread-aware inference (this section, 3 runs) −0.24 / −0.43 pp at 30 min and −2.12 / −0.94 pp at 45 min. The apparent compaction ahead of the fork that the single-fork inference returns from a map without mechanics is removed at 30 min and reduced at 45 min when the fork spread is given (one run against three; the spread-aware fit is worse, see above). The spread-aware reference is itself biased behind the fork: behind − far for NOMECH is −1.7 / −1.3 pp at 30 min and −7.8 / −6.3 pp at 45 min (single-fork: +6.0 / +3.4 and +3.2 / +1.4 pp).

**Per-thread dependence (numerical observation).** In the NOMECH runs the behind-band level of a thread correlates with that thread's fork position: r = −0.82 (30 min) and −0.73 (45 min) over 90 thread values each. The authors' code holds one interaction-energy matrix in genomic coordinates for all threads (`Interaction_E`, declared once in `main.cpp`); a fork-relative effect is then averaged over forks hundreds of kb apart. This is a plausible reason for the missing power; it is not demonstrated here.

**Replicate independence.** Start times of two replicates (NOMECH 30 min, s2 and s3) differ by 11 s, less than the intended 45 s, so 19 of 30 thread seeds coincide in value but on different threads (different fork positions). Their per-thread 40-kb band values are uncorrelated at that thread shift (r = 0.03), against 0.15–0.50 at the same thread for all 18 replicate pairs (same fork position). The 45 s stagger therefore did not guarantee distinct seed values, because SLURM start times differed; the check is `tm4b/tm4b_replicate_independence.py` with `tm4b/start_epochs.txt`. The detection rule in `tm4b_compare.py` treats an own-fork truth below 0.5 pp as zero; this threshold was not declared in advance and does not bind (all truths are at least 1.95 pp).

**Follow-up queued (not a result).** Band levels show that the real maps (single-fork protocol) sit about +7 pp above every Gaussian synthetic run behind the fork at 30 min, that no TM4 mechanism moved that level by more than about 1 pp, and that the no-mechanics truth built with the authors' polymer and no sister-sister energy (`infA_spread`) differs from the Gaussian one (`infB_spread`) by about +4 pp there (these two truths differ in more than sister contacts). Two no-mechanics Gaussian truths with sister cohesion times ×0.25 and ×4 (`infM_COH025`, `infM_COH4`, made with `stage2_prepare.py`) were queued under the single-fork protocol (`tm4b/procida_scripts/coh_submit.sh`, jobs 69879–69882).

### 10.2 Final results, 6 Dec 2026, 21:35 (all 30 runs; 3 replicates per target and time)

Status: verified numerically (`tm4b/tm4b_compare.py`, output `tm4b/tm4b_compare_output.txt`; all 30 runs completed 120 rounds). The N1 and SCLN numbers of 10.1 are unchanged.

**Power rule: not met (0 of 4)**, as in 10.1. **Detection rule:** no verdicts (power rule not met); SCLNPLATGLOB − NOMECH = +0.16 ± 0.65, +0.23 ± 0.71 (30 min ahead, behind), +0.51 ± 0.87, +0.75 ± 0.46 (45 min) against own-fork truths −2.6 / +9.7 and −2.7 / +8.5.

**Match rule: no target reproduces the real maps** (all 8 contrasts within 3 pp of the REAL replicate mean): NOMECH 4/8 (max 4.5 pp), N1 4/8 (4.9), SCLN 4/8 (5.3), SCLNPLATGLOB 5/8 (4.9). Every miss is a behind-fork contrast.

**Real maps against the no-mechanics reference, spread-aware inference** (REAL − NOMECH, pp; right / left arm; SE of the difference 0.4–1.0):

| | 30 min | 45 min |
|---|---|---|
| ahead (near − far) | −0.1 / +0.5 | 0.0 / +0.6 |
| behind (behind − far) | +4.0 / +4.5 | +3.8 / +4.5 |

Ahead of the fork the real maps are within 0.62 pp of the no-mechanics reference on all four contrasts (REAL near − far: −0.3 / +0.1 pp at 30 min, −2.1 / −0.3 pp at 45 min). Behind the fork the real maps exceed the reference by about 4 pp at both times and on both arms. Reading: once the fork spread is modelled, the real maps do not require compaction ahead of the fork; a behind-fork excess of about 4 pp remains, and no tested target accounts for it. Limits: the reference is a Gaussian synthetic truth; the spread-aware fit is worse near the diagonal than the single-fork fit (real maps 0.21–0.24 against 0.12–0.14; synthetic 0.23–0.26 against 0.17–0.18); the raw REAL contrasts are not zero (near − far −2.1 ± 0.4 pp at 45 min on the right arm; behind − far −4.0 / −1.8 pp at 45 min), the statement is relative to the reference; only three mechanism targets were run under this protocol; the single-fork inference of the real maps itself gives −1.0 / −3.5 pp ahead at 30 min, less than the synthetic −4.7 / −7.8; the method returned under 1 pp from a true +8.5 pp behind the fork, so the size of a real extension cannot be read from the 4 pp.

**Run-to-run noise (15 groups of 3):** replicate SD of one contrast, median 0.76 pp, maximum 1.97 pp.

**Sister-cohesion follow-up (single runs, single-fork protocol; readouts in `tm4b/results/coh_readout/`).** Behind-band level (40 kb, pp, right / left arm) for no-mechanics Gaussian truths with cohesion times ×0.25, ×1 (`infB_spread`), ×4: 30 min +2.0 / +0.8, +0.5 / +0.1, −0.3 / −1.2; 45 min −0.3 / +0.3, −2.4 / −2.1, −2.0 / −1.9. The real maps give +7.3 / +7.4 and +2.7 / +4.3. Shorter cohesion raises the behind-fork level by 0.7 to 2.4 pp, in the hypothesised direction; a 16-fold change in cohesion time moves it by about 2 pp at 30 min, so cohesion time alone does not account for the real level. One run per condition; the window half-difference of the behind level is up to 0.8 pp.
