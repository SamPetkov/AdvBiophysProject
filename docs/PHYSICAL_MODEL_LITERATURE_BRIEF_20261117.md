# Brief: a literature-grounded physical model of the fork pattern

17 November 2026. **Draft for confirmation. Nothing below has been run.**

This follows the [1D signed-σ results](SIGNED_SIGMA_1D_RESULTS_20261117.md).
The model machinery works. Its open problem is that its key numbers are guesses:

- native σ0;
- domain sizes;
- topoisomerase rates;
- stall torque;
- the σ → distance map.

This brief replaces those guesses with literature values where they exist. It
then tests whether a physically specified model explains Harju's pattern.

## 1. Question and deliverables

**Question.** Is there a model that explains Harju's 40-kb pattern sensibly,
without per-time gains? The model must:

- be physically specified;
- take its parameters from the literature wherever possible;
- cover replication topology (fork, topoisomerases, GapR, domains, sisters).

The pattern to explain covers ahead and behind, both arms, 10–75 min. The
second question is which ingredients are *necessary*.

**Deliverables.**

1. **Literature ledger.** Files: `literature/physical_model_20261117/`
   (`references.bib`, `reading_ledger.json`, `README.md`). For each question in
   §3 it records:
   - value or claim, organism, assay, page/figure;
   - access level: full text, abstract only, or not obtained.
   Values that cannot be found are recorded as missing, not guessed.
2. **Model specification.** File: `docs/PHYSICAL_MODEL_SPEC_<date>.md`.
   - Equations, units, boundary conditions.
   - Every parameter labelled *literature* (with source and range), *E. coli
     proxy* (flagged), or *free*.
3. **Simulations** with the existing tested 1D solver, extended only as the
   spec requires:
   - an ablation table;
   - a declared fit;
   - held-out scores against the nulls N0/N1/N2;
   - a GapR-depletion prediction.
4. **Results note and figure.** Failures are reported first.

## 2. Definitions and fixed conventions (unchanged)

- **Observable:** Harju's mean Euclidean distance between endpoints 40 kb (and
  20/80 kb) apart, relative to the same loci at t = 0. Source: the deposited
  MaxEnt ensembles, as in `analysis/signed_sigma_1d_20261117/data.py`.
- **Fork kinematics:**
  - v = 27.6 kb/min, initiation 3.4 min, both from Harju's inferred mean forks;
  - near band 25–105 kb, far band 195–305 kb.
- **Supercoiling:**
  - σ = (Lk − Lk0)/Lk0;
  - torque τ = kBT·P·ω0·σ for plectonemic DNA.
- **Nulls:**
  - N0: no change;
  - N1: Harju Eq. 5;
  - N2: fitted exponential.
- **Time:** minutes. **Genomic distance:** kb.

## 3. Literature questions

These are the parameters and claims the model needs. *In repo* means already
in `literature/*/references.bib`. *Candidate* means recalled and not yet
verified; it is not a citation until checked.

| # | Question | What it fixes in the model | Starting sources |
|---|---|---|---|
| Q1 | In-vivo σ in *Caulobacter*: free vs constrained; response to gyrase inhibition | σ0; c0 of the observation map | Candidates: plasmid-topoisomer / psoralen studies (E. coli: Visser 2022 psoralen landscape, to verify) |
| Q2 | Topological domain sizes and barriers. Are they sealed on a minutes scale? What makes them? | Barrier spacing, permeability | In repo: Le & Laub 2016 (CID boundaries from transcription), Postow 2004, Bignaud 2024. Candidate: Le et al. 2013 Science (Caulobacter Hi-C, CIDs, novobiocin) |
| Q3 | Torsion handling at the fork. Covers stall torque, fork rotation, precatenane formation, and in-vivo topo IV vs gyrase. Also topo IV's preference for positive supercoils and where topo IV sits relative to the replisome | Torque cap; split between swivel and removal; removal rates | In repo: Postow 2001 (DOI already cited), Jia 2025, Retzer 2026. Candidates: Cebrián 2015, Schalbetter 2015, Stone 2003 |
| Q4 | GapR relative to the fork: where it binds, how fast it re-binds after fork passage, and the effect of depletion on fork speed | GapR-dependent removal; its timing | In repo: Arias-Cartin 2016 (GapR dynamics on fork passage), Guo 2018, Guo 2021 (GapR-seq), Lourenço 2020, Wei 2026 |
| Q5 | Behind the fork: how long precatenanes last, NAP (HU, GapR) reloading kinetics, and sister cohesion/separation timing in *Caulobacter* | Behind compartment (the side the 1D model fails) | Harju refs 73/74 (to locate). Candidate: Viollier 2004 (sequential locus segregation) |
| Q6 | Supercoiling → geometry at the 10–100 kb scale: measured or simulated compaction vs σ | Shape and size of g(σ); this is the weakest current assumption | In repo: Krajina 2016, Vanderlinden 2022. Candidate: Le 2013 novobiocin Hi-C |
| Q7 | Transcription supercoiling during the cell cycle: twin domains, genes switched on after initiation, head-on conflicts | Possible time-dependent source that could explain the 10 → 30 min change | In repo: TORCphysics 2026, Bignaud 2024, Le & Laub 2016 |
| Q8 | Synchrony: spread of initiation times and fork positions in synchronised swarmer cells | Whether the 10-min extension is real (the main threat) | In repo: Jensen 2001, "Chromosome organization shapes replisome dynamics in Caulobacter" (2024). Plus Harju SI fork inference |

**Method.** Four parallel literature agents, each covering two questions:

- Q1+Q6
- Q2+Q7
- Q3+Q4
- Q5+Q8

Each agent:

- uses web search and primary full text where accessible;
- records the exact passage location;
- uses no secondary-source numbers without saying so.

I then check every value used in the model against its source before it
enters the spec. Unverifiable items stay out.

## 3b. Audit of Harju et al. for omissions (Stage A0)

**Goal.** Find places where the paper's argument leaves out physics it
relies on, or where text and numbers disagree. Each item gets one of three
statuses:

- **confirmed:** the text, SI or code shows it, and v1/v2 are reconciled;
- **not an omission:** addressed somewhere we had not read;
- **unresolved.**

**Before anything is called a mistake:**

- obtain the latest bioRxiv version. The repo has only the 8 April 2025 v1
  reconciled.
- read the SI sections and the pinned author code for each item.

Candidates found so far are listed below. They come from re-reading the v1
main text and Methods (lines cited are in `.cache/papers/harju_v1.txt`) and
from earlier repo audits. **These are hypotheses, not established errors.**

| # | Candidate | Where | Why it matters |
|---|---|---|---|
| H1 | **Missing negative baseline.** The paper uses native negative supercoiling *compacting* DNA (gyrase inhibition +5 % volume, ref. 73; native supercoiling −8 % Rg, ref. 74) as the magnitude argument. But it adds the fork's positive turns as if onto relaxed DNA. The first positive turns cancel native supercoiling and should *extend* DNA before any compaction | Main text, "Positive supercoiling could cause compaction…" (≈ l. 970–1012) | Predicts early extension ahead. Their own inferred data show it at 10 min; their Eq. 5 cannot produce it |
| H2 | **Newly replicated DNA also loses native supercoiling.** Extension behind is attributed only to NAP eviction (RED). Newborn DNA that is relaxed or precatenated loses the same native supercoil compaction (refs. 73/74 magnitudes). Precatenanes and fork rotation are not mentioned anywhere in the v1 text (searched: "precatenan", "catenan" — 0 hits) | RED section; Methods | A second behind mechanism, tied to the same number as H1 |
| H3 | **Barrier size inconsistent with the imposed profile.** The text expects accumulation in "a small region" with barriers every ~10 kb (refs. 19, 72; E. coli). Methods (l. 1405–1420) say CIDs are ~100 kb. Eq. 5 imposes compression with a 100 kb decay length | Main text l. 983; Methods l. 1405–1458 | 10-kb domains cannot give a 100-kb compaction footprint. Our 1D model needs ~200-kb sealed domains |
| H4 | **Fig. 4D averaging rule.** The caption says "data-points for t ≥ 10". The source export (reproduced in `Reproduction/Figure4D`) averages strictly t > 10 (30–75 min): −5.38 %. Including 10 min gives −3.88 % | Fig. 4D caption l. 917–918; our reproduction | The "approximately constant for t ≥ 10" claim depends on leaving out the 10-min point |
| H5 | **Gyrase only.** Removal ahead is attributed to recruited gyrase. Topo IV (positive-supercoil relaxation; GapR stimulates it ~4×, Guo 2018) and fork rotation are not considered | Main text l. 978–991 | Changes removal timing and where the turns end up |
| H6 | **Recompaction timescale.** NAP re-compaction in vitro takes up to ~60 min (refs. 63/64), against the 10–20 min inferred; the paper calls them consistent | l. 940–950 | Behind recovery may need a mechanism faster than NAP rebinding |
| H7 | **Fork positions are population means.** These come from a 350-kb-smoothed fit (SI Fig. S2). Cell-to-cell spread of fork positions is not propagated into fork-registered profiles | SI §2, Fig. S2 | Asynchrony can mix ahead and behind, especially at 10 min |
| H8 | **Global density change.** As DNA doubles, the far region also moves (−4 % at 30 min in our extraction). Fork-local effects are not separated from global ones | Fig. 4 analysis | Raw values vs contrasts can change the sign of "ahead" effects |
| H9 | **Minor notation issues** already logged: τ0 in Eq. S10 vs S11; the mass/friction rescaling statement; three negative fitted times in Table S2 | [SOURCE_METHODS_AUDIT_20261109](SOURCE_METHODS_AUDIT_20261109.md); Table S2 reproduction | Reproducibility, not mechanism |

**Deliverable:** `docs/HARJU_OMISSIONS_AUDIT_<date>.md`.

- Each item: status, exact quote location in v1 and v2, SI and code check,
  and the consequence for the model.
- Items H1, H2 and H3 feed directly into the model spec as tests:
  - H1: does including σ0 explain 10 min?
  - H2: does a precatenane/relaxation behind term explain the time course?
  - H3: what domain size is required?

## 4. Candidate models

These are genuinely distinct routes, kept alive until tested.

- **R1 — sealed twin-domain topology (extends regime B).** Ingredients:
  - signed σ;
  - literature domain sizes and permeability;
  - fork swivel above a torque threshold, putting precatenanes behind;
  - an explicit behind compartment: precatenane removal by topo IV plus NAP
    reloading;
  - removal ahead whose time dependence comes from GapR/topo recruitment
    kinetics (Q4), not fitted per time.
- **R2 — transcription-coupled supercoiling.** R1 plus cell-cycle
  transcription sources and transcription-defined boundaries (Q2/Q7). Only if
  usable expression and position data exist; otherwise reported as not
  feasible.
- **R3 — no-supercoiling control.** NAP eviction/rebinding only (Harju's
  explanation), with literature binding kinetics. This shows whether
  supercoiling is needed at all.

**Amendment (same day, user request).** GapR is one candidate, not the frame.
R1 is tested with and without GapR terms. The following alternative
hypotheses are kept alive on equal footing. Each is scored on the same
features and ablated in the same way.

| # | Alternative | What it would explain | Model form |
|---|---|---|---|
| R4 | **Native-baseline supercoiling, no GapR:** R1 with gyrase/topo IV only | 10-min ahead extension; behind extension from loss of native σ0 | R1 with GapR terms off |
| R5 | **NAP dilution with a finite pool (H11):** binding sites double while protein is fixed or slowly made | Genome-wide occupancy drop; may compact or extend unreplicated DNA | Finite-pool occupancy plus a declared occupancy → geometry map |
| R6 | **Global density / confinement change:** DNA content rises in a slowly growing nucleoid | Far-band compaction at 10–30 min (H8); part of "ahead" compaction | Time-dependent uniform term, from literature nucleoid volume vs DNA content |
| R7 | **Sister cohesion / precatenanes behind:** cohesion time and sister separation | Behind time course (+8 → +3.6 → +6 %) | Behind compartment with cohesion lifetime |
| R8 | **SMC–replisome interplay:** replisomes block or displace loop extruders loaded near ori | Fork-local compaction or extension changes | Literature check first; modelled only if a quantitative handle exists |
| R9 | **Inference artefacts:** sister cis/trans averaging in Hi-C, copy-number normalisation, fork-position spread (H7) | Apparent behind extension and 10-min ahead signal | Forward model of the observation, using the same MaxEnt conventions where reproducible |

R5–R9 need literature first (agent 5, below, plus Q5/Q7/Q8). An alternative
whose required inputs do not exist is reported as untestable here, not
dropped silently.

**The paper-problems audit is a deliverable in its own right:**
[HARJU_OMISSIONS_AUDIT_20261117.md](HARJU_OMISSIONS_AUDIT_20261117.md).
Nothing is sent to the authors or posted publicly without your explicit
go-ahead.

**Observation map.**

- **O1 (default):** the current local g(σ), with shape and c0 constrained by Q1/Q6.
- **O2:** embed σ-derived spring changes in Harju's own 3D polymer model,
  replacing their imposed Eq. 5. This is expensive (author CUDA code;
  previously run on procida). **It is not part of this brief** and needs a
  separate confirmation after the 1D results.

## 5. Evidence, validation and scoring

**Numerical checks** (existing tests plus new ones for each added term):

- the turn ledger closes;
- dx/dt convergence;
- analytic limits.

**Declared before fitting:**

- at most **3 free parameters**, with everything else fixed at literature
  values;
- calibration on 30/45 min ahead plus 30 min behind;
- held out: 60/75 min, both arms, 20/80 kb, and 10 min (10 min judged only
  after Q8).

**Pass criteria:**

- near-band sign correct at 30/45/60 min in both arms;
- far band within ±2 points of the data;
- correct behind sign;
- held-out RMS better than N2.

If nothing passes, the note says which feature breaks each model.

**Ablations.** Each ingredient is removed in turn. These are the evidence for
"necessary".

**Sensitivity.** Rerun with each literature parameter at both ends of its
range. A conclusion that flips is reported as not robust.

**Independent check.** If Q4 gives GapR-depletion fork speeds (Guo 2018:
~32–34 → ~12 kb/min, conditions to be re-read), the model's own
GapR-off prediction is compared with them. They are not used for fitting.

## 6. Non-goals

- No new Hi-C or MaxEnt inference.
- No 3D polymer runs (O2) in this brief.
- No changes to the existing solver beyond terms the spec adds.
- No rod Monte Carlo.
- No per-time gains.
- A numerical match is not presented as proof of mechanism.

## 7. Likely failure modes

- *Caulobacter*-specific values (σ0, stall torque, topo rates) may not exist.
  E. coli proxies would then be flagged, which widens the sensitivity ranges.
- No quantitative g(σ) at the 40-kb scale may exist. The map would stay
  phenomenological, with only its sign and order of magnitude anchored.
- More ingredients mean more freedom. The 3-free-parameter cap and the
  ablations guard against fitting noise.
- Targets are correlated inferred means without biological error bars.
- If Q8 shows large asynchrony, the 10-min feature is dropped as a target.
  The model is then judged on 30–75 min only.

## 8. Cost and stopping points

| Stage | Work | Estimated cost |
|---|---|---|
| A0. Paper audit | Get the latest Harju version, check H1–H9 against main text, SI and pinned author code | Under 1 h; local reading plus one download |
| A. Literature | 4 parallel agents plus my source checks | Roughly 1–2 h wall; substantial token use (tens of searches per agent) |
| **Stop 1** | Omissions audit, ledger, and model spec with parameter table | **Your review before any fitting** |
| B. Code | Behind compartment, time-dependent removal, R3 control, tests | A few hundred lines |
| C. Runs | Ablations, declared fit, sensitivity | ≤ 30 min CPU on 4 workers |
| D. Note and figure | — | — |
| **Stop 2** | Results | Decide on O2 (3D embedding) |

Nothing is committed or pushed unless you ask.
