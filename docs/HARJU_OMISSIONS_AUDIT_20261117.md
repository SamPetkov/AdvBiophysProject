# Harju et al.: omissions and inconsistencies audit

17 November 2026. Stage A0 of the
[physical-model brief](PHYSICAL_MODEL_LITERATURE_BRIEF_20261117.md).

## Summary for reporting (draft; ranked by consequence)

Written to be reusable in our report or slides, or, only if the group decides
to, as a comment to the authors. Nothing has been sent anywhere. Items marked
*pending* await source checks and must not be reported yet.

| Rank | Problem | Evidence | Status |
|---|---|---|---|
| 1 | The supercoiling argument ignores the native negative baseline. The first fork-generated positive turns should relax DNA (extension) before compacting it | Magnitude argument cites compaction *by native negative supercoiling* (Stuger 2002; Joyeux 2015). Their own Fig. 4D shows the 100-kb region ahead **extended at 10 min** (+2.5 %, +1.75 %) | Confirmed (text, figure, authors' export) |
| 2 | "Constant compaction for t ≥ 10 min" is not what the plotted data show | Legend "Mean t>10 min" vs caption "t ≥ 10". The −5.38 % plateau excludes the extended 10-min point; including it gives −3.88 % | Confirmed |
| 3 | No far-field control: part of the "fork-ahead" compaction is not fork-local | In our 40-kb extraction, 200–300 kb ahead compacts −4.0 % at 30 min (right arm) vs −4.9 % near the fork | Confirmed (our extraction of the deposited ensembles) |
| 4 | Barrier spacing (10 kb) contradicts the imposed 100-kb compaction footprint and the paper's own ~100-kb CID estimate. In v2 the 10-kb figure is attributed to Le 2013, which reports 30–420-kb CIDs and no 10-kb measurement | Main text vs Methods vs Eq. 5; Le 2013; Postow 2004 | Inconsistency confirmed; misattribution likely (agent-read, not re-read by me) |
| 5 | Topology of newly replicated DNA is absent: no precatenanes, fork rotation or topo IV. The polymer model does not conserve topology | Text search, both versions; SI p. 9–10 | Confirmed |
| 6 | The NAP-recovery timescales are mis-cited. "~110 min for GapR" is a FRAP recovery time that its source calls a lower bound on dissociation, not a rebinding time. The in-vitro HU papers report initial stiffening/*extension* (peak ~20 min) and ~2-h equilibration, not compaction within ~60 min. RED also ignores pool dilution as DNA doubles | Arias-Cartin 2017 Fig. 7C (full text); Kundukad 2013, Guttula 2018 (abstracts) | Confirmed |
| 6b | Magnitude anchors are weak. Ref. 73's abstract reports *no* nucleoid expansion when gyrase is reduced (only with chloramphenicol); no ~5 % found. Ref. 74's ~8 % is one simulation in a review | Stuger 2002 abstract (PubMed); Joyeux 2015 | Confirmed for abstract; full text paywalled |
| 7 | Every model cell has identical forks, yet the authors' own imaging shows only ~15–50 % of cells with two ori foci at 10 min, against ≈100 % predicted by their bias-corrected model. The Hi-C time origin is described both as "after replication initiation" and "after synchronization" | SI §2.1 vs §2.2; SI Fig. S5B | Confirmed; effect on Fig. 4 untested |
| 7b | **The single-fork inference may itself create part of the pattern (R9).** Input maps keep the population copy-number signal (SI §2.1 normalisation), but each model cell has one sharp fork pair. Measured fork-position SD is ≈ 230 kb (Hi-C column sums; matched gDNA suggests a wider ≈ 350 kb, but that fit is window-dependent, see [round-4 review](CARBON_REVIEW_ROUND4_20261123.md)). Loci just ahead of the model fork are replicated in many real cells (excess contacts → inferred compaction); loci just behind are unreplicated in some (deficit → inferred extension) | SI §2.1 (checked); our dispersion fit of their raw input maps; [contact-space test](PHYSICAL_MODEL_RESULTS_AB_20261117.md) | **Sized in contact space, model-based.** Synthetic Hi-C with the measured fork spread, copy number and sister cohesion, and no mechanics, put through their normalisation, reproduces at 30–60 min (40 kb, both arms) about 0.9–1.0 of the real fork-local contact anomaly relative to a one-fork model: 0.91 near−far, 0.93 behind−far, 0.98 behind-near−far. Variant range is 0.56–1.59. Not shown in their extension units (that needs their own inference). The 10-min "extension ahead" is **not** reproduced. **Their own inference (C1, 18 Nov):** when 30 threads carry the measured fork spread, the 45-min compaction ahead (near − far −7.0 / −3.9 pp) becomes −1.9 to +0.8, and the extension behind disappears. At 30 min the compaction ahead disappears and the extension behind halves. *Sensitivity (24 Nov):* the 30-min collapse holds for fork spreads centred near the Hi-C copy-number step, including the wider gDNA width. With forks where the matched gDNA puts them (about 170 kb nearer ori), about +9 pp persists. That run did not settle. The extension comes only from threads with forks under 600 kb and disappears when the ori-separation energy is removed: +17.3 ± 1.6 → +1.8 ± 0.6 pp, while the single-fork control keeps +11.7 ± 0.3 pp (reference +11.6 ± 0.6; pre-declared tests, three seeds per run, including the full-separation references). So it is attributed to the ori-separation constraint (7g), not to the Hi-C ([C1 spread sensitivity](HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md)). Single-fork controls reproduce the published values. Caveat: the spread models fit the Hi-C less well (RMS log error 0.12–0.26 vs 0.05) and have not settled ([C1 results](HARJU_CODE_C1_RESULTS_20261118.md)). **C2 (19 Nov):** their single-fork inference applied to *no-mechanics* Hi-C with the measured fork spread produces compaction ahead (−4 to −7 pp relative to a single-fork null) and extension behind (+2 to +5 pp). This holds with two independent truths, their own model without sister–sister energies and a Gaussian polymer: roughly all of the compaction ahead and about 20–70 % of the extension behind seen in the real data under the same protocol (one value 131 %) ([C2 results](HARJU_CODE_C2_RESULTS_20261119.md)). **Fork mechanisms (20 Nov; wording corrected 23 Nov):** adding a Hi-C-matched coverage gain (*a* = 0.44, from their column sums, not fitted to contacts) to the no-mechanics truth brings the inferred 45-min extension behind to within about 3 pp of the real-map run. The gain was modelled as a non-replicating cell fraction. Matched gDNA (ori/ter 1.99 at 45 min) and the Hi-C ori/ter ratio itself (1.60 > 1.44) rule that reading out, so it acts as a coverage (marginal) match ([round-4 review](CARBON_REVIEW_ROUND4_20261123.md)). At 30 min a residual of 2.5–4.5 pp (40 kb) and 6.5–7 pp (80 kb) remains. No behind-fork mechanism tested (gyrase re-supercoiling, NAP/GapR eviction, cohesion timescale, their Eq. 5) beats this baseline at the held-out time ([results](FORK_MECHANISMS_RESULTS_20261120.md)) |
| 7g | The 10-min extension behind the fork (+27–33 % at 40 kb), the largest feature of their extension maps, comes mostly from the imposed ori-separation constraint. Their own deposited ensembles give +11.8/+12.9 % with Hi-C only and +12.2/+12.5 % with the ori constraint only. Whether the paper discusses this decomposition for the 10-min profile has **not** been checked. At 30 min the same constraint produces the extension behind in threads with forks under 600 kb when forks are placed per the matched gDNA ([C1 spread sensitivity, follow-up](HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md)). Geometric check (25 Nov, pre-declared, three seeds): with full separation each sister's replicated arm spans about half the sister-ori distance (12 of 24 lattice units) for every fork from 225 to 1415 kb, so arms under 600 kb are stretched 2.2× on average relative to no separation, and the stretch tracks the per-thread extension (Spearman +0.83). Fork-coupled test (25 Nov, pre-declared, three seeds; a diagnostic change to their model): applying the separation only to threads with forks ≥ 600 kb removes the short-arm extension (−0.3 ± 1.9 pp), with the target met over those threads and the full-map fit 0.236 (0.227 with uniform separation), but the population ori separation is then 0.37. A graded coupling that keeps their averaging leaves +9.1 ± 0.9 pp (pre-declared verdict "intermediate"). Post hoc, that residual sits in stretched arms, because the learned separation energy rose 2.3× and most short arms felt a stronger pull than before | Deposited `Full_MaxEnt_correct_oridist`, `Hic_only` and `Ori_only` ensembles (recomputed 18 Nov). First pointed out by the parallel UTCT workstream ([review](CARBON_UTCT_REVIEW_20261118.md)) | Confirmed (numbers) |
| 7h | The deposited 30-min "correct ori distance" ensemble does not meet its own ori-separation input. Mean sister-ori separation along the cell axis is 0.562 of cell length against the microscopy target 0.791 (29 % short). 10 min: 0.705 vs 0.732; 45 min: 0.852 vs 0.852. The 30-min run's `sim_params.txt` lists no separation energy | Deposited reoriented ensembles; `Experimental_validation_data/12oclock_mean_distances.txt` (recomputed 18 Nov; first flagged by the parallel workstream) | Confirmed (numbers); effect on the 30-min extension bands appears small (C0 reproduced the bands with the separation energy on) |
| 7d | Their normalisation (SI §2.1) assumes equal expected contacts per region at t = 0. In a Gaussian stand-in, a static ±5 % compaction variation along the genome is erased at t = 0 and reappears as spurious extension changes: up to 1.07 pp at 10 min and 0.3–0.6 pp at 30–60 min | Our V1 diagnosis (`analysis/physical_model_20261117/results/diag_v1.json`) | Shown only in our Gaussian stand-in, not in their lattice model; minor |
| 7c | Fork-finding is biased near ter: the 350-kb smoothing places forks up to ~300 kb short of the true position (exact port of their `src/Analyze_ME.jl`; nothing placed beyond ~1600 kb), and +140 kb too far at 300 kb. This lowers the fitted fork speed (their 27.6; exact port of the current code 24–26; vs ≈ 35 kb/min from the dispersion fit; Guo 2018: 32–34) and misplaces the 60/75-min forks (lags ~160 and ~435 kb) | Exact port plus synthetic test (H13; numbers corrected 17 Nov) | Confirmed |
| 7e | The authors' inference code had a fork-position distribution option (fork positions spread over simulation threads, flat or Gaussian, `gaussian_width = 69` with units not stated, contacts averaged with weights; if 69 is in the same monomer units as `lin_length`, it corresponds to ≈ 170 kb). The code comment reads "Not used in current implementation of the code" (pre-removal commit `8112ae1`, quoted). It was removed from the public repository on 15 April 2025 (commit `8b8ca43`, "removed fork distribution parts"), after v1 was posted. Neither paper version mentions it or reports a fork-distribution inference | github.com/JorisJBM/ChromMaxEnt4D history (read 17 Nov); v1/v2 text search | Confirmed (repository history). Why it was not used is not stated; no inference about motive |
| 7f | Their inference inputs zero the diagonal and nearest-neighbour contacts (fits use \|i−j\| ≥ 2, i.e. ≥ 20 kb), and low-coverage bins are balanced, not masked. Neither is stated in SI §2.1 | Processed input files in their analysis repository (`Processed as described in our manuscript/`); their `main.cpp` update rule | Confirmed; minor |
| 8 | Main-text decay summary ("1/11 min⁻¹", "10–20 min") differs from SI means (8.7–16.0 min) | Table S2 reproduced | Minor, confirmed |
| 9 | τ0 notation (Eq. S10 vs S11); mass/friction rescaling statement | Earlier audit | Minor |

These are omissions and inconsistencies, not proof that the authors'
inferred pattern is wrong. Items 1–3 change how the pattern should be
interpreted. Items 4–7 change which mechanisms it can support.

## Sources

| Source | Path / location | Notes |
|---|---|---|
| v1 (8 April 2025) | `.cache/papers/harju_v1.txt`, PDF page images | |
| v2 (5 May 2026) | bioRxiv JATS XML at `.cache/papers/harju_v2/v2_source.xml` | Checksum in `v2_source.sha256`. Text extracted to `v2.txt` |
| SI | `.cache/papers/harju_supp_v1.txt` | |
| Authors' Fig. 4D export | `analysis/reproduction_bridge_tests/inputs/ahead_window_exports.csv` | Recovered notebook export, pinned hash |
| Our 40-kb band extraction | `analysis/signed_sigma_1d_20261117/results/final_regimes.json` | |

- The bioRxiv API lists no journal publication (checked today).
- v2's stated changes are: "Figure 1 revised, methods and SI clarified, author
  list updated." The passages audited below are unchanged in substance between
  v1 and v2, except where noted.

## Status labels

- **confirmed:** shown by the paper's text, figures or the authors' numbers.
- **unresolved:** depends on a source not yet checked.
- **minor:** affects reproducibility, not the mechanism.

"Omission" means the paper does not address something. It does not mean the
authors' inference is wrong. Physical consequences are tested in the model
stage, not asserted here.

## Findings

### H1 — Native negative supercoiling is used for magnitude but ignored in the sign argument. **Confirmed.**

**What the text does**
- Main text v1 p. 8; v2 section "Positive supercoiling could cause compaction…".
- To show that supercoiling has the right magnitude, it cites:
  - gyrase inhibition, which *expands* the nucleoid by ~5 % (Stuger 2002);
  - native supercoiling, which shrinks a segment's Rg by ~8 % (Joyeux 2015, a
    review).
- Both numbers describe compaction caused by *native negative* supercoiling.
- The fork's positive turns are then treated as adding compaction.
- Neither version says that the first positive turns ahead must cancel the
  native negative supercoiling.
- Cancelling it removes compaction, which is extension, before any positive
  overshoot compacts.

**What the authors' own numbers show**
- The authors' Fig. 4D export gives the 100-kb region ahead at 10 min as
  **+2.50 % (right arm) and +1.75 % (left arm)**: extension.
- The printed v1 figure shows both 10-min points above zero.
- The text does not discuss them.
- Their mechanistic Eq. 5 imposes compression from 5 min after initiation.

**Consequence.** The 10-min ahead extension is what the omitted baseline
predicts. Whether it is real or an asynchrony artefact is H7.

**The magnitude anchors themselves are weak (H12, citation check):**
- **Ref. 73 (Stuger et al. 2002), checked by me on PubMed (PMID 12241080):**
  - The abstract states nucleoid size *did not increase* after gyrase activity
    was reduced by genetic or chemical means.
  - Nucleoids expanded only on gyrase inhibition in chloramphenicol-treated
    cells.
  - No ~5 % figure appears in the abstract. The full text is paywalled and was
    not read.
- **The ~5 % may be secondary.** Joyeux 2015 says gyrase inhibition increases
  nucleoid volume "typically from 5% to 40%" (secondary; literature agent 1,
  arXiv version).
- **Ref. 74 (Joyeux 2015)** is a review. Its ~8 % is one coarse-grained
  simulation: Rg 82 → 75 nm for σ 0 → −0.05, a 21.6-kb ring (agent 1,
  arXiv version).
- **Ref. 75 (Joyeux 2020):** in crowded conditions, compaction stalls or
  reverses beyond |σ| ≈ 0.03 (agent 1).

### H2 — The supercoiling state of newly replicated DNA is not considered. **Confirmed (text).**

- Extension behind is attributed only to NAP eviction (the RED model).
- In neither version do these terms appear: "precatenan", "catenan", fork
  rotation, topo IV.
- Newly replicated duplexes cannot carry the parent's native negative
  supercoiling until gyrase restores it. So the native supercoil compaction
  (the same ~5–8 % magnitude as H1) is also missing behind the fork, unless
  sisters are intertwined.
- SI p. 9–10: the 3D polymer uses a soft potential that allows strand passage.
  The authors state their simulations do not conserve chain topology.
- Their mechanistic model therefore cannot represent precatenanes or
  supercoiling. The authors acknowledge it does not resolve these.

### H3 — Barrier spacing contradicts the imposed footprint. **Confirmed (internal inconsistency); one citation unresolved.**

| Statement | Location | Source cited |
|---|---|---|
| "topological barriers approximately every 10 kb" | Main text | v1: Le 2013 and Postow 2004 (E. coli). v2: Le 2013 only |
| CIDs ~100 kb, bounded by highly transcribed genes | Methods (supercoil diffusion estimate) | — |
| Compression decay length 100 kb in Eq. 5 | Methods | — |

- With sealed 10-kb domains, fork-driven supercoiling cannot produce a
  compaction footprint of 50–100 kb.

**What the cited sources say** (literature agent 2; full main texts read by
the agent; not re-read by me):
- **Le et al. 2013:**
  - reports 23 CIDs of 30–420 kb;
  - only *speculates* that smaller barriers may arise within CIDs, by analogy
    to E. coli and Salmonella;
  - we found no ~10-kb measurement in it.
- **Postow et al. 2004 (E. coli)** does measure a mean domain of ~9 kb.
  v1 cited it; v2 dropped it and attributes the 10-kb figure to Le 2013
  alone. This is a likely misattribution in v2.
- **Le & Laub 2016 (Caulobacter resolvase assay):**
  - even a 60-nt transcript blocks supercoil diffusion;
  - they conclude "Hi-C and supercoiling domains are not equivalent".
  So Caulobacter supercoiling domains are probably *smaller* than CIDs.
  This sharpens the conflict with a 100-kb footprint. It also contradicts the
  ~200-kb sealed domains our 1D regime B needed.

A possible reconciliation, to test: a narrow fork-local effect smeared by
cell-to-cell fork-position spread (H7). The spread may be 100–300 kb.

### H4 — Fig. 4D: caption, legend and text disagree about the 10-min point. **Confirmed.**

| Element | v1 | v2 |
|---|---|---|
| Figure legend | "Mean t>10 min" | Figure image not inspected |
| Caption | "data-points for t ≥ 10" | Same |
| Text | "compacted for all time-points t > 10 minutes" | Same |
| Text | "plateau after ∼10 minutes" | Same |
| Text | constant compaction "for t ≥ 10 min" | Same |

- The reported plateau, −5.38 %, uses 30–75 min only.
- Including 10 min gives −3.88 %.
- The 10-min point is extension (H1).
- The "constant for t ≥ 10" statement is therefore not supported by the
  plotted 10-min point.

### H5 — Removal ahead is gyrase-only, and the GapR–topoisomerase link is not used. **Confirmed (text).**

- Removal is attributed to "topoisomerases, most notably gyrases".
- The plateau is explained by gyrase recruitment becoming "sufficient". This
  is not quantified.
- Topo IV is never mentioned.
- GapR appears once, as a NAP with ~110-min rebinding time.
- Guo 2018 (GapR binds overtwisted DNA, stimulates topo IV/gyrase, and is
  needed for replication) is cited only in the v2 Discussion. There it
  supports "NAP binding is affected by supercoiling".
- The Discussion acknowledges the two mechanisms "were considered
  separately".

### H6 — The recompaction timescale argument does not discriminate. **Weak logic, not an error.**

- Cited range of in-vivo rebinding times: ~0.1 s (HU) to ~110 min (GapR).
  - v1 also cites 1 min for H-NS; this was removed in v2.
- In-vitro HU compaction takes up to ~60 min.
- From this the text concludes "within an hour", consistent with 10–20 min.
- A range spanning five orders of magnitude does not single out 10–20 min.
**Cited sources checked by me** (Arias-Cartin full text on PMC; Kundukad
and Guttula abstracts on PubMed):

- **"~110 min for GapR" (Arias-Cartin et al. 2017) is not a rebinding time.**
  - It is a FRAP recovery time, τ = 110 ± 28 min (Fig. 7C), in synchronized
    FtsZ-depleted cells at room temperature.
  - Those authors say it reflects dissociation plus new synthesis. They call
    it likely an *underestimate* of the dissociation time.
  - In their replication-eviction model, the fork evicts GapR and displaced
    GapR rebinds anywhere on the DNA.
  - Their imaging shows GapR concentrated directly in front of the moving
    replisome (Fig. 6D).
  - Consequence: with slow dissociation, newly replicated DNA stays GapR-poor
    for a long time. That source predicts a persistent ori→ter gradient, not
    10–20 min recovery.
- **"In vitro, DNA compacts on time-scales up to of order 60 min" (refs. 63/64)
  is not what the abstracts say.**
  - **Kundukad 2013:** HU first *stiffens* DNA; it regains bare-DNA
    flexibility after ~2 h, with a slight contour-length increase.
  - **Guttula 2018:** after HU exposure the DNA's stretch first *increases*,
    peaking at ~20 min, then decreases to equilibrium after ~2 h.
  - Literature agent 4 reports, from the Kundukad full text, that compaction
    appears only after 21–24 h (not re-checked by me).
- **Status upgraded to: citations do not support the stated timescales.**
- Side note for the model: transient stiffening/extension on NAP *re*-binding
  is itself a candidate behind-fork mechanism (in vitro only).

### H7 — Every model cell has the same fork positions, but the authors' own imaging shows strong asynchrony at 10 min. **Confirmed (SI); size of the effect on Fig. 4 untested.**

**How fork positions are set** (SI §2.2, Fig. S2):
- Fork positions are the inflection points of Hi-C column-sum ratios,
  smoothed with a 350-kb Gaussian, at 30/45/60 min.
- A linear fit through those three points places forks at every time point.
- Every model cell gets the same fork pair.
- The only accuracy check given is that the two arms agree. That cannot detect
  cell-to-cell spread.

**Their imaging contradicts this at 10 min** (SI Fig. S5B, page 19, checked by
eye):
- Measured fraction of cells with two ori foci at 10 min is about 0.15–0.5
  across the eight strains.
- The **bias-corrected** 4D-MaxEnt prediction, which already accounts for
  unresolvable close foci, is ≈ 1.0 at 10 min.
- The SI text says the onset "matches well between model and experiment".
- The SI attributes the discrepancy to "imperfect synchronization of cells and
  imperfect label detection".

**Their own coverage profiles** (SI Fig. S2A–B, page 16, checked by eye):
- At 10 min the relative Hi-C count-sum profile shows no ori-centred
  replicated plateau distinguishable from noise. The 10-min "fork positions"
  are extrema of a 350-kb-smoothed derivative of order 0.0015. The linear fit
  leaves the 10-min point out and extrapolates to it.
- At 30 and 45 min, the step from replicated to unreplicated is a gradual ramp
  spanning hundreds of kb, even in the unsmoothed curve. That is expected if
  fork positions differ between cells.

**Measured from the authors' own input data**
(script: [`analysis/fork_dispersion_20261117/fork_dispersion.py`](../analysis/fork_dispersion_20261117/fork_dispersion.py);
figure: [`results/fork_dispersion.png`](../analysis/fork_dispersion_20261117/results/fork_dispersion.png)):

- **Input:** the authors' raw Le 2013 maps, exactly as read by their
  `Find_fork_positions_from_Hi-C.jl`.
- **Model fitted:** relative column sums at 30/45/60 min, with a population
  copy-number model whose initiation times are normally distributed. 387 of
  405 bins were used.
- **Fitted values:**

  | Quantity | Value |
  |---|---|
  | Mean initiation | 12.2 ± 0.9 min |
  | Initiation SD | **6.4 ± 0.4 min** |
  | Fork speed | ≈ 35 kb/min on both arms |
  | Implied fork-position SD | **≈ 230 kb** |
  | Fraction initiated at 10 min | ≈ 0.37 |
  | Fraction initiated at 20 min | ≈ 0.89 |

  The SEs come from the Jacobian and ignore correlated noise, so they are
  optimistic.
- **Asynchronous vs near-synchronous** (SD fixed at 1 min), RMS residual:

  | Time | Asynchronous | Near-synchronous |
  |---|---|---|
  | 30 min | 0.076 | 0.079 |
  | 45 min | 0.088 | 0.100 |
  | 60 min | 0.061 | 0.068 |

- **Per-time error-function fits** give transition SDs of 394 ± 47 kb
  (30 min), 184 ± 16 kb (45 min) and 266 ± 51 kb (60 min). These widths also
  include blurring over the Hi-C contact range, so they are upper bounds on
  fork spread.
- The ≈ 0.89 initiated by 20 min agrees with Guo et al. 2018 (~90 %, same
  lab; agent-reported).
- **Caveat:** the coverage gain is ≈ 0.4–0.8, not 1, and rises with time.
  Column sums therefore mix copy number with contact density. That mixing is
  the very signal Harju interpret as extension.

**The time origin is stated two ways:**
- SI §2.1: Hi-C collected "after replication initiation".
- SI §2.2: "after synchronization".
- The GEO record for the Le 2013 data (GSE45966) describes fixation times
  after release. Literature agent 4 read this; not re-checked by me.

**External synchrony data** (literature agent 4; *spot-check pending*):
- In comparable conditions (PYE, 30 °C), Jensen et al. 2006 report about
  8–18 % of cells initiated at 10 min and half by about 16 min.
- Guo et al. 2018 (Laub lab, same lab as the Hi-C) report about 90 %
  initiated by 20 min.

**Consequence.**
- A fork-position spread of order 100–300 kb exceeds the 50–100 kb "ahead"
  window.
- Averaging cells whose forks have, or have not, passed a region, plus the
  model's forced ori separation in all cells, could produce part or all of
  the 10-min ahead extension.
- This is a hypothesis to test (R9), not a demonstrated artefact.
- Le 2013's genomic DNA sequencing time course (GEO GSE45966) could measure
  the fork-position distribution directly.

### H13 — The fork-finding method is biased near the terminus, so the fitted fork speed and late fork positions are biased. **Confirmed (exact port of their code plus synthetic test).**

**Correction (17 Nov, later).** Their helper functions *are* in the pinned
repository's git tree (`src/Analyze_ME.jl`); they were only not checked out to
disk. The exact port
([`check_author_sources.py`](../analysis/physical_model_20261117/check_author_sources.py))
differs from my earlier approximation in four ways:

- the Gaussian weights (σ = 35 bins) are truncated at ±50 bins;
- the derivative is a forward difference;
- the derivative is smoothed a second time;
- 1-based indexing.

The exact numbers below replace the approximation (kept further down for the
record):

| Check | Exact port |
|---|---|
| Forks on the data, right / left (kb) | 30 min: 750 / 780; 45 min: 1120 / 1150; 60 min: 1530 / 1510; 75 min: 1690 / 1540 |
| Match to SI Fig. S2C (by eye: 750/770, 1130/1140, 1520/1510) | Within ~10 kb |
| Speeds from the 30/45/60 fit of the current code | 26.0 (right) and 24.3 (left) kb/min. The deposited model forks advance at ≈ 27.6 kb/min; the source of this small difference is not identified |
| Synthetic synchronous step, error | 300 kb: **+140 / +130**; 600–1500 kb: 0 / −10; 1650: **−80 / −90**; 1800: **−210 / −220**; 1900: **−300 / −310** kb. Nothing is placed beyond ~1600 kb |
| Fitted asynchronous profile | 60 min: 1530 / 1510 vs median 1687 / 1678 (lag ~160 kb); 75 min: 1590 / 1570 vs 2025 (lag ~435 kb) |

The bias is therefore **larger** than first reported, and there is also an
ori-side bias.

Earlier approximation, superseded:
[`analysis/fork_dispersion_20261117/smoothing_bias.py`](../analysis/fork_dispersion_20261117/smoothing_bias.py).

**Method checked.** The authors find forks at extrema of the derivative of
column-sum ratios, smoothed with a 350-kb Gaussian.

**Validation of the earlier approximation (superseded):**

| Time | Re-implementation | Their SI Fig. S2C (by eye) |
|---|---|---|
| 30 min | 715 / 695 kb | ~750 / 770 kb |
| 45 min | 1145 / 1185 kb | ~1130 / 1140 kb |
| 60 min | 1585 / 1535 kb | ~1520 / 1510 kb |

**Bias on synthetic, noise-free synchronous steps:**

| True fork (kb from ori) | Error |
|---|---|
| 300 | +95 kb |
| 600–1200 | ≤ 5 kb |
| 1650 | −55 kb |
| 1800 | −155 kb |
| 1900 | −235 kb |

The method cannot place a fork beyond ~1665 kb from ori: a dip narrower than
about two smoothing widths is broadened.

**On the asynchronous profile fitted above,** the method returns ~1560 kb at
60 min against a population median of ~1687 kb, a lag of about 125 kb.

**Consequences.**
- Harju fit fork speed through 30/45/60 min, so the biased 60-min point lowers
  the slope. They get 27.6 kb/min, against ≈ 35 kb/min from the dispersion
  fit and 32–34 kb/min in Guo et al. 2018.
- All extrapolated model forks (10 and 75 min) inherit the error.
- At 60 min the "25–105 kb ahead" band of the model fork lies close to, or
  behind, the median real fork. Those loci are modelled as single-copy but are
  replicated in many cells.
- Under the copy-number argument (R9), that mismatch alone pushes the
  inference toward *compaction* in the ahead band. How large the push is has
  not been tested.

### H8 — There is no far-field control for "fork-ahead" compaction. **Confirmed (our extraction).**

Fig. 4D is raw change relative to t = 0. In our 40-kb extraction:

| Time | Right near | Right far | Left near | Left far |
|---|---|---|---|---|
| 10 min | +0.5 | −3.2 | +2.1 | −0.6 |
| 30 min | −4.9 | −4.0 | −5.0 | −1.9 |
| 45 min | −7.3 | −0.3 | −7.7 | −3.8 |
| 60 min | −4.8 | +1.3 | −5.8 | −2.3 |

- Near band: 25–105 kb ahead. Far band: 195–305 kb ahead.
- At 30 min on the right arm, near-minus-far is only −0.9 points. Most of the
  "ahead" compaction there is not fork-local.
- The paper does not separate global compaction of unreplicated DNA from
  fork-local compaction.

### H9 — Notation: τ0 in Eq. S10 vs S11, and the mass/friction rescaling statement. **Minor.**

Already in [SOURCE_METHODS_AUDIT_20261109](SOURCE_METHODS_AUDIT_20261109.md).

### H10 — Behind decay-time summary differs between main text and SI. **Minor.**

- **Main text:** 200-kb regions relax "with a mean rate of 1/11 min⁻¹";
  across widths, "mean decay times between 10–20 minutes".
- **SI §7:** means are 10.2, 9.9, 8.7, 10.5 and 16.0 min. The last two
  exclude positive-exponent (growing) fits near 3250–3400 kb.
- From the reproduced Table S2, the 200-kb (n = 10) set gives:
  - mean τ = 9.9 min;
  - 1/mean(1/τ) = 6.6 min.
- Neither equals 11 min. We could not reproduce the "1/11 min⁻¹" figure.

### H11 — RED ignores DNA doubling with a finite NAP pool. **Confirmed (text); consequence untested here.**

- RED assumes newly replicated DNA returns to pre-replication occupancy.
- Replication doubles binding sites. Unless protein is synthesised in step,
  steady occupancy falls genome-wide, not only behind forks.
- The text does not discuss this.

## What this changes for the model

1. **H1, H2:** native σ0 < 0 and the supercoiling state of daughters must be
   explicit. This is already true in our 1D model, but behind-fork topology
   (precatenanes, gyrase restoring σ0 on daughters) is not yet in it.
2. **H3:** domain size is a key unknown. The literature must decide between
   ~10 kb and ~100–200 kb.
3. **H4, H7:** the 10-min point is real in the authors' own output. Whether it
   is biological depends on synchrony.
4. **H8:** fit raw values and contrasts together. A model must keep the far
   band near the data, not at zero.
5. **H5, H6:** removal ahead should include topo IV and GapR stimulation with
   literature-motivated timing.
