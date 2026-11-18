# Agent 5: Alternatives R5, R6, R8 and R9 (not involving GapR)

17 November 2026. The machine-readable records are in `agent5_alternatives.json`. That file has 69 records: 50 verified in the source, 9 secondary and 10 not found or unverified. Every quote in the JSON was checked by script against the saved source text and is under 15 words. The access level is given per record. Items marked "our inference" are reasoning by this agent and have not been checked by computation.

## What was checked in Harju et al.

Files read: the local `v2.txt` and the SI file `harju_supp_v1.txt`, which is the v1 SI. I did not check whether a v2 SI exists.

**Hi-C and sister chromatids.** Harju et al. address this explicitly.
- The model's contact function adds cis and trans contacts for replicated pairs (SI Eq. S1).
- One effective energy ε_ij is shared by a locus pair and by its replicates.
- A model constrained by Hi-C alone gives co-localised sisters. The ori–ori distance constraint is what fixes this.

**Normalisation.**
- At t = 0 the map is balanced to equal row and column sums, which is ICE-like and assumes equal visibility.
- At t > 0 the column sums are divided by those at t = 0. This keeps the copy-number gain in replicated regions instead of removing it.
- Biases are assumed constant through the cell cycle.

**Fork positions.**
- Fork positions come from coverage profiles smoothed with a 350 kb Gaussian.
- The model then uses linear fits to the 30, 45 and 60 min estimates at every time point, so 10 and 75 min are extrapolated.
- The SI notes that fork progression is slower between 60 and 75 min.
- The model has **one pair of forks at the population-mean position** at each time point. I found no treatment of cell-to-cell spread in fork position in the Hi-C inference.
- Imperfect synchronisation is acknowledged, but it is corrected for only in the microscopy validation.

**Ablations.**
- The fork-locked pattern also appears in the model constrained by Hi-C alone, where sisters co-localise (SI §7.3).
- It is absent from the model constrained only by ori distance.

## R9: inference and observation artefacts

**What the literature supports.**
- *Copy number and balancing.* Hi-C coverage scales with copy number, and equal-visibility balancing (ICE) distorts cis contacts when copy number varies: after ICE, cis contacts are depleted in regions of high copy number (Servant 2018, a human cancer proxy; Vidal 2018; Imakaev 2012). Harju et al. avoid plain ICE at t > 0, so this applies only to the residual mismatch between the true and the modelled copy number.
- *Sister contacts.* These are real and depend on the locus:
  - In *V. cholerae*, Hi-SC2 finds ~200 kbp territories around ori and ter with up to ~70% sister-contact signal, against ~20% elsewhere. Hi-SC2 measures contacts between the two sister copies of the same locus, not the contacts between different loci that enter Hi-C at 20–100 kb.
  - In *E. coli*, impaired decatenation increases short-range Hi-C contacts that are probably sister trans contacts (Conin 2022).
  - Also in *E. coli*, sister loci stay together for ~15 min after replication (Wang 2008, abstract only).
- I found no bacterial Hi-C that resolves the two sisters, and no published analysis of MaxEnt inference artefacts for replicating chromosomes.

**Could this produce the pattern? Our inference, not verified by computation.** Yes, plausibly the whole fork-locked antisymmetric part.
- *Mechanism.* Hi-C pools cells whose forks sit at different positions. The measured copy number therefore rises smoothly across the fork region, while the model assumes a sharp step at the mean fork. Since the normalisation keeps copy number, the inference has to make up the difference in contacts per copy:
  - *Ahead of the mean fork*, the true copy number is above 1, so the model needs extra contacts. It infers **compaction**.
  - *Behind the mean fork*, the true copy number is below 2, so the model needs fewer contacts per copy. It infers **extension**.
- *Predicted width and timescale.* The affected width is about the fork-position spread σ_F. The apparent decay after replication should take about σ_F divided by the fork speed. At 18–21 kb/min, a σ_F of 200–400 kb gives about 10–20 min, which is the decay time Harju et al. report.
- *Which time points are most exposed.* The extrapolated fork positions at 10 and 75 min, together with the noted slowdown between 60 and 75 min, could explain the +6% rise behind the fork at 75 min. If some cells have not initiated by 10 min, this could also explain the large extension at 10 min.
- *Why the Hi-C-only ablation supports this.* The pattern survives in the model constrained by Hi-C alone, where sister geometry is very different. That argues against cis/trans misassignment as the main cause and is consistent with a copy-number or fork-placement cause.

**A second route, with unknown sign.** Because ε_ij is shared by cis and trans contacts, any mismatch between the model's sister proximity near the forks and the true proximity is absorbed into the inferred cis compaction.

**Quantitative inputs.**
- The spread σ_F(t) and the fraction of cells that have initiated were not found in the literature. They could be estimated from the unsmoothed coverage ratio f_i(t)/f_i(0) in the raw data (GEO GSE45966).
- E. coli sister cohesion lasts ~15 min (proxy).
- *Decisive test.* Generate synthetic Hi-C from a model with no mechanical change but with fork dispersion, run Harju's normalisation and single-mean-fork inference on it, and check whether the behind/ahead pattern appears. Alternatively, refit the data with a mixture over fork positions.

## R6: global nucleoid density

**What the literature supports.**
- Nucleoid size scales with cell size, independent of DNA amount, and this holds in *Caulobacter* (Gray 2019).
- The *Caulobacter* nucleoid fills most of the cell.
- In *E. coli*, the nucleoid-to-cell size ratio is similar before, during and after replication. The *E. coli* nucleoid also lengthens in pulses of ~5–15% every ~20 min (Fisher 2013, a proxy).
- So mean DNA density should rise roughly as DNA content divided by cell volume. Harju's own model states that density increases for t ≤ 75 min (SI Eq. S13), and their mechanistic model then compacts uniformly, scaling as ρ^(−1/3).
- I found no direct *Caulobacter* measurement of compaction of the unreplicated region over S phase.

**Could this produce the pattern?** Only a uniform offset, not the fork-locked antisymmetry. The ori-only model shows no strain locked to the forks. The offset could, however, add to the 200–300 kb compaction seen ahead of the forks at 10–30 min, because all values are relative to t = 0.

**Quantitative inputs.**
- ρ(t) = (N + 2·v_repl·t) / (V0·e^(r_g·t)), with cell lengths from Harju Fig. S3A and fork speed from Fig. S2C. The confinement width of 0.63 µm is held fixed.
- *Test.* Compare the mean relative extension far from the forks (the ter region) with ρ(t)^(−1/3).

## R5: dilution of the NAP pool

**What the literature supports.**
- *Copy numbers found:*
  - GapR: ~3,000 molecules per cell in *Caulobacter* (Guo 2018, immunoblot).
  - HU: ~60,000 per cell, an *E. coli* figure quoted in Guo 2018 (secondary).
  - No *Caulobacter* number was found for HU1/HU2, IHF or Lrp-family proteins in accessible text. The best source is Aretakis 2019 Table S1, an xlsx file I did not download because a file download needs permission.
- *Synthesis over the cell cycle:*
  - GapR synthesis is constitutive (Ricci 2016, abstract only).
  - *smc* transcription rises in early S phase, but SMC protein is present throughout the cycle (Jensen & Shapiro 2003, abstract only).
  - Cell-cycle timing of the HU genes was not found; the data are in the Zhou 2015 supplements.
- *Effect of HU on short-range structure:*
  - Deleting both HU genes lowers short-range Hi-C contacts up to ~100 kb (Le 2013), which is the scale of interest.
  - HU2 contributes to compaction of newly replicated DNA (Hong & McAdams 2011, abstract only).
- No measurement of NAP occupancy per unit DNA across S phase was found, except for GapR (Arias-Cartin 2017, abstract only).

**Could this produce the pattern?**
- If NAP amount tracks cell volume, NAP per unit DNA scales as 1/ρ(t). With density rising (R6), NAP per DNA falls over the whole chromosome, which predicts a uniform extension, opposite in sign to R6.
- On its own, dilution is not locked to the forks. It becomes local only when combined with eviction at the fork and rebinding from a finite pool, which is Harju's own Replication-Eviction-Decompaction (RED) hypothesis. Dilution would then lower the plateau that rebinding recovers to.
- HU rebinds in ~0.1 s (quoted by Harju), so a 10–20 min wake would need slow re-compaction, not slow rebinding.

**Quantitative inputs.** These are weak: GapR copy number, a proxy HU number, and the qualitative Le 2013 HU-deletion curve. The size of that curve's effect is in fig. S25 of the SOM, which I did not access.

## R8: interplay between SMC and the replisome

**What the literature supports.**
- *Caulobacter:*
  - SMC is loaded at parS (~8 kb from ori) in a ParB-dependent way.
  - Arms align at ~16–19 kb/min (Tran 2017).
  - SMC ChIP signal is confined to roughly ±350 kb around ori.
  - Inter-arm contacts level off by ~600 kb.
  - Copy number is 1,500–2,000 SMC per cell (2003, abstract only; method unchecked). Modern *B. subtilis* counts are ~30 dimers per origin.
  - In Δsmc swarmer cells, contacts between the arms are lost but short-range contacts within an arm are largely unaffected (Le 2013).
- *B. subtilis* (Liao 2025; Wang 2017; Brandão 2019):
  - SMC moves at ~50 kb/min, or ~71 kb/min at 42 °C.
  - SMC does not slow the replisome.
  - On collision, SMC pauses for ~24 s, then unloads ~80% of the time and bypasses ~20%.
  - SMC chasing a moving fork slows to ~10 kb/min in a zone ~600–900 kb behind the fork. No pile-up at the fork is reported.
  - Liao gives the *Caulobacter* replisome speed as ~21 kb/min (secondary, citing Dingwall & Shapiro 1989), close to SMC speed.

**Could this produce the pattern? Unlikely, our assessment.**
- Losing SMC barely changes short-range structure in *Caulobacter*.
- Forks clear SMC ahead of them, which would mean fewer loops and therefore extension ahead, the wrong sign.
- A slow zone behind the fork would raise SMC density there, which would mean compaction behind, again the wrong sign.
- Harju's own simulations with loop extruders give only slight uniform compaction.
- A small effect near ori at early times cannot be excluded.

**Quantitative inputs.**
- Speeds: 16–19 kb/min (*Caulobacter*); 50–71 kb/min (*B. subtilis*).
- Number of extruders: 40 per chromosome, used in both the Harju and Liao models.
- Collision rules: pause ~24 s, unload 80%, bypass 20%.
- Fork-memory slow zone: ~700 s.
- No synchronized Δsmc Hi-C time course was found.

## Not covered by R5–R9

Hong & McAdams 2011 (abstract only) report that newly replicated DNA extends in proportion to segregation speed, meaning the chromosome is under tension. This is a mechanical candidate for extension behind the fork.

## Access gaps

The following were not accessed:
- Arias-Cartin 2017 main text: publisher and PMC pages blocked; Europe PMC returned HTTP 500.
- Le 2013 SOM (fig. S25, S31–32).
- Aretakis 2019 and Zhou 2015 supplementary xlsx files.
- Full text of Ali Azam 1999, Viollier 2004 and Jensen & Shapiro 2003 (abstracts only).
- Dingwall & Shapiro 1989.
