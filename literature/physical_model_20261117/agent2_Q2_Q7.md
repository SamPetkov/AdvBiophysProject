# Agent 2 — Q2 (topological domains and barriers) and Q7 (cell-cycle transcription as a supercoiling source)

Date: 2026-11-17. Records: `agent2_Q2_Q7.json` (86 records: 42 for Q2, 44 for Q7, including "not found" records).

**Quote checks.** A script matched every quote against the locally saved source text (PMC/Europe PMC full text, or the abstract where only the abstract was accessed). All quotes matched.

**Values not in plain text:**
- TORCphysics Table 1: read from the formula images of the table.
- van Loenhout diffusion constants: read by eye from Fig. 3F.

**Derived numbers.** Fork arrival times, unit conversions and alignments of time bases are my own arithmetic. Each is marked as derived.

## Status
- Titles verified:
  - Lal et al. 2016 Nat Commun, "Genome scale patterns of supercoiling in a bacterial chromosome": correct.
  - Visser et al. 2022 NAR, "Psoralen mapping reveals a bacterial genome supercoiling landscape dominated by transcription": correct.
- DOI correction: the Reisenauer & Shapiro 2002 EMBO J DOI is `10.1093/emboj/cdf490`.
- TORCphysics correction (gkag604): fixes an author affiliation only. No parameter changes.
- Not done:
  - Supplementary files were not opened: Le 2013 table S1/figs. S31–32, Le & Laub Appendix, Kozdon SI Table S4, Zhou S-datasets, TORCphysics SI.
  - Harju 2025 full text was not re-read.
  - Higgins 1996, Sinden 1981, Booker 2010, Moulin 2005, Staczek 1998, Laub 2000/2002, Hottes 2005, Holtzendorff 2004, Collier 2006, Ward 1999, Rizzo 1993, Jensen 2003, Lang 2021, Liu & Wang 1987, Chong 2014 and Kim 2019: abstract only.

## Q2 — Domains and barriers: key numbers

| Quantity | Value | Organism | Source |
|---|---|---|---|
| Mean topological domain (DSB relaxation spread) | 9 kb (95% CI 6–16), exponential distribution | E. coli (proxy) | Postow 2004, Fig. 6B |
| EM loop length (isolated nucleoids) | 2–66 kb, mean 11 kb | E. coli (proxy) | Postow 2004, Fig. 7 |
| Barrier count | ~500 per genome (estimate) | E. coli (proxy) | Postow 2004, Discussion |
| Resolvase half-distance vs observation window | 9 kb (<5 min) → 36 kb (persisting hours); median domain 13 kb; 350–450 domains/genome | Salmonella (proxy) | Stein 2005, Fig. 3, Table 2 |
| Barrier appearance/disappearance with induced transcription | 10–20 min | Salmonella (proxy) | Deng 2004, Fig. 5 |
| Stationary-phase barriers | ~80-kb intervals, 30% probability | Salmonella (proxy) | Staczek & Higgins 1998 (abstract) |
| Psoralen/nicking domain count | 43 ± 10 per genome equivalent (~100 kb) | E. coli (proxy) | Sinden & Pettijohn 1981 (abstract) |
| rRNA twin-domain extent (psoralen) | (−) 23.1 ± 1.8 kb upstream, (+) 24.6 ± 2.7 kb downstream; ≈200 barriers/genome (interpretation) | E. coli (proxy) | Visser 2022, Fig. 4B |
| (+) supercoil spread from a strong T7 transcription unit (GapR ChIP) | 50–100 kb | E. coli (proxy) | Bignaud 2024, Fig. 3 |
| Caulobacter CIDs | 23 CIDs, 30–420 kb (swarmer cells); 29 after starvation; only 11 boundaries shared | *Caulobacter* | Le 2013; Le & Laub 2016 |
| CID boundary requirement | Highly expressed transcript ≥ 2,060 bp | *Caulobacter* | Le & Laub 2016, Fig. 2 |
| Caulobacter supercoil-diffusion block (resolvase) | Promoterless ~4% vs full rsaA ~87% tetR; a 60-nt transcript still gives 75% | *Caulobacter* | Le & Laub 2016, Fig. 5 |
| Plectoneme diffusion in vitro | ~0.09–0.14 µm²/s (~1 kb²/s) at 0.8 pN, ≲0.01 at 3.2 pN; hopping in <20 ms | in vitro | van Loenhout 2012, Fig. 3F (read from graph) |

**Are CIDs topological domains?** Not established.
- Le 2013 *hypothesised* that plectoneme-free regions at highly expressed genes block supercoil diffusion. This was shown only in simulation.
- Le & Laub 2016 measured it with a single-locus resolvase assay. Short transcripts block supercoil diffusion but do not make Hi-C boundaries. The authors conclude "Hi-C and supercoiling domains are not equivalent".
- So topological barriers in *Caulobacter* are probably at least as dense as CID boundaries, and likely denser. This is an inference. No *Caulobacter* topological-domain size has been measured; this is recorded as not found.

**Sealed or leaky?** Every in vivo kinetic dataset found (enterics only) shows barriers that are stochastic and turn over.
- They look stable over 5–30 min windows (Stein 2005).
- Apparent barrier number falls over windows of tens of minutes to hours.
- Transcription-induced barriers form or dissolve in 10–20 min (Deng 2004).
- No in vivo permeability (leak rate) or supercoil diffusion coefficient was found.
- TORCphysics and Visser both *assume* instantaneous equilibration within a domain.

**Psoralen maps and replication:**
- Lal 2016 gives no domain sizes and no fork analysis. It reports a terminus-centred gradient in stationary phase that is absent in exponential phase.
- Visser 2022 reports left/right replichore symmetry with a 14° skewed axis. It speculates that the rightward fork is delayed by several minutes. It gives no fork-proximal σ profile.

### Implication for the ~200-kb sealed domains
Not supported by any measurement found, and in tension with all enteric data:
- Barrier spacing is about 10–25 kb in exponential growth.
- Barriers turn over within minutes to hours.
- Postow 2004 *hypothesise* that barriers are removed ahead of forks.

What does support long-range spreading:
- Plectonemic interwinding over >100 kb in some cells (Higgins 1996).
- (+) supercoil spread of 50–100 kb from a very strong source (Bignaud 2024).
- ~80-kb barrier spacing, but only in stationary phase (Staczek 1998).

For *Caulobacter* specifically there is no direct measurement, so "contradicted" is an extrapolation from proxies. A suggestion only, not applied: test whether the fit can use an effective spreading length of about 25–100 kb with finite barrier permeability or topoisomerase removal, instead of sealed walls.

## Q7 — Cell-cycle transcription and fork-coupled sources: key numbers

**Methylation-switched genes:**
- **ctrA P1** (*Caulobacter*): repressed when fully methylated, active when hemimethylated. Reisenauer & Shapiro 2002, Figs. 2–3.
  - Share of ctrA transcripts from P1: 0.38 (WT) vs 0.14 when the chromosome is kept fully methylated, and 0.61 when CcrM is depleted.
  - Reporter activity: −60% at 1.1 Mb from Cori and −85% near ter.
  - Caveat: an unmethylatable P1 still fires at the normal time. Hemimethylation is permissive, not the timer.
- **dnaA** (~2 kb from Cori): favoured when fully methylated; DnaA accumulation drops after fork passage. Collier 2007.
  - DnaA is >2-fold higher with constitutive *ccrM*.
  - A promoter lacking both GANTC sites gives ~20-fold less DnaA.
- **ftsZ and mipZ**: favoured when fully methylated (Gonzalez & Collier 2013). They are replicated late, so they fall outside a 10–30 min window.
- **Genome-wide** (Kozdon 2013):
  - 4,515 GANTC sites switch from full to hemimethylation as the forks pass.
  - 59 candidate methylation-regulated genes, listed in SI Table S4, which was not accessed.
- **Caveat** (Gonzalez 2014): 388 genes change in ΔccrM, but direct effects of removing the full→hemi switch were "rare or so weak" that they were not detected.

**Timing of TSS programmes** (Zhou 2015, M2G medium, 140-min cycle):
- Replication runs from ~30 to ~110 min.
- 96 cell-cycle TSSs have a GANTC site within 50 bp upstream.
- Those with GANTC between −10 and −35 activate at 40–60 min. That is about 10–30 min after replication starts in that synchrony (my alignment).

**Programmes switching on at G1/S and early S:**
- DnaA rises just before G1/S and activates *gcrA*, replisome genes, *podJ* and *ftsZ* (Hottes 2005; Collier 2006).
- GcrA activates replisome and segregation genes; its regulon is ~200 genes (Holtzendorff 2004; Haakonsen 2015).
- *parE* transcription rises ~20-fold at G1→S (Ward & Newton 1999).
- *gyrB* is silent in swarmer cells (Rizzo 1993).
- *smc* is induced in early S (Jensen & Shapiro 2003).
- These are time-dependent changes in both supercoiling sources and topoisomerase capacity.

**Fork arrival** (derived from NCBI NC_011916.1 coordinates at 27.6 kb/min):

| Gene | Time after initiation |
|---|---|
| dnaA | <1 min |
| gyrB | ~6 min |
| smc, ccrM | ~14 min |
| ctrA (~763 kb, left arm) | ~28 min (~23 min at the 32–34 kb/min of Guo 2018) |

Guo 2018 also reports that wild-type cells initiate about 20 min after synchronization in PYE.

**Per-RNAP twin-domain magnitude:**
- Geometric limit for a non-rotating RNAP: 1 turn per 10.5 bp transcribed.
- At 45–60 nt/s that is 4–6 supercoils/s per RNAP (Rovinskiy 2012, Salmonella).
- TORCphysics:
  - Velocity 30 bp/s.
  - Twist-injection ratio γ = 0.157 ± 0.121 when calibrated (0.01 in Chatterjee 2021). With γ = 0.157 that is ~0.45 turns/s per RNAP (derived).
  - Topo I and gyrase bind every ~2 s and stay bound ~5 s.
- RNAP stall torque 11 ± 4 pN·nm (Ma 2013).
- One fork at ~44 turns/s equals about 7–11 fully non-rotating RNAPs (derived).
- *Caulobacter* GapR (a (+) supercoil sensor) piles up over several kb at the 3′ ends of highly expressed operons, and this depends on transcription (Guo 2018).

**Replication–transcription conflicts:**
- *Caulobacter* has 2 rRNA operons (Nierman 2001). At least one, near ori on the left arm, reads ori→ter, i.e. co-directional with the fork (Tran 2017; co-directionality is my inference).
- TSS orientation: 1,544 co-directional vs 1,182 opposing (Zhou 2015).
- Supercoiling at conflicts has been shown only in *B. subtilis*. Head-on conflicts need gyrase/Topo IV to remove (+) supercoils, and gyrase overshoot then drives R-loops (Lang & Merrikh 2021, abstract).
- No *Caulobacter* measurement of supercoiling at conflicts was found.

### Implication for a 10–30 min time-dependent source
Plausible, but not quantified.
- The fork reaches *ctrA* (P1 switched on by hemimethylation) at ~23–28 min after initiation, and *ccrM*/*smc* at ~14 min.
- A GANTC promoter cluster turns on ~10–30 min after replication starts.
- DnaA and GcrA programmes and *parE*/*gyrB* expression change around G1/S.

However:
- No absolute transcription rates (RNAP initiations per minute) were found for any of these promoters.
- *ctrA* is short (~0.7 kb from coordinates), below the ~2-kb length that Le & Laub link to boundary formation.
- Gonzalez 2014 finds the direct genome-wide effects of the methylation switch small.

A local fork-coupled source at *ctrA* is therefore likely small. Global programme changes (DnaA/GcrA regulons, topoisomerase supply) are more plausible time-dependent terms, but they are not localized to the fork.

## Biggest gaps
1. No measured topological-domain size or barrier permeability in *Caulobacter*. The only direct Caulobacter assay is a single-locus resolvase test.
2. No in vivo supercoil diffusion coefficient in bacteria.
3. No absolute transcription rates for methylation-switched or cell-cycle promoters. They may exist in the Zhou 2015 datasets or Kozdon SI, which were not accessed.
4. The time bases differ between Harju, Zhou (M2G) and Guo (PYE). Align them on initiation time, not on t = 0.
5. Psoralen and GapR data are relative signals, not σ, and come from E. coli.
