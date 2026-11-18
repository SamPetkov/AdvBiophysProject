# Agent 4: Q5 (state of DNA behind the fork) and Q8 (synchrony and fork-position spread)

17 Nov 2026. Records with quotes, locations and access levels are in `agent4_Q5_Q8.json` (84 records). Values marked "by eye" were read from figure images and are not tabulated in the source. Non-*Caulobacter* values are proxies.

## Status of the work

- Full text read: 18 primary sources (journal HTML or PMC; counts Harju and the GEO record). Relevant sections were located by keyword and read; no source was audited cover to cover.
- Abstract only: 8 sources (Peter 1998, Cebrián 2015, Joshi 2013, Stracy 2019, Khodursky 2000, Wang & Shapiro 2004, Dingwall & Shapiro 1989, Guttula 2018).
- Not accessed:
  - Le et al. 2013 supplement: it needs a file download (2.47 MB PDF or 20.4 MB .doc).
  - Guttula 2018 full text: blocked by a Cloudflare challenge, which was not bypassed.
  - The supplements of Hong & McAdams 2011 and Zhang 2024.
- No data were re-analysed. The Le 2013 genomic DNA sequencing files in GEO were not downloaded.

## Q5. Newly replicated DNA behind the fork

**How long sisters stay together**

- *E. coli* (proxies):
  - Sister ori1 loci stay joined for about 14 min (50% segregated). Extra Topo IV shortens this to 5 min (Wang 2008), so Topo IV decatenation of precatenanes limits the rate.
  - In the Cre/loxP assay, molecular contact between sisters lasts 10–30 min after replication (Lesterlin 2012). Locus values: 18, 20, 10 and 11 min; 26–32 min at snap and dif loci.
  - Optical colocalisation lasts longer, 22–45 min. Imaging-based "cohesion" therefore overestimates topological cohesion.
  - Most loci split 7–10 min after replication; the snap regions take 20–30 min (Joshi 2011).
- *Caulobacter*:
  - Origin-proximal sisters (lacO 43 kb from ori) separate 2–4 min after initiation in PYE at 30 °C. The author concludes that cohesion there is absent or under 2 min (Jensen 2006).
  - On slow-growth agarose pads (171 min replication), parS foci separate up to about 16 min after replisome appearance (Hong & McAdams 2011).
  - Nearby loci separate a further 2–8 min after parS.
  - ParB segregation takes 12.6 ± 4.4 min or 29.8 ± 8.1 min, a bimodal distribution with large cell-to-cell variability (Zhang 2024).
  - Ter regions stay together 20–30 min after replication finishes (Jensen 2006).
  - When parS is moved away from ori, newly replicated DNA waits about 10 min for parS (Toro 2008). Segregation is driven by ParABS; it does not follow passively from replication.
- No *Caulobacter* measurement of precatenane lifetime or Topo IV decatenation kinetics was found. Topo IV ParC travels with the replisome (Wang & Shapiro 2004, abstract), which suggests decatenation close to the fork.

**NAP reloading**

- **HU in vivo (*E. coli*):** dwell times about 0.1 s (Bettridge 2021). Rebinding to new DNA is not rate-limiting.
- **GapR (*Caulobacter*):**
  - The FRAP recovery time of 110 ± 28 min measures slow spontaneous exchange. It is not a rebinding time.
  - The fork evicts GapR, which redistributes within minutes and rebinds anywhere. Replicated DNA is therefore depleted relative to unreplicated DNA (Arias-Cartin 2017).
  - GapR binds overtwisted DNA ahead of forks (Guo 2018).
  - Harju's use of "about 110 min for GapR" as a rebinding timescale misreads the source.
- **Harju refs 63 and 64 (in vitro HU):**
  - Kundukad 2013: DNA first stiffens, then returns to bare-DNA flexibility and becomes supercoiled after about 2 h. Contour length increases by 6%. Compaction appears only after 21–24 h.
  - Guttula 2018 (abstract): stretch peaks at about 20 min and equilibrates after about 2 h.
  - Neither source supports "compaction up to about 60 min". Both show an early *extension* phase. These kinetics come from slow in-vitro binding at low salt and do not transfer directly to cells.
- **HU2 in *Caulobacter*:** HU2 contributes to compaction of DNA being transported just after replication (Hong & McAdams 2011). No reloading rate was measured.
- **IHF, Fis, H-NS:** no replication-coupled in-vivo data found.

**Topology of daughter DNA**

- Plasmid evidence, in vitro and in vivo, shows daughters wound around each other (precatenanes) while the unreplicated region carries supercoils (Peter 1998, Cebrián 2015).
- For *E. coli* chromosomes, precatenane-based cohesion is supported by Topo IV and SeqA genetics (Wang 2008, Joshi 2013). It was still called "not directly observed" in 2012 (Lesterlin 2012).
- About 12 gyrases sit near each fork, with dwell times of about 8 s (Stracy 2019).
- No measurement was found of how fast negative supercoiling is restored on daughter DNA. No direct *Caulobacter* measurement of newborn-DNA topology was found either.
- Newborn DNA is therefore best treated as precatenated and torsionally perturbed for minutes, with the duration an unmeasured parameter.

**Modelling implication:** A 10–20 min relaxation behind the fork matches the order of sister decatenation and separation times (E. coli 7–20 min; *Caulobacter* ori under 2 min, other loci up to about 16 min on slow pads). It is shorter than the in-vitro HU timescales. The literature does not single out NAP re-compaction as the cause. Sister decatenation and separation are an equally plausible clock, and also a sign-compatible one: separating sisters stretches the DNA.

## Q8. Synchrony and fork-position spread

**Fraction of cells initiated**

- Isolated swarmers are about 98% G1 (Jensen 2006).
- In PYE at 30 °C, the conditions of the Le 2013 Hi-C, flow cytometry gives the following fractions initiated (three synchronies, read by eye from Jensen 2006 Figs. 2B–4B):

  | Time after release | Fraction initiated |
  |---|---|
  | 10 min | about 8–18% |
  | 20 min | 51–75% |
  | 30 min | 79–88% |

- Half the cells have initiated at about 16 min.
- A normal fit to the 10→20 min rise gives an SD of 5–8 min, with a long right tail.
- In Laub-lab synchronies (same lab and medium as Le 2013), sequencing shows about 90% initiated by 20 min, with forks at 32–34 kb/min (Guo 2018). There is no 10-min sample.
- Single-cell replisome appearance after isolation: 15 ± 4 min (Hong & McAdams 2011).
- Harju's own imaging (PYE, 28 °C) shows only about 15–49% of cells with two ori foci at 10 min (median about 0.4; SI Fig. S5B, by eye). Their bias-corrected model predicts about 1.0.

**Spread of fork speed**

- Replication duration is normally distributed across cells. The mean is about 111 min in M2G at 28 °C; the SD is in the supplement, which was not accessed (Zhang 2024).
- Late replisome decoupling occurs in about 38% of cells, and the faster fork waits at ter. Progression is arm-asymmetric.
- On slow pads, replication takes 171 ± 12 min.

**How Harju infer fork positions (SI 2.2, Fig. S2)**

- Method:
  - Hi-C column sums are taken relative to t = 0 and smoothed with a Gaussian of SD 350 kb.
  - The fork position is the extremum of the derivative.
  - A linear fit through the 30, 45 and 60 min points defines the fork positions at all times.
- The model has one fork pair per time point and no spread over cells.
- Their only check is agreement between the two arms. That check cannot detect synchrony spread, which affects both arms equally.
- They acknowledge "imperfect synchronization" only in the SI 5.1 validation.
- They did not use Le 2013's own genomic DNA sequencing data (in GEO).
- At 10 min the copy-number signal is nearly flat (Fig. S2A), and the 10-min estimates (about 0.42 and 0.24 Mb) lie off the fit.
- Other inconsistencies:
  - The SI says the time points are "after replication initiation", while GEO says "after synchronization".
  - The imaging was done at 28 °C, while the Hi-C was done at 30 °C.

**Estimate**

- At 10 min, roughly 50–90% of cells have not yet initiated, or initiated only a few minutes earlier.
- Among cells that have initiated, the fork-position SD is about 130–320 kb (initiation SD 4–8 min × 33–40 kb/min). This is our calculation, not a measurement.
- The model, by contrast, places forks at about 0.2–0.4 Mb in every cell.
- This spread exceeds the 50–100 kb "ahead of fork" window and the 40 kb distance scale.
- The 10-min ahead-of-fork extension is therefore plausibly an artefact, from two possible sources:
  1. Mixing cells whose forks have already passed the region, which then appear extended behind the fork.
  2. The ori-separation constraint imposed on all cells when only about 40% have separated oris. Harju's ori-constrained model itself shows extension near ori at 10 min (SI 7.3).
- This is a hypothesis, not demonstrated.

## Biggest gaps

1. No direct fork-position distribution for the Le 2013 samples. The Le 2013 gDNA-seq data in GEO (0–75 min) could settle this.
2. No *Caulobacter* measurement of precatenane lifetime, of the rate at which daughter DNA regains negative supercoiling, or of in-vivo NAP re-occupancy.
3. The supplements (Le 2013, Zhang 2024, Hong & McAdams 2011) were not read. They hold the SDs and initiation-time histograms.
