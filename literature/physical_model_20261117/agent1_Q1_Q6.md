# Agent 1: in-vivo σ (Q1) and σ → local compaction (Q6)

Search date: 2026-11-17. Records with sources, locations, quotes and access levels are in `agent1_Q1_Q6.json` (42 records).

All numbers below come from primary sources, unless they are marked *secondary*. Values marked "≈ (read off)" were read by eye from published figures; they are not tabulated by the authors.

## Status

| Item | Status |
|---|---|
| Caulobacter absolute σ | **Not found**. Only relative measurements exist: Guo 2018 (Fig. S1G) and Iba & Okada 1981. |
| E. coli / Salmonella / S. pneumoniae σ proxies | Found. Full text read for Rovinskiy 2012/2019 and García-López 2022; abstracts only for Sinden 1980, Bliska 1987, Pettijohn 1980 and Zechiedrich 2000. |
| Le 2013 novobiocin effect | Found (main text). Not quantified: the numbers are in the SOM (fig. S25), which could not be accessed. |
| Harju refs [73]–[75] | Identified and checked. [74] and [75] were read in full (arXiv versions); [73] is abstract only. |
| Compaction vs σ simulations | Joyeux 2015/2020 and Krajina 2016 read; figures digitised by eye. |
| Sign symmetry | Partly answered: abstract-level in vitro data, plus one correlational in-vivo study (Fu 2024). |

## Q1: Native σ and its components

**Caulobacter.** No paper found reports an absolute σ, whether plasmid or chromosomal, total or free. What does exist:
- Guo et al. 2018 (EtBr nucleoid sedimentation) give only an ordering of negative supercoiling: WT > GapR-depleted > novobiocin (25 µg/mL, 15 min).
- Iba & Okada 1981 (abstract) state that G1 and S-phase nucleoids have a *similar* superhelical concentration. This is the only direct statement on cell-cycle variation.
- Topoisomerase expression is cell-cycle regulated:
  - *parE* transcription rises about 20-fold at G1→S, and ParE protein about 2-fold (Ward & Newton 1999).
  - *gyrB* is transcribed only from the replication-competent chromosome (Rizzo 1993).
  - ParC co-localises with the replisome (Wang & Shapiro 2004).

**Proxies (all flagged as not Caulobacter):**

| Quantity | Value | Organism, method | Source |
|---|---|---|---|
| Total (deproteinised plasmid) | −0.069 | E. coli, chloroquine gel control | Rovinskiy 2019 |
| Total plasmid | −0.057 (WT) | S. pneumoniae, 2D chloroquine gels | García-López 2022 |
| Free / unrestrained | −0.05 ± 0.01 | E. coli, psoralen photobinding | Sinden 1980 (abstract) |
| Free fraction | 40% of linking deficit | E. coli, λ Int recombination | Bliska & Cozzarelli 1987 (abstract) |
| Restrained fraction | 50–60% | E. coli F plasmid | Pettijohn & Pfenninger 1980 (abstract) |
| Diffusible σ_D | −0.036 ± 0.005 (WT mean; sites −0.022 to −0.041) | Salmonella, γδ-resolvase sensor | Rovinskiy 2012, Table 1 |
| Diffusible σ_D | ≈ −0.042 (at the assay's upper limit) | E. coli, same assay | Rovinskiy 2019 |

**Gyrase and topo IV inhibition:**
- **E. coli (Zechiedrich 2000, abstract only):**
  - With gyrase inhibited, topo IV alone relaxes plasmids to σ = −0.015, at 0.8 links/min.
  - With gyrase inhibited, topo I alone relaxes to −0.05, at 5 links/min.
  - Topo IV inhibition drives σ to −0.08.
- **S. pneumoniae (García-López 2022):** novobiocin at 10×MIC for 30 min moves σ from −0.057 to −0.024.
- **Salmonella (Rovinskiy 2012):** gyrase TS mutants at permissive temperature lower σ_D to as little as −0.005.
- **E. coli (Sinden 1980):** coumermycin relaxes the psoralen-detected tension.

## Q6: σ → geometry

**(a) Le et al. 2013 (Caulobacter Hi-C).**
- A sublethal novobiocin dose for 30 min "significantly reduced" contacts at 20–200 kb, modestly increased contacts at 200–800 kb, and blurred CID boundaries.
- The main text gives no magnitude; fig. S25 holds it, and the SOM was blocked.
- The model reproduced the data with looser plectonemes and 5× larger spacing between plectonemes.
- GEO GSE45966 could be re-analysed to get a number (not done).

**(b) Harju refs.**
- **[73] Stuger 2002.** The abstract says nucleoid size did **not** increase after genetic or chemical gyrase reduction alone; nucleoids expanded only in chloramphenicol-treated cells. The "~5%" is not in the abstract. It matches the lower end of Joyeux 2015's paraphrase ("5% to 40% in volume"), which is *secondary*.
- **[74] Joyeux 2015.** The review contains its own simulation, which is the primary source of the 8%:
  - Rg falls from 82 to 75 nm (−8.5%) between σ = 0 and −0.05.
  - Setup: 21.6 kb circular chain in a 120 nm sphere, about 0.1 M salt, no crowders.
- **[75] Joyeux 2020.** Mean coil radius ⟨R⟩ with no crowders (≈ read off Fig. 3; endpoints stated in the text):

  | −σ | ⟨R⟩ (nm) | Compaction |
  |---|---|---|
  | 0 | 82.1 | — |
  | 0.027 | 78.5 | 4.4% |
  | 0.052 | 76.3 | 7.1% |
  | 0.065 | 75.6 | 7.9% |
  | 0.078 | 75.2 | 8.4% |

  - The curve is concave and saturating.
  - With crowders, compaction relative to the relaxed coil is about 6.5–7.5% at |σ| = 0.027. Above that it stalls, or reverses at φ = 0.61: only about 1.6% compaction at |σ| = 0.065.
  - Cause: plectoneme stiffening.

**(c) Krajina & Spakowitz 2016** (dilute, unconfined rings; negative σ only).
- Rg is **non-monotonic** in σ:
  - It drops steeply in the "chiral coil" regime up to |σ| ≈ 0.025–0.03: −22% (2.7 kb), −26% (5.8 kb), −30% (10 kb), ≈ read off Fig. 4A.
  - It then grows as plectonemes extend.
  - At |σ| ≈ 0.055–0.065 the 10 kb ring is about as large as relaxed or larger. The 10 kb case was simulated at high salt (2 nm diameter).
- Measured plasmid hydrodynamic radius (Fig. 5; in vitro, *secondary* via Langowski 1994 and Wang 1974) falls 20–25% by |σ| ≈ 0.03–0.04, then roughly plateaus.

**Sign symmetry and functional form.**
- **Low-force tweezers (Strick 1996, abstract):** under- and overwound DNA differ only above about 0.45 pN (underwound transition) and about 3 pN (overwound). Below that, the behaviour is symmetric, by inference from the abstract.
- **Melting (Sheinin 2011):** underwound DNA melts at a torque of about −10 pN·nm. This is a route by which negative σ is absorbed without writhe.
- **In vivo (Fu 2024, E. coli, correlational):** loci with positive supercoiling make *more* Hi-C contacts than loci with negative supercoiling. The effect is largest at 0.5–1.5 Mb, so it gives no 40 kb effect size.
- **Thresholds:** force-free simulations show no plectoneme-onset threshold, and compaction starts immediately. Under tension there is a buckling threshold of about 1 turn per twist persistence length (Vologodskii & Marko 1997).
- **In-vivo dose-response:** the only one found is S. pneumoniae STED nucleoid intensity vs plasmid σ, which is linear with R² = 0.93 (García-López 2022). It is intensity, not a length.

## Implications for the model

1. **σ0 should be the free (torsionally active) value**, about −0.025 to −0.04 in E. coli/Salmonella. The −0.06 to −0.07 figures are total linking deficit, which includes protein-constrained supercoils. The assumed range of −0.03 to −0.06 mixes the two. There is no Caulobacter value; sensitivity analysis across −0.02 to −0.05 is warranted.
2. **The compaction map c(σ) should be concave and saturating rather than linear.** Joyeux 2020, the closest setting (confined, 21.6 kb, physiological salt), gives about 4.4% at |σ| = 0.027 and about 8% at 0.05–0.08. This implies:
   - c0 ≈ 0.08 is plausible only if native σ is the total value (about −0.05 or below).
   - With a free σ of about −0.025 to −0.03, the same simulation gives c0 ≈ 0.045, or about 0.065–0.075 with crowders.
   - The local slope dc/d|σ| falls from about 1.6 (|σ| < 0.03) to about 0.3 (|σ| > 0.05).
   - Dilute simulations (Krajina) allow much larger or even negative values. The magnitude is model-dependent, and these are simulations, not measurements.
3. **Positive linking ahead of forks** (this point is our inference, not taken from a source). Starting from a negative σ0, it first *relaxes* the domain towards σ = 0, which in these models means *decompaction*. Compaction ahead of forks needs net positive σ, a protein- or GapR-mediated mechanism, or a sign-asymmetric map. Fu 2024 hints that positive supercoiling compacts more in vivo, but only correlationally and at the Mb scale.
4. **Validation target.** Le 2013's novobiocin Hi-C is the only direct Caulobacter σ-perturbation dataset; re-analysing GSE45966 would give a measured contact change at 40 kb. Stuger's abstract suggests in-vivo nucleoid volume barely changes under gyrase inhibition alone. Large compaction coefficients should therefore be treated with suspicion.

## Gaps

- Absolute Caulobacter σ, whether total, free or constrained.
- The novobiocin dose and fig. S25 magnitudes in Le 2013.
- The Stuger full text (source of the 5%).
- Zechiedrich's WT steady-state σ.
- Simulations of Rg vs positive σ in crowded or confined chains.
- Topo IV inhibition effects in Caulobacter.
