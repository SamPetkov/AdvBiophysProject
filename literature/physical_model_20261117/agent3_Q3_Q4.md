# Agent 3: torsion at the fork (Q3) and GapR around the fork (Q4)

Date: 2026-11-17. The record-level evidence is in `agent3_Q3_Q4.json`: 58 records, each with its location, a short quote, the access level and a confidence label. Every value marked "verified in source" was read in the primary text. Values from organisms other than *Caulobacter* are proxies. Arithmetic of my own is labelled as such.

## Corrections to the brief

- Cebrián et al. 2015 is in *J Biol Chem* 290:13725 (DOI 10.1074/jbc.M115.642272), not *PNAS*.
- Schalbetter et al. 2015 is in *PNAS* 112:E4565 (DOI 10.1073/pnas.1505356112), not *eLife*.
- Postow et al. 2001 is a perspective (colloquium) paper. Its numbers are secondary.

## Q3: torsion handling at the fork

### Stall torque and torque–velocity

- **T7 replisome stall torque: 21.9 ± 4.4 pN·nm** (Jia 2025, Fig. 2d, angular optical trap). The parental DNA is buckled at stall (Supp. Fig. 5).
  - DNAP alone and helicase alone are each about 0 pN·nm.
  - At 12.6 pN·nm one example trace runs at about 4 turns/s, with more pausing as torque rises.
  - The numeric Fig. 1e curve is only in the Source Data file, which I could not open.
  - Forks stalled for 90–120 s lose the ability to restart.
- **No measurement of a bacterial (E. coli) replisome stall torque was found.**
- **Assay geometry matters.**
  - In Jia, the daughter arms are anchored, so turns must accumulate ahead of the fork.
  - In Retzer 2026 (T7, lagging strand free), blocking parental rotation leaves the speed unchanged (96–99 bp/s). The fork rotates instead and no parental supercoils are detected. Processivity falls (117 → 52 kb) and polymerases accumulate at the fork.
  - So the split between turns held ahead and turns passed behind is set by how strongly fork rotation is resisted. That resistance has not been measured in vivo.

### Fraction of turns passed behind

- **No in-vivo partition fraction exists for any bacterium.**
- Precatenanes do form in vivo:
  - Wang 2008: E. coli sister cohesion lasts about 14 min, and extra topo IV shortens it to about 5 min.
  - Cebrián 2015: the evidence comes from plasmids with stalled forks.
- In yeast, rotation during elongation is small and actively restricted. The median catenane number does not grow with replicon size (Schalbetter 2015). My estimate is that about 1–3 % of turns go behind.
- Stracy 2019 (E. coli) argues that about 10 gyrases plus about 5 topo IV per fork are about 3-fold short of the required rate if they work at in-vitro speeds. The authors only *speculate* that rotation makes up the deficit.

### Topoisomerase rates (single molecule, proxies)

| Enzyme | Rate | Conditions | Source |
|---|---|---|---|
| E. coli topo IV, (+) supercoils | 180 strand passages/min (3/s); (−) supercoils 8/min | 25 °C; about 2× at 37 °C (data not shown) | Crisona 2000 |
| E. coli topo IV, left-handed braids | 2.5 crossings/s, processivity about 80 | Tight right-handed braids, which mimic precatenanes, were not relaxed | Stone 2003 |
| B. anthracis gyrase, (+) supercoils | Bursts of 107 ± 23 supercoils/s, about 6 per burst; averages ≥10/s in 65 % of runs | 22 °C | Ashley 2017 |
| E. coli gyrase, introducing (−) supercoils | About 0.3–0.4 Hz | 23 °C | Gore 2006 |

### Copy numbers and localisation

- **E. coli** (M9 glycerol, 37 °C):
  - GyrA: 1300–3300 per cell, giving about 600 functional and about 300 DNA-bound gyrases.
  - About 12 gyrases per replisome, sitting about 135 nm from it.
  - Gyrase dwell time is 7.7 s near the fork and 2.4 s elsewhere.
  - About 60 topo IV tetramers per cell (Stracy 2019; Zawadzki 2015).
  - With gyrase inhibited, topo IV alone supports about 14 kb/min, against 45 kb/min in the wild type (Khodursky 2000).
  - Secondary: an in-vitro arrest at σ ≈ +0.048 (Hiasa & Marians 1994), cited by Khodursky; I did not check the primary paper.
- **Caulobacter**:
  - ParC colocalises with the replisome (Wang & Shapiro 2004). This resolution cannot say whether it acts ahead of or behind the fork.
  - Gyrase localisation: not found.
  - Gyrase and topo IV copy numbers: not found. Aretakis 2019 Table S1 probably contains them but was blocked by a bot challenge, which I did not bypass.

## Q4: GapR and the fork

### Arias-Cartin 2017 (*Caulobacter*)

- **Eviction.** Each passing replisome removes GapR stepwise from the replicated DNA (FtsZ-depleted filaments, Fig. 7D).
- **No spontaneous unbinding.** On non-replicating DNA, GapR stays put for more than 100 min.
- **Timing.** Redistribution during S phase happens over minutes (time-lapse every 2 min).
- **Rebinding is not measured.** The model simply re-places evicted GapR at random positions on all DNA, both sisters included.
- **"Asymmetric"** means an ori-to-ter gradient, not a difference between the daughter chromatids.
- **Ahead of the fork.** GapR appears enriched directly ahead of the bright replisome (imaging only). The model explains this by the gradient inherited from the previous cycle, not by supercoiling.
- **Harju "~110 min".** This is the FRAP recovery time τ = 110 ± 28 min (n = 10; Fig. 7A–C).
  - It was measured at about 22 °C in non-dividing filaments, over a 20-min observation window.
  - The authors call it a likely *underestimate* of the dissociation time.
  - It is not a residence time measured during S phase.

### Guo 2018 (*Caulobacter*, PYE + glucose, 30 °C, synchronised, DNA-seq)

- **Fork speed:** wild type 32–34 kb/min; GapR-depleted cells (2 h in glucose) slow progressively to **12 kb/min at 60–80 min** (Fig. 3G).
- **With novobiocin:** low GapR plus 2.5 µg/ml novobiocin gives about 20 % of the wild-type elongation rate (Fig. 4D).
- **Topoisomerase stimulation** was measured in deliberately low-activity gel assays on reverse-gyrase-made (+)pUC19:
  - topo IV (2.34 nM), (+) relaxation: about 4-fold faster;
  - gyrase, both (+) relaxation and (−) supercoiling: about 2-fold faster.
  - The stated GapR concentration is 0.4 µM, but the methods arithmetic suggests about 37.5 nM. The gyrase concentration is given as 2.81 nM in the methods and 6.25 nM in the figure legend. Neither inconsistency is resolved.
- **Copy number:** about 3,000 GapR per cell.
- **No fork-relative ChIP.**

### Guo 2021, Lourenço 2020, Wei 2026

- **Guo 2021 (GapR-seq):** maps (+) supercoiling in E. coli and yeast only.
  - There is no analysis of forks and no synchronised replication.
  - The signal is relative enrichment, not σ.
  - GapR binding persists for more than 30 min after wash-out.
- **Lourenço 2020:** reports no binding constant, copy number or residence time.
- **Wei 2026:**
  - Magnetic tweezers: apparent Kd 475 ± 30 nM, Hill coefficient 3.25.
  - Biolayer interferometry: Kd 313–529 nM, rising with GC content.
  - No dissociation is seen within 1 h.

## Implications for the model (my assessment, not established)

1. **The current scenario is not supported.** "Fork near stall, with nearly all turns passed behind" has no support and is in tension with the data.
   - If rotation were easy enough to pass all turns behind, torque ahead would stay low (Retzer).
   - Near stall, the T7 fork slows and pauses (Jia), yet *Caulobacter* forks run at 32–34 kb/min.
   - GapR depletion, which reduces stimulation of (+) relaxation, slows forks about 3-fold. That suggests removal *ahead* limits fork speed in *Caulobacter*.
   - The only bacterial arrest σ found (+0.048, secondary) is well below the model's +0.12.
2. **A more defensible baseline:** most turns are removed ahead by gyrase and topo IV. A minority, unquantified, is passed behind and removed by topo IV over minutes. The torque ahead stays well below stall during normal elongation.
   - Treat the behind-fraction as a free parameter, bounded by Wang 2008 (cohesion about 14 min) and Schalbetter (a few % in yeast).
3. **GapR behind the fork.** Model GapR as evicted at fork passage and slow to leave on its own (τ off ≥ about 110 min, a lower bound). The rebinding delay is an unconstrained parameter.

## Biggest gaps

- In-vivo partition of turns between ahead and behind.
- Bacterial replisome stall torque and torque–velocity curve.
- *Caulobacter* gyrase and topo IV copy numbers, rates and gyrase localisation.
- GapR rebinding kinetics.
- Fork-relative GapR or GapR-seq data in synchronised *Caulobacter*.
- Calibrated σ ahead of forks in vivo.
