# Literature ledger for the physical model (17 November 2026)

Produced under the confirmed
[physical-model brief](../../docs/PHYSICAL_MODEL_LITERATURE_BRIEF_20261117.md).

**Search method.**
- Five literature agents searched primary sources. Each record states its
  access level, its location in the source, and a quote under 15 words.
- Each agent checked its own quotes against its saved source text.
- I re-checked the claims used for the Harju audit and the model; those are
  marked **checked** below.

**Files.**

| File | Contents |
|---|---|
| `agent1_Q1_Q6.*` | In-vivo σ; σ → compaction |
| `agent2_Q2_Q7.*` | Topological domains; transcription supercoiling |
| `agent3_Q3_Q4.*` | Fork torsion, topoisomerases, GapR |
| `agent4_Q5_Q8.*` | Behind-fork state; synchrony |
| `agent5_alternatives.*` | NAP dilution, nucleoid density, SMC, inference artefacts |
| `reading_ledger.json` | All 339 records merged: 275 verified in source, 27 secondary, 37 unverified or not found |
| `references.bib` | BibTeX for all 112 DOIs, from doi.org content negotiation. `bib_failures.json` is empty |
| `build_ledger.py` | Rebuilds the two files above |

Corrected citations (agent 3; not used in place of checks):

- Cebrián et al. 2015 is J Biol Chem 290:13725 (not PNAS).
- Schalbetter et al. 2015 is PNAS 112:E4565 (not eLife).
- Reisenauer & Shapiro 2002 is DOI 10.1093/emboj/cdf490.

## Values for the model

**Status labels used in the tables:**

- **checked:** re-checked by me against the source (PubMed abstract or PMC
  full text).
- **agent:** verified in source by an agent, not re-checked.
- **secondary:** taken from a review or citing paper.

Values from organisms other than *Caulobacter* are proxies.

### Supercoiling level and compaction

| Quantity | Value | Organism | Source | Status |
|---|---|---|---|---|
| Free (torsionally active) σ | −0.036 ± 0.005 | Salmonella | Rovinskiy 2012, Table 1 | agent |
| Free (torsionally active) σ | ≈ −0.042 | E. coli | Rovinskiy 2019 | agent |
| Total plasmid σ | −0.069 | E. coli | Rovinskiy 2019 | agent |
| Total plasmid σ | −0.057 | S. pneumoniae | García-López 2022 | agent |
| Free fraction of linking deficit | ~40 % | E. coli | Bliska & Cozzarelli 1987 | agent, abstract |
| Caulobacter absolute σ | not found | — | — | — |
| Compaction vs σ (simulation, 21.6-kb ring, no crowders) | −4.4 / −7.1 / −7.9 / −8.4 % at σ = −0.027 / −0.052 / −0.065 / −0.078. Saturating | — | Joyeux 2020, Fig. 3 | agent |
| Same, with crowders | Stalls or reverses beyond \|σ\| ≈ 0.03 | — | Joyeux 2020 | agent |
| Harju's "~8 %" | −8.5 % (Rg 82 → 75 nm) at σ = −0.05; single simulation in a review | — | Joyeux 2015 | agent |
| Harju's "~5 %" (gyrase inhibition) | Abstract reports **no** nucleoid expansion from gyrase reduction alone | E. coli | Stuger 2002 (PMID 12241080) | **checked** (abstract) |
| Sign asymmetry | Positively supercoiled loci make more Hi-C contacts (correlational, 0.5–1.5 Mb scale) | E. coli | Fu 2024 | agent |
| Novobiocin effect on Hi-C | Contacts at 20–200 kb "significantly reduced" | Caulobacter | Le 2013, Fig. 3 | agent |

### Domains and supercoil spreading

| Quantity | Value | Organism | Source | Status |
|---|---|---|---|---|
| Topological domain size | Mean 9 kb (95 % CI 6–16), random placement | E. coli | Postow 2004 | agent |
| Topological domain size | Median 13 kb | Salmonella | Stein 2005 | agent |
| Barrier turnover | 10–20 min (transcription-induced) | — | Deng 2004 | agent |
| Hi-C interaction domains (CIDs) | 23 CIDs of 30–420 kb | Caulobacter | Le 2013 | agent |
| Supercoil-diffusion block | Even a 60-nt transcript blocks it; "Hi-C and supercoiling domains are not equivalent" | Caulobacter | Le & Laub 2016 | agent |
| Plectoneme diffusion | ~0.1 µm²/s (~1 kb²/s at 0.8 pN), plus hops | In vitro | van Loenhout 2012 | agent |

### Fork torsion, topoisomerases and GapR

| Quantity | Value | Organism | Source | Status |
|---|---|---|---|---|
| Fork speed, wild type | 32–34 kb/min | Caulobacter | Guo 2018, Fig. 3G | agent; earlier repo note |
| Fork speed, GapR-depleted | ~12 kb/min at 60–80 min | Caulobacter | Guo 2018, Fig. 3G | agent; earlier repo note |
| Fork speed, our dispersion fit | ≈ 35 kb/min | Caulobacter | Harju/Le input maps | our analysis |
| Replisome stall torque | 21.9 ± 4.4 pN·nm, daughter arms anchored | T7 | Jia 2025 | agent |
| Replisome rotation | Bursts sustain synthesis; excess rotation raises pausing and lowers processivity | T7 | Retzer 2026 (PMID 41477827) | **checked** (abstract) |
| Fork arrest under positive supercoiling | σ ≈ +0.048 | In vitro | Hiasa & Marians 1994 | secondary |
| Gyrase near the fork | ~12 per fork; dwell ~8 s vs ~2 s elsewhere | E. coli | Stracy 2019 (PMID 30445553) | **checked** (abstract) |
| Gyrase activity | Bursts of 107 ± 23 supercoils/s, ~6 per burst | B. anthracis | Ashley 2017 | agent |
| Topo IV activity | 180 vs 8 strand passages/min on (+) vs (−) supercoils | E. coli | Crisona 2000 | agent |
| Topo IV copy number | ~60 per cell | E. coli | Zawadzki 2015 | agent |
| Topo IV at the replisome | ParC colocalises | Caulobacter | Wang & Shapiro 2004 | agent, abstract |
| Topo IV expression | *parE* rises ~20× at G1/S | Caulobacter | Ward & Newton 1999 | agent, abstract |
| Gyrase expression | *gyrB* silent in swarmer cells | Caulobacter | Rizzo 1993 | agent, abstract |
| GapR turnover | FRAP τ = 110 ± 28 min, a lower bound on dissociation | Caulobacter | Arias-Cartin 2017, Fig. 7C | **checked** (full text) |
| GapR at the fork | Evicted by the fork; concentrated just ahead of the replisome | Caulobacter | Arias-Cartin 2017, Figs. 6D, 7D | **checked** |
| GapR stimulation of topoisomerases | Topo IV ~4×, gyrase ~2× (gel assays) | — | Guo 2018 | agent |

### Behind the fork, synchrony and NAPs

| Quantity | Value | Organism | Source | Status |
|---|---|---|---|---|
| Origin-proximal sister separation | 2–4 min after initiation; cohesion < 2 min | Caulobacter | Jensen 2006 | **checked** |
| Terminus sister association | 20–30 min after replication | Caulobacter | Jensen 2006 | **checked** |
| Origin cohesion | ~14 min (5 min with extra topo IV) | E. coli | Wang 2008 | agent |
| Locus splitting after replication | 7–10 min | E. coli | Joshi 2011 | agent |
| Synchrony, other lab (PYE, 30 °C) | 50 % initiated at ~16 min | Caulobacter | Jensen 2006 | **checked** |
| Synchrony, Le/Harju data | Initiation SD 6.4 ± 0.4 min; ~37 % initiated at 10 min | Caulobacter | Our dispersion fit | our analysis |
| HU in vitro | Stiffens DNA, back to bare-DNA flexibility after ~2 h | — | Kundukad 2013 | **checked** (abstract) |
| HU in vitro | Stretch rises to a peak at ~20 min, compacts over ~2 h | — | Guttula 2018 | **checked** (abstract) |
| HU in vivo dwell | ~0.1 s | E. coli | Bettridge 2021 | agent |
| Nucleoid size | Tracks cell size, not DNA content, so DNA density rises in S phase | Caulobacter | Gray 2019 | agent |
| SMC in Caulobacter | Within ~±350 kb of ori, 16–19 kb/min. Δsmc leaves short-range intra-arm contacts largely unchanged | Caulobacter | agent 5 records | agent |

## Main gaps

- *Caulobacter* absolute σ and its free/constrained split.
- *Caulobacter* topological-domain size and barrier permeability.
- In-vivo partition of fork-generated turns between ahead and behind, for any
  bacterium.
- Any bacterial replisome stall torque.
- Rate at which gyrase restores σ on daughter DNA.
- GapR rebinding kinetics.
- NAP copy numbers through the *Caulobacter* cell cycle. The Aretakis 2019 and
  Zhou 2015 supplements were not downloaded, since downloading needs approval.
