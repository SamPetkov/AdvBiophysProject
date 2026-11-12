# GapR, replication and loop extrusion: working literature folder

This folder is the GitHub reading collection. Zotero was explicitly dropped
at the user's request. `references.json` contains DOI-resolved bibliographic
metadata; full-text downloads remain in the ignored `.cache/papers/`.

**Source-availability correction:** selected Wei Table S1 numeric excerpts
were already retained from an earlier user-supplied workbook. Recent failed
downloads did not recover the full original file. See the
[re-audit and original-direction test design](../../docs/SUPERCOILING_TEST_DIRECTION_20261112.md)
for available bending/contour/BLI rows and unresolved calibration gaps.

**12 November reading update:** the
[focused methods collection](../model_improvements_20261112/README.md) adds
seven papers, revisits two earlier sources and checks the TORCphysics
correction. It accompanies the completed adjacent-domain analysis and a
ranked plan for the next model improvements; reading/access limits are explicit.

## Evidence matrix and reading priorities

| Source | System and evidence | Constraint on our model | Boundary of the evidence |
|---|---|---|---|
| [Harju et al., v1/v2](https://doi.org/10.1101/2025.04.03.647011) | Caulobacter time-course Hi-C, microscopy, inferred polymer ensembles | Compare the source mean Euclidean distance at 40-kb separation with identical normalisation | Inferred distances are not direct measurements of DNA twist or writhe. API verifies v1: 8 Apr 2025; v2: 5 May 2026. Full-text version reconciliation remains pending |
| [Wei et al., 2026](https://doi.org/10.1093/nar/gkag729) | Magnetic tweezers and biolayer interferometry; full JATS text read | Separate preferred twist, stiffness, contour length, sequence preference and catalytic effects. Reserve another force or postbuckling slope for validation | Apparent concentration response is not occupancy. Tether extension is not chromosome distance. Table S1 has not been retrieved; the downloaded HTML challenge is not data |
| [Guo et al., 2018](https://doi.org/10.1016/j.cell.2018.08.029) | Caulobacter GapR structure and topoisomerase assays; retained primary-source audit | Motivates overtwist recognition and a separately controlled catalytic route | In-vitro band-fraction slopes do not identify a cellular first-order rate. Current full-text retrieval failed; retain the previous evidence ledger rather than inventing new readings |
| [Arias-Cartin et al.](https://doi.org/10.15252/embj.201695513) | Caulobacter GapR and replication-associated redistribution; retained source audit | Finite protein pool, fork eviction and rebinding are alternatives to a prescribed enrichment profile | Protein localisation does not provide a geometry constitutive law; requires renewed full-text reading |
| [Lourenco et al.](https://doi.org/10.1128/mBio.00448-20) | GapR bridging assays; retained source audit | Keep crosslinking as a conditional comparator with assay-specific support | Do not assume a universal in-vivo crosslink stiffness or reconcile conflicting assays by assertion |
| [Marko, 2007](https://doi.org/10.1103/PhysRevE.76.021926) | Stretched supercoiled DNA theory | Common-tangent mechanics, force/linking conventions and relaxation controls | A force-clamped tether is a different ensemble from confined, branched replicated DNA |
| [Vanderlinden et al.](https://doi.org/10.1093/pnasnexus/pgac268) | DNA fluctuations and topological domains | Domain permeability and domain lifetime should be explicit test parameters | Does not establish that bacterial SMC is a perfect torsional insulator |
| [Harju et al., 2024](https://doi.org/10.1038/s41467-024-49039-w) | Replicating bacterial chromosome polymer model | Prior baseline for geometry, topology, origin pulling and segregation | Segregation success does not validate a GapR compaction mechanism |
| [Liao et al., 2025](https://doi.org/10.1038/s41467-025-62596-y) — newly added | Bacillus subtilis: controlled SMC/replisome collisions, ChIP-seq, Hi-C and replication profiling; published primary text inspected | Include blocking/release and occasional bypass as alternative collision rules | Different bacterium; collision behaviour is not a measurement of torsional insulation. Code: hbbrandao/bacterialSMCtrajectories; GEO GSE282455 |
| [Ren et al., 2025](https://doi.org/10.1038/s41598-025-86946-4) — newly added | B. subtilis with excess DNA-binding proteins; full JATS text read | Adversarial control against assuming every NAP obstacle strongly slows SMC | Tested proteins and organism do not establish GapR-specific permeability; GEO GSE269767 |
| [Janissen et al., 2024](https://doi.org/10.1126/sciadv.adt1832) — newly added | Eukaryotic SMC single-molecule twist measurements; full JATS text read | Motivates a distinct active twist-injection comparator and a work ledger | Reported approximately -0.6 linking turns per step cannot be assigned as a measured Caulobacter SMC parameter |
| [Davidson et al., 2025](https://doi.org/10.1016/j.celrep.2025.115856) — newly added | Eukaryotic cohesin supercoiling and loop formation; primary abstract inspected | Keep motor-generated supercoiling distinct from passive insulation and topoisomerase relaxation | Full methods reading pending; no bacterial torque calibration follows |
| [Maytin et al., 2026](https://doi.org/10.1002/pro.70604) — newly added | 543-kbp minimal-cell polymer simulation; full JATS methods text read | Additional implementation comparator for SMC, topoisomerases and segregation; [data/code](https://doi.org/10.5281/zenodo.19959420) | Different genome and absent ParABS; not a substitute for the Harju baseline or a GapR test. Full methods text now checked: supercoiling omitted, softened excluded volume approximates strand passage, and an additional swelling equilibration counters compaction |

## Physical hypotheses retained for discrimination

1. GapR changes preferred twist and local elastic properties without changing
   total linking in a closed domain. Its effect can depend on the initial
   linking constraint and need not be compaction.
2. GapR changes catalytic relaxation, independently of its passive mechanics.
3. SMC acts as a transparent, leaky or closed torsional gate. This is a
   hypothesis to test, not a bacterial measurement.
4. SMC actively injects twist or transports a torsional field. That route needs
   explicit motor work, a declared topological convention and organism-specific
   parameter uncertainty.
5. Finite-pool NAP redistribution can explain some transients without the
   above torsional mechanisms. Use it as a comparator, not an imposed source.

## Acquisition limitations

The bioRxiv API supplies versions and abstracts, but both observed JATS URLs
returned HTTP 403 in this session. The EPMC full-text API supplied authentic
Wei, Janissen and Ren XML. Guo XML returned HTTP 500. The PMC Wei supplement
URL returned HTML, not a ZIP; no missing values were inferred from it.
Scientific conclusions must identify which source text or retained ledger
actually supports them. No claim of an exhaustive literature search is made.

The supplied **34-page Harju supplement** was subsequently recovered from
the shared Drive. Model/scale methods, resolution correction, local-extension
controls, S14–S16 captions and Table S2 were read. All 58 PDF table values
match the retained table exactly and the new raw-ensemble recomputation
within tolerance. The supplement lists Maria Billini while the supplied
main PDF does not; its version remains unverified. [Specific calibration,
dimensional and source/paper issues](../../docs/SOURCE_METHODS_AUDIT_20261109.md)
remain open rather than being silently resolved by the source defaults.

## Additional bacterial-specific sources found

- [Rumyantseva et al., 2025](https://doi.org/10.1016/j.abb.2025.110641): primary abstract inspected. Ureaplasma parvum Smc-ScpAB extrudes loops in vitro in their assay, whereas the Bacillus subtilis homologue did not. This is direct reason to preserve species/assay dependence instead of assigning one universal bacterial motor law. Full text not acquired.
- [SMC segment-capture simulations, 2026](https://doi.org/10.7554/eLife.106752): full JATS results, methods and limitations now read. The prokaryotic model uses **archaeal** SMC structures and an 800-bp duplex, with imposed nucleotide-state potential switches; productive simulations give 216 ± 71 bp translocation. This is not a bacterial/Caulobacter measurement. DNA ends are free to release twist; the model omits a safety belt and does not simulate the eukaryotic -0.6-turn result. State lifetimes are prescribed, salt is 300 mM to accelerate motion, and transition rates/free-energy barriers are not predicted. Do not assign this model a cellular torsional injection law.
- [Klenin and Langowski, 2000](https://doi.org/10.1002/1097-0282%2820001015%2954%3A5%3C307%3A%3AAID-BIP20%3E3.0.CO%3B2-Y): primary abstract inspected as an algorithm reference for polygonal writhe. No implementation of its methods is claimed here.

## Closed-domain geometry sources

- [Au, 2008](https://doi.org/10.3970/cmes.2008.029.151): full primary paper inspected, particularly the Gauss integral and spherical-quadrilateral interpretation. Our independently implemented segment-pair calculation is checked against direct Gauss-Legendre quadrature.
- [Wardetzky, geometric aspects of discrete rods](https://ddg.math.uni-goettingen.de/pub/Rods_Oberwolfach.pdf): full three-page author note read. Material frames, parallel transport and holonomy motivate the independent ribbon check. Our tangent-difference bending discretisation is explicitly not a claim to implement the complete DER algorithm.
- [van Oosterom and Strackee, 1983](https://doi.org/10.1109/TBME.1983.325207): primary bibliographic record verified for the solid-angle triangle formula; full original article not acquired. Near-crossing square-segment limits provide an independent analytical check of the implemented formula and branch.

## Procida/hypothesis continuation

- [Guo et al., 2021](https://elifesciences.org/articles/67236): primary magnetic-tweezer results inspected. GapR increases tether extension under positive supercoiling, motivating an explicit stress-buffer/redistribution comparator rather than a universal compaction law. Its in-vivo mapping experiments include E. coli and yeast; they do not directly measure Caulobacter fork-relative chromosome distances.
- [Sathe and Chatterji, October 2026 preprint](https://arxiv.org/html/2610.03118v1): primary model, simulation and appendix sections inspected. Transient ParABS contacts and effective loops provide a new geometry comparator. The model permits strand crossings, lacks a verified absolute friction/time calibration, and has not been tested here against Harju's local-distance profiles. Polymer connectivity changes are not a DNA twist/writhe conservation model.

The bibliography now has 20 entries with explicit reading status. Repeat
full-text API attempts for Guo 2018 and Arias-Cartin 2017 returned HTTP 500;
the earlier evidence ledgers remain the source for unrecovered full methods.
[The new hypothesis/data report](../../docs/HYPOTHESES_AND_PROCIDA_20261109.md)
separates source evidence, analytical sign controls and proposed mechanisms.

**12 November access follow-up:** a bounded repeat attempt did not recover
Wei Table S1. The publisher/PMC readers returned access errors or a challenge;
the CDN attachment path inferred from cached JATS returned HTML with HTTP
404. A public-archive probe was stopped without captured responses. The
[attempt receipt](access_attempt_20261112.json) preserves the distinction
between attachment metadata, failed responses and actual data. No new
mechanical calibration or supplement reading is claimed.
