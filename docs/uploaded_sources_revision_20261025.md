# Uploaded sources: inherited NAP binding, measured mechanics, and useful next tests

25 October 2026. This note supersedes overbroad interpretations of the earlier uniform-start localization test. It does not replace the earlier mechanical null or claim that a biological mechanism has been identified.

## Main recommendation

Keep the NAP–topology project, but first make its baseline faithful to the source and its geometric output faithful to the measurements. The strongest question is:

**When does fork-driven protein eviction actually extend a chromosome, once inherited binding patterns, protein-specific mechanics and topoisomerase feedback are accounted for?**

The moving-force alternative remains an important countermodel. It is not promoted to a physiological explanation simply because its scalar profile has the right signs. Conversely, NAP occupancy alone is not a structural prediction.

## Source access in this pass

Four uploaded main papers were available: Arias-Cartin (18 PDF pages), Guo (39 pages including STAR Methods and supplementary figures), van Loenhout (5 pages including a cover), and Wei (20 pages). Wei's ZIP additionally contains a six-page PDF of Figs. S1–S6 and `Table S1.xlsx` (Sheet1, A1:AA249). Main results/model passages and relevant experimental methods/figures were read, and all six Wei supplementary figure captions were examined. The mechanical and washout entries in Table S1 were extracted and checked numerically.

The Arias-Cartin file does NOT include its separate Appendix, Expanded View or Code EV2. Crucially, its main paper does include a substantive Model simulations section on printed p.16; this suffices for the independent first-moment control below, not to authenticate the authors' code. The Science file does NOT contain Supporting Online Material S1–S8. Guo includes the relevant STAR assays and Fig. S7, but not every separate electronic table/movie. No claim of a complete supplementary audit is made for missing attachments. Attempts to retrieve the missing PMC/Science attachments did not yield their contents.

Third-party PDFs and the complete workbook are not committed or redistributed. Numeric excerpts retain DOI, cell ranges and workbook hash, distinct from original project code/licensing. The complete local package additionally records the hashes of the uploaded source files.

## 1. The original replication–eviction model remembers previous cycles

**Source finding:** Arias-Cartin et al. [A], main pp.12–13 and 16, use uniform random binding to extant DNA copies, negligible spontaneous dissociation in the baseline, complete displacement on encountering the replisome, and constant synthesis that doubles protein amount over a cell cycle. Replication occupies t=0.3–0.9 in normalized cycle time. Their second cycle inherits a descending ori–ter distribution from the first. This inherited gradient accounts for enrichment just ahead of the fork relative to more distal unreplicated DNA. The source explicitly states this; it is not a new mechanism discovered here.

**Correction to our previous interpretation:** For identical unreplicated sites with a shared pool,

    d(theta_i-theta_j)/dt = -(k_on*c+k_off)(theta_i-theta_j)

implies that EQUAL starting occupancies remain equal. It does not imply that unequal occupancies inherited from the previous cell cycle must disappear. Therefore, the uniform-start no-localization result does not establish that topology-sensitive affinity is necessary for the published GapR localization pattern.

Uniform binding SITES are not uniform initial OCCUPANCIES. A fluorescence accumulation in front of a fork is also not automatically a narrow genomic peak of fixed width. The source maps genomic coordinates to cellular geometry and applies an optical point-spread function.

### Independent first-moment implementation

`analysis/source_grounded_revision/model.py` implements the declared unsaturated, instant-rebinding model on genomic bins. This is an independent discretisation, NOT the authors' stochastic source-code reproduction.

For copy weights m_i and bound density per copy b_i, a fork event evicts E=m_i b_i, sets b_i=0 and m_i=2, then adds E/sum(m) to every per-copy density. This conserves total protein sum(m_i b_i). Constant synthesis adds the birth total over one normalized cycle. Division halves total molecule number but leaves each daughter's per-copy density unchanged. Between events, optional uniform exchange at rate k gives the exact update

    b_i(t+dt) = mean_m(b(t)) + P*dt/sum(m)
                + [b_i(t)-mean_m(b(t))]*exp(-k*dt).

The illustrative starting total is 1000 molecules. Without saturation the normalized first moments do not depend on that arbitrary total. No molecule count is fitted to experiment.

At half replication, compare per-copy density over x=0.5–0.6 to x=0.8–0.9, normalized by the birth mean. At 400 bins, the contrast is zero in cycle 1, 0.568803 in cycle 2, and 0.546995 in cycle 5 without exchange. Erasing the birth gradient makes it zero in every cycle. Exchange rates 1 and 10 per cycle reduce cycle-5 contrast to 0.282738 and 0.000369913. Rates are illustrative and not inferred from FRAP. Refinements use 200/400/800 bins. The largest absolute protein-ledger error is 7.28e-12 molecules in floating point.

This reproduces the qualitative inherited-gradient effect of the source under a declared discretisation; it is not a fit to microscopy, a proof of a narrow fork boundary layer, or a chromosome-deformation prediction. Five cycles are reported, not certified convergence to the exact periodic solution.

### Better distinguishing test

For an inherited-only, common-pool binding model, define Delta_ij=theta_i-theta_j for two still-unreplicated, otherwise equivalent sites. Then

    Delta_ij(t)*exp(integral_0^t [k_on*c(s)+k_off] ds)=Delta_ij(0).

The unsaturated instant-rebinding limit replaces that decay rate by the exchange rate. A measured deviation from the predicted inherited contrast could motivate site-specific affinity or another local source. The initial profile must be measured or generated by the cycle model, not set arbitrarily to zero. This is a proposed conditional diagnostic, not applied to real GapR trajectories here.

## 2. The 110-minute time is not a post-replication binding time

[A], main p.10 and Fig.7: GapR-Venus recovery was observed for 20 minutes in filamentous FtsZ-depleted cells, with fitted recovery time 110 +/-28 min (SD, n=10). The authors say this likely UNDERESTIMATES spontaneous dissociation time because new synthesis contributes to recovery. The claim is not that empty replicated DNA needs 110 minutes to refill. Their RE model in fact uses rapid uniform rebinding of displaced proteins.

Harju [H], main p.7, lists approximately 110 min as a GapR rebinding time. These are different observables. A source-based project should explicitly distinguish occupancy recovery, residence, exchange and geometric relaxation. This does not invalidate Harju's broader proposed RED mechanism, which also allows subsequent conformational relaxation.

Wei [W], Fig.6 and Methods, further shows that buffer-only washout and competition by free DNA produce different recovery/exchange behaviour. From Table S1 C212:H214, the mean BLI signal retained after 20 minutes is about 0.799 of the starting mean in buffer alone, versus 0.383 with competing DNA. These are ratios of condition means, not paired estimates or kinetic fits. Artificially imposing a single exponential would give 89.2 and 20.8 min, respectively; the code labels these as endpoint-only scenario calculations, NOT measured off-rates.

Use a finite free-protein pool and distinguish spontaneous dissociation, competitor-assisted exchange and fork eviction. Do not set an in-vivo k_off from a Hill concentration or from a mechanical relaxation time.

## 3. Measured GapR mechanics replace the hypothetical 10% shortening

[W], main Methods and Fig.3: the persistence/contour measurements use NICKED DNA under controlled force, in 100 mM NaCl. This suppresses accumulated torsion in that assay. They do not measure a crowded, supercoiled chromosome's end-to-end response.

The uploaded table gives the following recomputed means from listed replicates:

| Concentration | Bending persistence, nm | Contour length, micrometres |
|---|---:|---:|
| 0 nM | 39.440960 (n=6) | 3.290943 (n=7) |
| 800 nM | 65.575282 (n=7) | 3.137956 (n=7) |
| 1400 nM | 71.600797 (n=3) | 3.005177 (n=3) |

Exact cells: persistence rows 49,54,56, B:H; contour rows 63,68,70, B:H. Units are from main Fig.3. Published summary cells J:K are preserved separately, not silently overwritten.

For the illustrative long, free Gaussian-chain limit, mean end-to-end distance scales as sqrt(L*l_p). Plugging in the 800 nM group means gives

    p = 65.575282/39.440960 = 1.662619,
    q = 3.137956/3.290943 = 0.953513,
    binding ratio = sqrt(p*q) = 1.259098,
    reverse/eviction ratio = 1/sqrt(p*q) = 0.794219.

Thus that particular mechanical model predicts EXTENSION on binding and CONTRACTION on removal, contrary to the simple rule that eviction of any NAP must extend DNA. In the rodlike short-segment limit the ratio is q<1, so the sign is scale-dependent. The 1400 nM plug-in long-chain binding ratio is 1.28754 from listed replicates, or 1.29373 from supplied summary cells: the qualitative sign is unchanged.

These are ratios of group means used as constitutive scenarios. Pairing between experiments, full joint parameter covariance, confinement, bridges, topology, heterogeneous occupancy and chromosomal coarse-graining are NOT supplied by this calculation. It is not a claim of 26% extension in vivo, or a rejection of every NAP mechanism. Applying saturated-tether parameters uniformly across a chromosome would require an occupancy model.

### Data audit without silently repairing the source

Fourteen of the sixteen Fig.3c/d group means reproduce to rounding. At 1400 nM, listed means 71.688396 nm and 3.030464 micrometres differ from the simple averages of the visible three replicates, 71.600797 and 3.005177. Additional filtering or inputs may be missing. Most other reported errors numerically match population-SD/sqrt(n), rather than sample-SD/sqrt(n); both are retained in the audit CSV. These discrepancies do not overturn the sign test but prevent treating every printed uncertainty as an independently verified conventional SEM.

Table S1 contains fitted parameters and point summaries, not all raw force-extension time series. We therefore reproduced arithmetic, not the original WLC fits. Fig.7b's P=0.13 remains the reported result; no reclassification of significance is made here.

## 4. Guo supports feedback, but not an arbitrary mechanistic law

[G], main Fig.7 (printed pp.11–12): at the reported 0.4 micromolar GapR condition, positive-supercoil relaxation was stimulated roughly fourfold for Caulobacter topo IV and twofold for Caulobacter gyrase. The deliberately low baseline enzyme activity was chosen to reveal stimulation. Fig.S7 shows substrate/species dependence and negative protein controls. This is much stronger evidence for the SIGN of a feedback link than for the absolute in-vivo removal rate.

The Methods and Fig.S7 discuss different enzyme concentrations/conditions; do not force them into one universal exponential decay coefficient. The figure labels use micromolar, not the millimolar artefact in some parsed text. An additional concentration ambiguity remains: the STAR mixing wording states 1.5 microlitres of 400 nM GapR followed by a 16-microlitre reaction, whereas the main figure labels 0.4 micromolar. If 400 nM were a literal stock concentration, the dilution would be 37.5 nM. Retain the reported figure condition but do not derive an absolute kinetic coefficient without resolving the mixing convention.

[G], Fig.3, shows GapR depletion also changes initiation and fork progression: wild-type roughly 32–34 kb/min versus late depleted progression about 12 kb/min. Thus a biological GapR perturbation is not a clean change of one removal parameter at fixed v. Fixed-v simulations remain useful controlled mathematical experiments, but the physiological comparison must record actual fork progress.

[G], Fig.5C, did not detect bridging in its mixed-length EMSA; [W] discusses other experiments supporting bridging. Assay-dependent observations must not be collapsed into 'every bound GapR creates a bridge'. [G] estimates about 3000 protein molecules/cell; that is a further warning against blindly using uniformly saturated-tether mechanics for the entire chromosome.

## 5. Plectoneme hopping is not a twist diffusivity

van Loenhout et al. [V] use 21-kb torsionally constrained tethers, forces 0.4–3.2 pN and NaCl 20–300 mM, with about 25% of contour in plectonemes. They observe continuous sliding and relocation events completed within the 20-ms camera resolution, with distances up to 15 kb. Nucleation/hopping rates and lifetimes depend strongly on force/salt. The event duration is not the waiting time. Their selected long-lived trajectories for diffusivity estimation are not the full renewal population.

A diffusion-only genomic transport coefficient cannot simultaneously be identified with continuous plectoneme displacement, twist diffusion and long-distance plectoneme relocation. A conservative jump operator would be an optional model extension, but its kernel/rate cannot be transferred unaltered from this short tensioned tether to a protein-bound chromosome. The Science SOM remains absent, so the full tracking corrections have not been independently reproduced.

## 6. Ranked directions after these uploads

1. **Highest immediate value: source-faithful, multi-generation RE plus measured mechanics.** Use inherited initial profiles and synthesis, compare slow exchange to memory erasure, then calculate the SAME mean segment-distance statistic under explicit protein actions. This fixes a missing baseline and can yield a genuine, testable sign/scale result.
2. **Mechanistic extension: topology-sensitive binding and topoisomerase feedback on that baseline.** Fit or bound only quantities that matching assays identify. Test affinity-only, removal-only and full feedback; distinguish inherited occupancy contrast from newly induced contrast. Do not require the desired deformation signs by construction.
3. **Parallel control: physically specified mechanical forcing.** Keep reaction forces, 3D orientation and the already-derived force/preferred-strain equivalence. Compare restricted mechanisms; arbitrary force and arbitrary preferred-strain fields cannot be identified from geometry alone in the fixed harmonic system.
4. **Data/inference robustness.** Reproduce Harju profile normalisation, offsets, replication timing and multiscale observation before fitting. Configuration samples are needed for orientation/covariance; scalar means alone are insufficient. Genomic-association analysis and whole-chromosome MD remain unperformed.

The project has not become 'prove GapR causes the wake'. The useful target is to identify which combinations of history, molecular kinetics and mechanics are needed by observations. A short talk can show (i) inherited binding defeats a uniform-start inference, (ii) measured stiffening defeats universal occupancy-to-compaction conversion, followed by a constrained prediction to test. These are model/source results, not completed biological validation.

## Execution and scope

14 new unit tests passed. The new runner executed 200/400/800-bin controls, five cycles, three exchange rates and history-retained/erased comparisons. All old source modules and their numerical outputs were retained; their full suites were not rerun. No Harju structural profiles were fitted; no explicit torsional or whole-chromosome simulation was run. No hosted CI claim is made. No slides were redesigned in this source-analysis pass.

## Primary sources

[A] Arias-Cartin et al. (online 2016; journal issue 2017), *Replication fork passage drives asymmetric dynamics of a critical nucleoid-associated protein in Caulobacter*. DOI 10.15252/embj.201695513. Uploaded main pp.10–16, Figs.7–8, Model simulations.

[G] Guo et al. (2018), *A bacterial chromosome structuring protein binds overtwisted DNA to stimulate type II topoisomerases and enable DNA replication*. DOI 10.1016/j.cell.2018.08.029. Main Figs.3,5,7; STAR topo IV/gyrase assays; S1,S5,S7. PDF page indices differ from printed pages.

[V] van Loenhout et al. (2012), *Dynamics of DNA Supercoils*. DOI 10.1126/science.1225810. Printed pp.94–97, especially Figs.3–4.

[W] Wei et al. (2026), *GapR stiffens AT-rich and overtwisted DNA leading to differential effects on transcription based on gene context*. DOI 10.1093/nar/gkag729. Main Methods, Figs.3,6,7; supplementary Figs.S1–S6 and Table S1.

[H] Harju et al., DOI 10.1101/2025.04.03.647011, supplied main posted 8 April 2025 and supplement. Main pp.6–9 and SI section 7. Later-version reconciliation is not claimed.
