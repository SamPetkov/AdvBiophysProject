# Research programme and presentation selection

Scope clarified on 24 October 2026: **explore the worthwhile directions for the paper/project; select the strongest scientific result for the talk.** The eight-minute presentation is not a restriction on the research programme. About one minute introduces Harju et al.; the remaining seven minutes develop one coherent contribution.

This supersedes the earlier deadline-only ranking and three-day plan. The coupled NAP--torsional-load model is an existing starting point, not a predetermined conclusion or guaranteed presentation winner. Existing code, pilot results and provenance remain unchanged by this planning update. No new simulations or biological fits were performed for this update.

## Unifying scientific question

**What can the structural response to a moving replication fork tell us about chromosome mechanics, molecular turnover, and the mechanisms organizing the chromosome?**

Harju et al. infer extension behind the forks, compaction ahead, and relaxation after replication. They propose NAP eviction/rebinding and supercoiling, acknowledge their possible coupling, and represent their local mechanical consequences phenomenologically in the polymer model [H, Fig. 4; Discussion; Methods, “Modeling changes in local extension around the replication forks”]. These are the starting observations and hypotheses, not causal conclusions established by our project.

## Research branches: eligible on scientific merit, not a fixed ranking

| Branch | Scientific question | Result that would justify presenting it | Smallest informative first test |
|---|---|---|---|
| A. Coupled chemistry and torsional load | Does feedback create, suppress or reverse a localized fork response? | A controlled mechanism or no-go result with a distinguishing perturbation prediction | Compare affinity-only, removal-only, full-feedback and protein-supply controls using identical bookkeeping |
| B. Occupancy-to-geometry mechanics | When does binding compact a segment, and when can stiffness or contour changes produce a different response? | A derived, scale-dependent mechanical response rather than arbitrary fitted gains | Compute the same mean end-to-end statistic as Harju for a small segment model; test uncertainty in the mechanical parameters |
| C. Memory and rate identifiability | Is geometric relaxation set by occupancy recovery, polymer response, or a mixture? | An identifiability result plus a measurement that separates the alternatives | Analytical two-stage model and synthetic recovery at the six observation times |
| D. Moving-fork length scales | Do wake widths distinguish recovery, transport/removal, and topological barriers? | A scaling law or data collapse that predicts an uncalibrated condition | Derive constant-speed limits, then vary speed with other parameters fixed before adding realistic covariation |
| E. Inference and observation robustness | Which structural features are robust to constraints, normalization and population mixtures? | A persistent feature or an explicit alternative ensemble fitting the same measured constraints | Compare full, Hi-C-only and origin-only processed outputs; then assess what additional sampling is needed |
| F. Local-to-global organization | Can local decompaction delay sister separation or alter segregation? | A quantitative link from local kinetics to global organization, beyond the paper's imposed-spring example | Couple only a mechanically justified local response to a reduced polymer; compare matched global conditions |
| G. Genomic heterogeneity | Can fork speed, transcription or domain boundaries explain residual locus dependence? | A residual spatial pattern or out-of-region prediction after matching replication age and window size | Align the two arms in replication-age coordinates before testing genomic covariates |
| H. Dynamical consistency | What transition laws are compatible with independently inferred time-point ensembles? | A clearly assumption-dependent dynamical bound or a useful comparison of trajectory priors | A small-state maximum-caliber prototype, not a claim that snapshot data uniquely identify trajectories |

These branches share inputs and can support each other. They do not all require full implementation before selecting a talk. Conversely, an ambitious direction is not excluded merely because it will not fit on the main slides. Reduced polymer simulation and explicit topology-resolving MD are methods for answering particular branches, not mandatory deliverables or substitutes for a scientific question.

## A. Coupled NAP--torsional-load model

Reuse the checked finite-pool bookkeeping, with declared site doubling, eviction, transport and supply assumptions. Keep the existing local-exchange Part 6 model separate from the newer globally mixed free-pool variant.

A generic local-exchange travelling-frame model is

\[
-v_f b'=R,\qquad -v_f c'=D_c c''-R+P,
\]
\[
-v_f s'=D_s s''+j(\xi)-[k_0+k_G b]s,
\qquad R=k_{\rm on}c\,e^{\gamma s}(S-b)-k_{\rm off}b.
\]

The globally mixed variant instead determines a common free concentration from the finite total pool. Neither representation should be silently identified with measured protein diffusion along genomic distance.

Candidate outputs: ahead/background contrast, depletion behind, relaxation, spatial widths, protein-supply sensitivity and response to load-removal perturbation. Distinguish enrichment relative to unreplicated background from enrichment above the pre-replication level. Distinguish all occupancy outputs from chromosome extension.

A potentially strong result is that affinity enhancement and enhanced load removal compete, rather than simply adding compaction. Test the range of this statement; do not extrapolate one pilot parameter set into a universal biological claim. Failure over a bounded grid excludes that tested region only, not every NAP mechanism.

## B. Mechanical response: a separate scientific problem

The comparison statistic is

\[
E_n(i,t)=\frac{\langle|\mathbf r_{i+n}-\mathbf r_{i-n}|\rangle_t}
{\langle|\mathbf r_{i+n}-\mathbf r_{i-n}|\rangle_0}-1.
\]

It is not occupancy, radius of gyration or RMS end-to-end distance. Harju already connects sub-resolution changes to coarse-grained spring length/stiffness [H, Methods]; our extension must constrain that connection, not simply introduce another arbitrary spring profile.

Study a map from contour length, bending stiffness, torsional state, bridging and confinement to the distribution of segment separations. Use only experimentally supported combinations for the chosen protein; record organism, assay and uncertainty. A worm-like-chain calculation is a tractable benchmark, but its RMS formula is not automatically the mean-distance observable above, and free-chain results cannot be imported into confinement without qualification.

Success can be a robust sign, a scale-dependent sign change, or proof that the available parameter bounds do not determine the sign. A small polymer simulation can test this map before whole-chromosome MD is justified.

## C. Relaxation, memory and identifiability

The supplement reports approximately ten-minute decay estimates and poorer fits at some larger averaging scales [S, sec. 7.1 and Table S2]. Separate residence time, occupancy recovery and geometric relaxation.

For the explicit illustrative assumptions

\[
\dot u=-u/\tau_b,\quad \tau_m\dot e+e=A u,\quad u(0)=1,\ e(0)=0,
\]

\[
e(t)=\frac{A\tau_b}{\tau_b-\tau_m}
\left(e^{-t/\tau_b}-e^{-t/\tau_m}\right).
\]

For unequal positive times, exchanging \((\tau_b,\tau_m,A)\) with
\((\tau_m,\tau_b,A\tau_b/\tau_m)\) preserves the geometric curve. This is an exact ambiguity of this model, not proof that the biological system follows it. Its value is a requirement for an additional observable, such as occupancy recovery, rather than a new universal claim that a measured decay identifies one molecular rate.

Compare common, locus-dependent and two-stage models with baselines and replication-time uncertainty. Use synthetic recovery and blocked tests; overlapping genomic windows are not independent experimental replicates.

## D. A concrete discriminating calculation: fork-speed response

The paper already uses wake length = fork speed times relaxation time [H, Results]. Do not present that relation alone as our discovery. A more informative extension compares it with an ahead transport/removal length.

Assume a locus receives a perturbation at fork passage and then relaxes as \(e(a)=e_0\exp(-a/\tau)\), where \(a\) is replication age. For constant speed and negligible spatial spreading of that response,

\[
\ell_{\rm behind}=v_f\tau.
\]

Separately, assume a stationary effective-load profile ahead of a narrow source, with constant diffusion \(D_s>0\), removal \(\kappa>0\), no distributed source ahead, and \(s(\xi)\to0\) for \(\xi\to\infty\). The homogeneous equation is

\[
D_s s''+v_f s'-\kappa s=0.
\]

Its decaying exponential has length

\[
\ell_{\rm ahead}=
\frac{2D_s}{v_f+\sqrt{v_f^2+4D_s\kappa}}.
\]

At fixed \(D_s,\kappa,\tau\), increasing speed lengthens the age-controlled wake but shortens the ahead load profile. This is a calculation from stated reduced-model assumptions, not an observed result or a priority claim. It motivates a speed perturbation test. The load length is not automatically the geometric compaction width: the mechanical/observation map, finite source width, domain boundaries, and feedback can alter it. In real perturbations speed and other rates may change together; identify these covariations rather than treating this controlled derivative as an unconditional prediction.

## E. Robustness of inference

The paper already compares full, Hi-C-only and origin-only MaxEnt models: the Hi-C-only model retains local fork-associated structure but changes the recovery near the origin [S, sec. 7.3]. Reproduce these comparisons rather than presenting them as new. Then quantify which aspects of the profile depend on the added origin constraint.

Further questions include ensemble nonuniqueness beyond the chosen MaxEnt selection, imperfect synchronization, fork-position uncertainty and normalization assumptions. The supplement explicitly assumes time-independent Hi-C biases [S, sec. 2.1]. A sensitivity analysis asks what changes under plausible deviations; it does not assert that these biases actually vary in the data.

Reweighting a finite configuration library can bound observables within that library. It is not a global certificate over every possible chromosome ensemble. Similarly, mixture analysis should operate on contact counts and copy-number weights when testing the full inference pipeline; averaging inferred strains afterward answers a different question.

## F. Local mechanics and global segregation

Harju already reports that adding extension behind the forks can reduce separation of newly replicated regions [H, Fig. 5 and text]. The question for this branch is whether a kinetic/mechanical model predicts that effect, when it occurs, and whether it changes a measurable segregation time or contact statistic.

This is a possible stronger physical story than fitting local amplitudes alone. Keep density-mediated global compression separate: the supplement derives a density dependence in its mechanistic simulations [S, sec. 7.4]. It is not an unexplored explanation to claim as ours, but it is an important background against which to define a local perturbation.

## G--H. Further branches remain open

For genomic heterogeneity, match time since local replication, window size, baseline and available time points before associating residuals with transcription or domain boundaries. Correlation alone is not a causal mechanism.

For dynamical inference, snapshot distributions do not supply measured transition probabilities. Make the chosen reference dynamics and additional constraints explicit. A maximum-caliber or stochastic-transport prototype can be useful without claiming unique reconstruction of biological trajectories.

## Evidence and presentation selection

Maintain an evidence ledger for each candidate: source observation; new hypothesis; exact calculation; numerical implementation check; inferred-data comparison; independent prediction. Code passing tests is not experimental validation. Parameters inferred from Harju's MaxEnt output are fitted to inferred structural statistics, not directly to single-cell trajectories.

Choose the talk after comparing completed results. The strongest candidate should:

1. answer a clear physical question beyond reproducing a published result;
2. survive the relevant analytical, numerical and observational controls;
3. distinguish alternatives or predict a condition not used for calibration;
4. make its assumptions and limitations understandable within the available time.

A robust negative result can outrank a visually attractive fit. Report unsuccessful cases and parameter ranges; do not select only favourable parameter examples. Scientific novelty needs a dedicated literature check before claiming publication-level novelty.

Possible talk stories are deliberately conditional: feedback controls the localization; a moving fork distinguishes two response scales; occupancy does not determine geometric sign; or an apparent molecular clock is not identifiable. The coupled pilot is currently an implementation starting point, not the declared winner.

## Paper versus talk

The project can retain all useful branches and reproducibility materials. A coherent short paper should connect the strongest supported branches, not catalogue every attempted simulation. Additional derivations, negative controls and less mature explorations can remain in supplementary material or project notes.

For the eight-minute talk, keep approximately one minute for the source paper, then one question, one minimal model or inference argument, two central results, one discriminating prediction, and the main limitation. The existing storyboard is a provisional coupled-model option, not a final selection. Full derivations and other branches belong in backup slides.

## Data dependencies

The processed MaxEnt HDF5 is the first useful input for quantitative structural comparisons. The existing inspector and acquisition notes remain applicable. The Hi-C-only and origin-only outputs support constraint comparisons. Raw contact maps, configuration samples or microscopy data are needed only for the branches that actually require them; processed means alone do not determine experimental uncertainty.

Analytical identifiability, controlled speed-scaling calculations, conservation tests and small-segment mechanics can proceed without that file. Do not make the entire project wait for one data input.

## Source basis

[H] Harju et al., *Learning the dynamic organization of a replicating bacterial chromosome from time-course Hi-C data*, supplied main PDF dated 8 April 2025, DOI 10.1101/2025.04.03.647011. Relevant locations: Fig. 4; Results on replication-induced deformation and relaxation; Fig. 5; Discussion on NAP--supercoiling coupling; Methods on imposed local spring changes.

[S] Supplied supplementary information to [H], especially secs. 2.1, 7.1--7.4, Fig. S12 and Table S2. This planning update does not reconcile later preprint versions.

Experimental follow-up references include Arias-Cartin et al. (2017), DOI 10.15252/embj.201695513, and Guo et al. (2018), DOI 10.1016/j.cell.2018.08.029, both cited by [H]. The inherited bibliography and broader literature leads remain available; their mere inclusion is not a new verification of their parameter values or of novelty.
