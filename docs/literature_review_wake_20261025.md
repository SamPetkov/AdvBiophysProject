# Does a moving mechanical deformation explain the replication-fork wake?

**Literature-informed assessment and mathematical revision — 25 October 2026**

## Verdict

The moving-deformation model is a useful **falsifiable null model**, not yet an established biological alternative to NAP-mediated remodelling. Elastic response, fluctuating chromosome structure and replication-associated mechanical rearrangements have substantial precedent. The particular assumptions needed for our two-sided exponential displacement profile do not all follow from that evidence.

The best question is now:

> **Do the fork-associated changes in mean segment distance require local changes in material properties, or are they consistent with transmitted displacement under a physically specified force balance and a correct 3D observation model?**

This is not “mechanics versus NAPs.” DNA-binding proteins can create the bridges, stiffness and relaxation underlying chromosome mechanics. Compare **force-driven deformation** with **local constitutive changes** on the same mechanical backbone; retain coupled NAP–topology dynamics as a possible generator of those changes.

## Reading scope and provenance

The [reading ledger](../literature/replication_wake_20261025/READING_LEDGER.md) records **23 distinct research works: the supplied Harju preprint plus 22 external papers/preprints**. Twenty-one are published research articles and two are preprints. Relevant main-text results, methods and discussion passages were read; this is not a claim that every paper and supplement received a cover-to-cover audit. Indexed primary full-text passages and publisher HTML/PDF access are distinguished for each entry. Arias-Cartin et al. is recorded separately as an abstract/figure-caption read and **does not count** toward 23. The bibliography is in [BibTeX](../literature/replication_wake_20261025/references.bib); author lists are explicitly abbreviated.

The source-paper basis remains the supplied 8 April 2025 main text and supplement [R01]. Later-version reconciliation is not claimed. The previous project tree was read at `2fbda90d7a50cdb7332d5ebc8ff62ec7903eafc9`. No Harju structural profiles have been fitted here. Third-party full texts are linked, not redistributed.

## 1. What the literature supports, and what it does not

### An elastic chromosome is plausible; uniform anchoring is a different assumption

Wiggins et al. support strong internal coupling and an elastic-filament description, with cellular positioning associated primarily with polar constraints [R04]. Pelletier et al. independently demonstrate a mechanically soft chromosome in micromanipulation experiments [R05]. These support a mechanical null. Neither measures a homogeneous, fork-localised force or an independent spring to ground at every genomic coordinate.

In Caulobacter, the DNA-relay study couples chromosomal fluctuations to origin segregation [R10]. That is useful evidence for a responsive DNA substrate, but an origin-specific interaction must not be moved to a replication fork without an explicit mechanism. An effective local spring can approximate a constrained surrounding network over some regime; it is not thereby established over the full genomic and temporal range of our model.

### Genomic fork progress is not laboratory-space motion of a force source

Caulobacter factory imaging and the more recent replisome/chromosome-organisation study constrain physical fork geometry [R02], [R17]. E. coli measurements also support DNA movement towards spatially restricted replisomes in particular conditions [R18]. A source moving at v kb/min along a material/genomic coordinate is compatible with several spatial arrangements; it does not directly specify the direction of force in the cell.

Proximity and functional coupling must also be separated. Mangiameli et al. examine sustained proximity under particular growth conditions [R19]; Chen et al. find stage-dependent functional dependence between sister replisomes [R20]. These results do not uniquely identify a force-transmission mechanism. They do make an unconstrained pair of independent one-dimensional fork sources an assumption to test.

### The 3D observation is a central part of the mechanism test

Messelink et al. infer locally variable structures despite global chromosome order [R03]. Direct 3D tracking and anisotropic dynamics reinforce the need to retain vector distributions rather than only axial means [R09], [R21]. An elongated distribution can still be symmetric under reversal; anisotropy is not polar orientation.

Harju uses a mean Euclidean endpoint distance at a specified genomic halfwidth n, not the length of a mean vector. For the common n=20 kb choice, the endpoints are 40 kb apart. The separate 50–100 kb ahead-region averaging interval is not a fitted decay length [R01] (main Eqs. 3–4; SI 7.2).

### NAPs can supply the mechanics rather than compete with it

Bridging can generate subdiffusive polymer motion [R08]. GapR has in-vitro bridging evidence [R15], whereas the recent single-DNA mechanics study documents stiffening and context-dependent effects [R16]. These need not conflict: assay, occupancy and mechanical conditions differ. The implication is to compare bridging, contour changes and moduli rather than assuming that every occupied site contributes the same compaction gain.

GapR/topoisomerase experiments directly motivate binding–topology feedback [R13]; topology-sensitive mapping supplies a potentially independent observable [R14]. Neither calibrates our pilot's exponential affinity or in-vivo removal coefficient. Fork-speed changes may co-vary with chromosome organisation, transcription and topology [R17].

### A memoryless homogeneous medium is a baseline, not a measured material law

Active fluctuations, bridging and chromosome architecture can change dynamics [R07], [R08], [R09]. Whole-nucleoid rearrangements add another possible background [R06]. A single friction and restoring time can be used as a controlled approximation, but should be compared with finite-domain and delayed-response variants. A measured fluctuation amplitude cannot automatically be converted to an equilibrium response coefficient.

Transcription can locally remodel chromosome structure [R11]. Topological domains are heterogeneous and are not synonymous with mechanical pinning sites [R12]. In particular, a mean domain length from E. coli is not a fixed, universal Caulobacter compartment size.

### The broad physical idea is not a novelty claim

Replicating connectivity changes entropic segregation forces [R22]. The 2026 Forte–Orlandini–Marenduzzo preprint explicitly combines replication-driven material insertion with NAP clustering and stress release [R23]. Our defensible added target is narrower: a controlled comparison using the same multiscale segment-distance observable and predictions not independently fitted at every scale. No priority certification is claimed.

## 2. The mathematical null retained from the previous exploration

With genomic/material coordinate s, displacement u, and fork speed v, the scalar model is

\[
 u_t=D u_{ss}-\kappa u+J\delta(s-vt).
\]

For D,kappa,v>0, the steady profile in xi=s-vt has two tails:

\[
 U(\xi)=\frac{J}{Q}\begin{cases}e^{\xi/\ell_b},&\xi<0,\\e^{-\xi/\ell_a},&\xi>0,\end{cases}
\quad Q=\sqrt{v^2+4D\kappa},
\]
\[
 \ell_a=\frac{2D}{Q+v},\qquad
 \ell_b=\frac{Q+v}{2\kappa}.
\]

The identities ell_a*ell_b=D/kappa and ell_b-ell_a=v/kappa remain correct. Opposing ahead/rear speed trends can occur in **one field**; they do not identify two separate molecular processes.

For the monotone aligned embedding x(s,t)=cs+U(s-vt), c>0, with no local folding,

\[
 E_n(\xi)=\frac{U(\xi+n)-U(\xi-n)}{2nc}.
\]

This produces extension behind and compression ahead. It is exact for the declared embedding, not an identity for an arbitrary 3D chromosome ensemble.

For compact forcing with nonzero same-sign tail amplitudes A_a,A_b, and endpoints outside opposite sides of the forcing support,

\[
 \xi_0(n)=n\frac{\ell_a-\ell_b}{\ell_a+\ell_b}
 +\frac{\ell_a\ell_b}{\ell_a+\ell_b}\log(A_a/A_b).
\]

Therefore the zero-crossing shift between two halfwidths eliminates the source-dependent intercept. This is a **conditional shape relation**, not a source-independent theorem covering arbitrary force balances or 3D readouts. Local material remodelling that produces the same displacement field can also obey it.

## 3. New restriction: the restoring term specifies a reaction mechanism

A possible mechanical derivation starts with

\[
 H[u]=\frac12\int\{K(u_s-\epsilon_0)^2+k_a u^2\}\,ds-\int f u\,ds,
\]

and overdamped dynamics

\[
 \zeta u_t=\partial_s[K(u_s-\epsilon_0)]-k_a u+f+\eta.
\]

Here epsilon_0 is a preferred local strain; f is force per genomic length; eta is a noise term whose statistics have not been calibrated. Setting epsilon_0=eta=0 gives D=K/zeta and kappa=k_a/zeta. The term k_a u represents a reaction relative to an environment/reference, not internal nearest-neighbour elasticity alone. With s in kb and u in physical length, D has units kb^2/time and J has units displacement*kb/time.

Integrating a decaying steady profile over the whole line yields

\[
 \kappa\int U\,d\xi=\int f/\zeta\,d\xi.
\]

Consequently, with kappa=0 a decaying two-sided stationary solution requires zero net forcing. A subchain can receive a nonzero net force from the rest of the chromosome or cell; that is not forbidden, but its reaction must be specified. Finite-endpoint forces, sister strands, distributed constraints and a force dipole are distinct choices.

The new code includes signed compact sources. In an illustrative equal-and-opposite two-point source, the tail amplitudes have opposite signs, so the earlier straddling zero-crossing formula is inapplicable. This example does **not** show that every force-balanced source lacks a wake; it demonstrates why changing the source class must be tested rather than treated as amplitude tuning.

## 4. New restriction: central symmetry blocks compression by an independent shift

Let R be the unperturbed segment vector. For an additive deterministic axial difference q*e_z, independent of R,

\[
 \Delta\langle|R|\rangle=
 q\langle\widehat R_z\rangle+
 \frac{q^2}{2}\left\langle\frac{1-\widehat R_z^2}{|R|}\right\rangle+O(q^3).
\]

This expansion is valid, for example, for sufficiently small q with |R| bounded away from zero; a general ensemble requires the corresponding integrability/remainder control. The exact convexity statement below does not require that Taylor assumption.

If R and -R have the same distribution and E|R| is finite, g(q)=E|R+q e_z| is convex and even. Thus g(q)>=g(0): **an independent shift cannot decrease the mean distance of a centrally symmetric ensemble**. This includes centrally symmetric anisotropic ensembles.

For a uniformly oriented vector of fixed length r,

\[
 \langle|R+q e_z|\rangle=
 \begin{cases}r+q^2/(3r),&|q|\le r,\\
 |q|+r^2/(3|q|),&|q|>r.\end{cases}
\]

The numerical example with |q|/r=0.1 gives +0.3333% for **either sign** of q. A polar orientation distribution can instead permit a decrease for negative q. The code computes the mean norm directly with independent quadrature; it does not substitute RMS distance or a norm of the mean.

**This is not a no-go theorem for mechanical compression.** For the correlated affine deformation R_z -> (1+epsilon) R_z, an isotropic ensemble has a first-order relative change epsilon/3 and contracts when epsilon<0. We added an explicit test of that counterexample. In general the first-order change is E[Rhat dot Delta u], not a factorised product unless the required independence holds.

The practical question is therefore the actual deformation/readout coupling. Measure local segment polarisation P_n=E[Rhat dot e_z] and displacement–orientation correlations, rather than infer them from global ordering. The one-dimensional source model remains a benchmark, but extending it to 3D is part of the science, not just a plotting step.

## 5. Two additional consistency checks

For a localised displacement in the aligned model, the signed area of the absolute segment-distance change vanishes:

\[
 \int[U(x+n)-U(x-n)]\,dx=0.
\]

A constant baseline also gives zero integrated relative strain. Finite boundaries, growth, spatial baseline variation and 3D averaging can change this statement. It is not a universal rule for biological profiles.

Writing F_n(x)=U(x+n)-U(x-n), one also has

\[
 F_{n+m}(x)=F_n(x+m)+F_m(x-n).
\]

This is a kinematic identity for signed endpoint differences. Euclidean distances in a general folded ensemble do not obey it. Passing a kinematic check would support an approximation; it would not identify which molecular process generated U.

## 6. Model ladder and decision criteria

| Model | Question and controlled comparison | Required physical specification |
|---|---|---|
| M0: aligned pinned scalar null | Does the basic multiscale shape fit at all? | Positive compact forcing, restoring term, no folding, source-straddling scales. |
| M1: finite vector mechanical chain | Does the sign pattern survive a correct 3D readout and explicit reaction forces? | Boundary attachment, sister/fork connectivity, source direction, displacement–orientation correlations and baseline ensemble. |
| M2: local material remodelling | Can changing preferred strain, stiffness or bridges explain what M1 cannot? | Same boundaries and observation operator as M1; do not prescribe the desired geometric profile directly. |
| M3: NAP–topology-driven remodelling | Which molecular kinetics generate the M2 changes? | Conservative protein accounting, signed/topological interpretation, rate provenance and independent occupancy/topology information. |

Shared controls: cell growth/global compaction, strand identity, local replication age, binning and halfwidth, source width, transient versus steady state, uncertainty and reference-window sensitivity. Harju's SI already distinguishes density-mediated global compaction, local wake behaviour and reduced-constraint inference; do not claim those controls as new [R01].

### First useful data test

1. Reproduce the same per-locus mean-distance statistic from the authors' processed HDF5, preserving array axes and strand conventions. No raw sequencing reanalysis is required initially.
2. On sampled configurations, calculate local segment orientation statistics and compare mean norm with norm of mean. Processed scalar means alone cannot supply that distribution.
3. Specify the mechanical reaction before fitting. Test finite endpoints and balanced forcing as alternatives to uniform pinning.
4. Fit one time/scale subset and predict another. The zero-crossing slope test applies only where the physical/source/readout conditions are met; hold out scales rather than fit a separate geometric gain for every curve.
5. Compare M1 and M2 with the same statistical objective and observation model. An M1 failure identifies a failed assumption, not proof that one particular NAP or topoisomerase is causal. An M1 success leaves it unexcluded, not confirmed.

Experimental uncertainty, inference uncertainty and finite Monte Carlo sampling error must remain separate. Resampling configurations quantifies sampling variability within an inferred ensemble, not automatically the uncertainty of Hi-C inference. Do not invent independent biological replicates from overlapping genomic windows.

### Other directions remain open

The feedback and occupancy-conservation branches remain useful. Inference robustness is a substantive parallel question, especially because full and Hi-C-only models have different recovery behaviour [R01] (SI 7.3). Genomic transcription/domain associations require replication-age matching [R11], [R17]. Targeted branched-polymer simulations can test local-to-global segregation [R22]. A maximum-caliber extension remains more assumption-heavy and has not been implemented. The short talk does not limit these research branches.

## 7. What was executed in this revision

- Imported the previously local `wake_null_model` implementation without replacing the existing `mechanism_discrimination` or NAP modules.
- Reran its **13 tests** and added **13 literature-driven tests**: **26 passed locally**.
- Added exact isotropic mean-norm evaluation, polar-orientation quadrature, correlated affine-strain control, signed source amplitudes, source/sink balance, source-conditioned zero crossings, signed-area and multiscale-kinematic tests.
- Reran the scalar null-model table/finite-difference generator; retained parameter choices remain illustrative.
- Recorded results and environment information. No biological profiles, experimental rates or 3D chromosome configurations were fitted. No new full chromosome MD or explicit twist–writhe simulation was run. Hosted CI success is not asserted.

## 8. Presentation consequence

A compact defensible message is:

> “The signs of the fork wake alone do not identify its molecular cause. A simple mechanical null can generate both signs, but its prediction depends on force balance and the 3D observation. We test those assumptions and derive multiscale checks before fitting a molecular model.”

The most promising main result would be a **held-out comparison of mechanically transmitted deformation and material remodelling using the same observable**, not an increasingly elaborate curve fit. Until that comparison exists, the completed contribution is the null model, its restrictive predictions, and the newly established limits on applying it.

## References

All IDs link to primary sources; full titles, systems, access depth and individual evidence notes are in the [reading ledger](../literature/replication_wake_20261025/READING_LEDGER.md).

[R01]: https://doi.org/10.1101/2025.04.03.647011
[R02]: https://pmc.ncbi.nlm.nih.gov/articles/PMC125615/
[R03]: https://www.nature.com/articles/s41467-021-22189-x
[R04]: https://pmc.ncbi.nlm.nih.gov/articles/PMC2841910/
[R05]: https://pmc.ncbi.nlm.nih.gov/articles/PMC3479577/
[R06]: https://pmc.ncbi.nlm.nih.gov/articles/PMC3670778/
[R07]: https://pmc.ncbi.nlm.nih.gov/articles/PMC3358901/
[R08]: https://doi.org/10.1103/PhysRevResearch.5.023034
[R09]: https://www.nature.com/articles/s42003-025-09200-7
[R10]: https://elifesciences.org/articles/02758
[R11]: https://pmc.ncbi.nlm.nih.gov/articles/PMC4946140/
[R12]: https://pmc.ncbi.nlm.nih.gov/articles/PMC478196/
[R13]: https://pmc.ncbi.nlm.nih.gov/articles/PMC6173638/
[R14]: https://elifesciences.org/articles/67236
[R15]: https://journals.asm.org/doi/full/10.1128/mbio.00448-20
[R16]: https://academic.oup.com/nar/article/54/14/gkag729/8743814
[R17]: https://www.nature.com/articles/s41467-024-47849-6
[R18]: https://www.nature.com/articles/s41467-024-50047-z
[R19]: https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1006582
[R20]: https://elifesciences.org/articles/82241
[R21]: https://www.nature.com/articles/s42003-024-07155-9
[R22]: https://www.nature.com/articles/s41467-024-49039-w
[R23]: https://arxiv.org/html/2603.29719v1
