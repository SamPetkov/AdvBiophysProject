# Methods, supplements and identifiability: deeper fork-wake review

25 October 2026. This is an additional source-level review, not a biological fit. It supplements, rather than replaces, the earlier 23-work ledger. The companion [access ledger](../literature/deep_reading_20261025/READING_AND_ACCESS.md) distinguishes retrieved main text, inline appendices, captions, inaccessible attachments and abstract-only screening. No full publisher article is redistributed.

## Research decision

Retain the mechanical alternative and the conservative NAP model, but compare physically specified hypotheses on the same observation model. Do not keep expanding an unconstrained model until it reproduces the desired signs. The useful question is: **which additional observable or intervention separates specified mechanical forcing, preferred-strain changes and changes to stiffness/interactions?** Geometry alone does not universally separate those categories, as the calculation below demonstrates.

## What deeper source reading changes

### 1. A geometric recovery time is not a binding rate

Wei et al. [D05], Methods and Figs. 3, 6, separate nicked-DNA force-extension measurements from torsionally constrained and washout assays. Nicking suppresses accumulated torsion in the stiffness experiment. Slow removal in protein-free buffer and faster exchange in the presence of competing DNA are not the same experiment as refilling newly replicated DNA in vivo. The reported Hill fits also vary with assay and sequence. Do not set our in-vivo association and dissociation rates by identifying a fitted Hill concentration with a two-state kinetic equilibrium constant.

A particularly important statistical detail is that Fig. 7b reports P=0.13 for its four-experiment binding-comparison panel. That individual panel should not be described as a conventionally significant estimate of our affinity coefficient. This does not negate the separate structural, genomic or earlier biochemical evidence for topology-sensitive binding. The separate supplementary Table S1 and supplementary figures were NOT retrieved in this pass, so the numerical fit inputs remain to be checked.

**Model action:** maintain a parameter table with protein/species, assay, DNA topology, force, buffer, concentration, fitted quantity and uncertainty. Keep residence, exchange, occupancy recovery and geometric relaxation times separate. Our 10% contour shortening remains hypothetical, not a measured GapR estimate.

### 2. Twist transport, writhe conversion and plectoneme motion are distinct

Fosado et al. [D01], including inline Supporting Information sections 1-3 and 9-13, explicitly distinguish twist diffusion from slower, multistage relaxation of writhe. Their local writhe also depends on a sliding-window closure convention. The model uses Brownian units; conversion to seconds needs physical friction assumptions. Wan and Yu [D02] instead exploit fast within-phase torque equilibration and slower stretched/plectonemic boundary motion, in a tension-controlled setup. Their separately referenced Text S1-S8 was not obtained.

Harju's Methods use plectoneme-motion estimates from a tensioned single-DNA assay as an order-of-magnitude localisation argument [H p. 11]. Those estimates do not automatically calibrate twist diffusivity or the response of a protein-bound confined chromosome.

**Model action:** either keep the existing scalar field explicitly phenomenological, or declare which state it represents and what was eliminated. A two-field twist/geometry model is justified only if a specific failed prediction requires it. Do not add fields just to increase fitting freedom. Source injection should account for polymerase rotation and boundary leakage, rather than taking genomic speed alone as a torque measurement.

### 3. Free boundaries do not automatically imply instantaneous torsional relaxation

Moretti et al. [D03], sections 2-4, study torque-driven DNA with a free opposite end. Their straight-chain limit has a rotation-rate/chain-length relation and a spatial twist gradient; flexible 3D simulations admit plectonemes above a driving threshold. This is a driven single-chain preprint, not a bacterial replication calibration.

**Model action:** test boundary conditions dynamically. Neither permanent confinement of torsion nor instantaneous loss at a free end should be asserted without a rate/geometry argument. Our fork-passage load clearing is a declared simplifying event rule, not conservation of linking number.

### 4. Contact domains are not automatically topological barriers or mechanical anchors

Bignaud et al. [D04], Methods and Extended Data 1-6, combine high-resolution contacts, engineered transcription, topology perturbations and imaging. Domain calls change with binning/detection procedure. Their controls explicitly consider whether protein occupancy and local assay visibility explain the contact signal. Topoisomerase/drug perturbations also change the transcriptional source, making them more than selective adjustments to one removal rate.

**Model action:** do not equate a 10-kb topological domain, a Hi-C interaction domain and an elastic anchoring interval. In a perturbation comparison, measure the fork/transcription state and global reference alongside the nominal target. Treat variable contact-capture bias as a sensitivity analysis, not as an established artefact in Harju.

### 5. A reaction-diffusion displacement equation is a null approximation, not generic polymer tension dynamics

Hallatschek, Frey and Kroy [D06-D08] derive tension dynamics with inextensibility, anisotropic drag and a controlled weak-bending/multiple-scale approximation. Part I's Appendix A treats force balance and boundary terms explicitly; its coarse-grained equations retain memory. Their pulling/release regimes are not a licence to transplant particular exponents into a confined bacterial chromosome.

**Model action:** justify the scale on which our harmonic/local-drag model is intended to hold. Compare transient predictions with stationary tails before treating one exponential as a universal relaxation law. A local restoring term requires a stated environment or constraint, not merely the existence of internal DNA elasticity.

## Harju supplement: concrete obligations for our comparison

The supplied source basis is still the 8 April 2025 main PDF and 34-page SI. The original v2 URL was retried without retrieving a readable version, so later-version reconciliation is not claimed.

- **SI section 2.1 (pp. 3-4):** later Hi-C maps use the baseline bias profile; time-independent capture/mapping biases are an assumption. This is a documented model assumption, not evidence that bias actually changed.
- **Fig. S2 (p. 16):** fork-position estimation uses Gaussian smoothing with standard deviation 350 kb, then fits the 30/45/60-minute inferred positions. The smoothing bandwidth is NOT a 350-kb position error. It nevertheless motivates testing smoothing choices and reporting fork-registration uncertainty before fine-scale zero-crossing inference.
- **Section 7.1 and Fig. S12 (pp. 11,26):** the fits include a constant offset, use at least four post-replication observations in the stated procedure, and exclude growing fitted exponentials from some decay averages. Thus a no-offset exponential and an unconditional average of fitted times would not reproduce the source analysis.
- **Section 7.4, Eq. S13 and Figs. S11/S15 (pp. 12-14):** the authors already identify global density-mediated compression and loop-distribution changes in their mechanistic simulations. We must separate that background from a local fork-locked signal, rather than rediscover global compaction as a novel explanation.
- **Fig. S10 vs Fig. S12:** endpoint halfwidth and subsequent averaging-region width are different operations. Preserve both in any reanalysis.
- **Section 5.1 (pp. 7-8):** validation conditions on resolvable projected foci; this does not directly validate every local 3D segment vector distribution.

SI pp. 11,13,16,26 were rendered locally; Figs. S2 and S12 were visually inspected. The complete supplied SI text was available, but no claim of a line-by-line verification of every protocol or equation is made.

## New analytical control: forces and preferred strains can be exactly equivalent

This section is our derivation, not a result attributed to any of the cited papers and not a novelty claim.

For fixed stiffness K and anchoring k_a,

    zeta * u_t = d_s[K(u_s-epsilon_0)] - k_a*u + f + eta.

The deterministic drive is f - d_s(K*epsilon_0). Therefore a prescribed preferred-strain field and a suitable applied-force field can produce identical displacement dynamics under identical boundary conditions, mobility, noise and initial state. If epsilon_0 reaches a boundary, its boundary traction must also be matched. This equivalence does not cover arbitrary state-dependent sources, stiffness changes, altered noise or a changing replication graph.

### Finite-network statement and proof

Let q be displacement coordinates; B the link-incidence matrix; W a positive diagonal matrix of link stiffnesses; P an anchoring matrix; a prescribed preferred link shifts; and f external force. Assume H=B^T W B+P is positive definite. The energy is

    E(q)=1/2 (Bq-a)^T W(Bq-a) + 1/2 q^T P q - f^T q
        =1/2 q^T H q - q^T(B^T W a+f) + 1/2 a^T W a.

Compare (a, f=0) with (a=0, f=B^T W a). Their energies differ only by a q-independent constant. They have exactly the same normalised equilibrium distribution, including every nonlinear distance statistic. For a chain, B*1=0, so the equivalent source has zero net force: this is not an artefact of silently applying an unbalanced monopole.

With thermal noise and fixed temperature,

    mean(q)=H^{-1}(B^T W a+f),   Cov(q)=kBT H^{-1}.

The equivalence extends to prescribed time-dependent a(t) when f(t)=B^T W a(t): the stochastic differential equations have the same drift and noise. More time points, or displacement correlations alone, cannot separate those exactly equivalent source descriptions.

Changing W generally changes H and thus the covariance/relaxation spectrum. A force can be chosen to preserve the mean under the new H, but it cannot also preserve the thermal covariance unless the relevant stiffness operator is unchanged. This is a CONDITIONAL discriminator. In living cells, active noise, state-dependent forces, confinement nonlinearities and a changing graph can defeat the simple covariance interpretation.

### Executed check

See `analysis/linear_source_equivalence/`. Nine tests passed locally, including finite-difference energy gradients, force balance, identical driven paths with shared noise, lag-covariance equality and a stiffness-change control. A 12-node dimensionless example gives zero mean/covariance differences for equivalent sources. A local 1.8-fold stiffness change preserves the mean when the force is adjusted but changes the covariance by 6.8706% in relative Frobenius norm. This percentage is an illustrative algebraic example, NOT a bacterial prediction.

## What to do next without overbuilding

1. Reproduce the source observable, preprocessing and branch conventions from processed outputs. Preserve offset fits, separate endpoint width from averaging width, and test baseline/fork registration. Configuration samples are needed for orientation and covariance diagnostics.
2. Compare *restricted physical source families*, not unrestricted force versus unrestricted preferred strain. For example, a force with a specified reaction location versus a finite-pool kinetic law with independently constrained rates. Use the same graph, baseline material parameters and readout.
3. Add a change in stiffness/bridging only with an experimentally motivated sign and scale. Use covariance or response changes as candidate additional observables under explicitly tested noise assumptions.
4. Apply the multiscale crossing prediction only in its declared aligned, same-sign-tail regime. Use it as a falsifiable benchmark, not a universal molecular identifier.

The refined programme is still the same mechanistic comparison. The new result narrows what can count as discrimination; it does not justify another unconstrained model or replacing the primary paper's claims with our toy calculations.

## What remains missing

No Harju structural HDF5, sampled configuration ensemble, new biological data fit or whole-chromosome MD was obtained in this pass. No claim is made that all external supplements have been read. The most useful uploads are listed in the access ledger, especially the Arias-Cartin main/Appendix/Expanded View package and Wei's supplementary figures plus numerical Table S1. Full texts are more useful than screenshots or abstracts. These missing files should resolve targeted parameter/assay questions; they are not a reason to postpone the mathematical and preprocessing checks above.
