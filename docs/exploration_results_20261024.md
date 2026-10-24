# Scientific exploration results — 24 October 2026

This note advances several research branches without preselecting the presentation winner. It is not a biological fit or novelty certification. The existing coupled-front source and earlier results are unchanged.

## Evidence and reproducibility

Read basis: supplied Harju main PDF posted 8 April 2025 and supplementary information. Fig. 4 and SI Fig. S12 were inspected in local PDF renderings. Later-version reconciliation is not claimed.

The live model was read at project commit `be2e4fe667f32b01f61aa70f5206b02e06018994`; the executed archive copy was verified against Git blob `864cab210248bb6fc2f7a66ddfbb2d02fc9ccb8b`.

New work: 18 equal-replication-fraction speed/control runs (two models, three speeds, three resolutions), 11 zero-force discrete worm-like-chain ensembles with 15,000 paired samples each, and analytical feedback/identifiability checks. The authors' processed HDF5 could not be downloaded in this environment, so no empirical refit is claimed. No new whole-chromosome MD was performed.

[Complete code, CSV/JSON results, figures, detailed derivations and draft reply on Drive](https://drive.google.com/file/d/1emSafxVjiFc7MAr36dRJMsWWQzH4efLx/view?usp=drivesdk)

The archive contains `EXPLORATION_MEMO.md`, a SHA256 inventory, environment versions, and the unchanged model. To reproduce from its root:

```sh
python -m pip install -r requirements.txt
python analysis/direction_exploration/explore.py checks
python analysis/direction_exploration/explore.py speed
python analysis/direction_exploration/explore.py mechanics
```

## Paper: short assessment

Harju infers separate maximum-entropy ensembles at six replication stages, using Hi-C, origin separation and confinement information. Cis/trans ambiguity is handled explicitly. Independent microscopy at other loci supports spatial statistics. Origin pulling plus loop extrusion reproduces important global organization but not the tested local fork wake. NAP eviction/recovery and supercoiling are consistent mechanisms, not uniquely established causes. The final mechanistic implementation changes coarse-grained springs phenomenologically.

Strengths: distributional inference rather than one reconstructed structure; replication/cis/trans accounting; independent-locus validation and detection-resolution correction; informative ablations; reusable code/data.

Limits: snapshot ensembles are not trajectories; uniqueness depends on the reference measure and allowed configurations; the local molecular mechanism is not uniquely identified; geometry is inferred rather than directly validated at every genomic window; sparse exponential fits vary and growing fits are explicitly excluded in SI; normalization assumes time-invariant assay biases. Failure of one model or finite parameter scan does not reject every NAP explanation.

The local statistic uses endpoints i-n and i+n: n=20 kb corresponds to a 40-kb segment. Subsequent spatial averaging is another scale. Occupancy, mean distance, RMS distance, nucleoid volume and radius of gyration must not be conflated.

## 1. Moving-fork scaling: a concrete physics-led candidate

For a local exponential recovery time tau behind a constant-speed fork, the recovery length is v*tau. Harju already uses this relation; it is not our novelty claim.

For a distinct ahead-load model away from a narrow source,

    D*s'' + v*s' - k*s = 0,
    ell_ahead = 2D / (v + sqrt(v^2 + 4Dk)).

At fixed D,k, increasing speed shortens the ahead load while lengthening the recovery wake. Limits: sqrt(D/k) at low speed and D/v at high speed. This scalar transport result is not specific proof of supercoiling.

### Executed coupled-model test

Comparisons were made at half of one arm replicated, NOT at the same elapsed time. Injection was proportional to speed; initial protein budgets and other parameters were matched. The final times were approximately 77.88, 38.94 and 19.47 min. Finest resolution: 1600 compartments, dt=0.0125 min.

| Fork speed (kb/min) | Coupled ahead-load decay length (kb) | Ahead/background occupancy contrast (percentage points of initial occupancy) | Analytical recovery length for tau=10 min (kb) |
|---:|---:|---:|---:|
| 13 | 65.11 | 10.01 | 130 |
| 26 | 49.80 | 7.08 | 260 |
| 52 | 32.59 | 2.99 | 520 |

Decay lengths were fitted to log(load) over 20–160 kb ahead. The last column is an analytical reference, NOT a measured geometric wake width. Constant-removal numerical lengths were 62.83, 49.18 and 32.64 kb, versus 62.81, 49.10 and 32.40 kb analytically: under 0.8% discrepancy at the finest resolution, decreasing on refinement. The last two refinements change coupled occupancy contrasts by approximately 0.01, 0.04 and 0.07 percentage points.

The trend survives this illustrative feedback model. Faster injection does not ensure stronger localization because exposure time changes too. The extension proxy has opposite signs only in the fastest of these three illustrative closed-pool cases. Those signs are not robust evidence for the biological mechanism. Physiological perturbations may change multiple parameters together.

Next informative test: align profiles by replication age, then compare speed/length predictions under a held-out condition. This can proceed analytically before HDF5 retrieval, but empirical evaluation requires actual profiles and replication timing.

## 2. Occupancy-to-geometry mechanics: a sign test, not an arbitrary gain

Wei et al. (2026) report GapR-induced stiffening, slight contour shortening, and increased tether extension in their single-DNA assay. This is later evidence, not a claim that the April 2025 authors had it available, and not a chromosome-scale calibration.

For an unconfined zero-force WLC with contour L and persistence p,

    <R^2> = 2pL - 2p^2*(1-exp(-L/p)).

If binding changes L to qL and p to rp, the rodlike mean-distance ratio tends to q and the long-chain Gaussian ratio tends to sqrt(q*r). Thus q<1 but q*r>1 permits opposite signs at different scales.

### Executed calculation of mean distance

The calculation samples the discrete WLC exactly with tangent transition density proportional to exp((p/a)*t_i dot t_(i+1)). It computes mean |R|, not only RMS distance. Common random numbers reduce ratio uncertainty. The exact discrete second moment checks the sampler; all observed deviations were within 2.6 Monte Carlo standard errors. Selected lengths were tested at two discretizations.

Illustrative values: q=0.95 (chosen, not fitted), r=1.75, bare p=40 nm. The approximate mean-distance changes are -1.48% at L=20 nm, +1.94% at L=40 nm, and +8.00% at L=80 nm. Each ensemble uses 15,000 paired chains. The ideal long-chain limit is +28.94%.

This establishes a mechanical sign ambiguity in the segment model, not a chromosomal prediction. Confinement, bridges, supercoiling and forces are absent. A productive small polymer simulation should determine whether binding-induced bridges, stiffness or contour changes give the correct sign at matched genomic scale and confinement. Simply assigning every bound NAP a compaction force would assume the desired answer.

## 3. Signed supercoiling: a missing distinction in the current effective-load model

The pilot's nonnegative load is not a signed superhelical density. Adding positive linking number to an initially negatively supercoiled domain can first relax that domain instead of increasing the magnitude of supercoiling.

In a deliberately symmetric toy law where size decreases with |sigma|, begin at sigma=-a and add q>=0. The geometric response is proportional to a-|-a+q|. It first extends and only becomes more compact than its initial state after q>2a. Buckling thresholds, melting, tension and asymmetric positive/negative branches change this toy threshold. It is not a universal live-cell criterion.

Scientific question: under what baseline and mechanical regime does fork-generated positive linking produce actual compaction? Do not answer it by defining the geometric response to be minus a nonnegative load. This branch needs signed topology or a justified constitutive response before quantitative conclusions.

## 4. Negative feedback: useful exact limits

For fixed total protein N, sites M and volume V,

    gdot = kon*(N-Mg)/V * exp(gamma*s)*(1-g) - koff*g
    sdot = j - (k0+kG*g)*s.

For positive basal rates/source and nonnegative gamma,kG, the physical interior has exactly one equilibrium: the occupancy nullcline increases with load, while the load nullcline decreases with occupancy. The local Jacobian has negative trace and positive determinant. Negative divergence excludes periodic orbits in the physical simply connected domain. Damped oscillations are possible; this does not cover spatial fields, replication events, delayed feedback or cooperative modifications.

For a hypothetical compaction C=A*g+B*s, A,B>0,

    dC/dg = A - B*j*kG/(k0+kG*g)^2

along steady states. More binding can reduce total compaction by stimulating load removal. A non-monotone abundance response is possible. With illustrative A=B=j=1,k0=0.2,kG=2, the turning occupancy is 0.6071. These values are not measured.

Best perturbation idea: distinguish changing occupancy from changing topoisomerase recruitment/removal. Do not search for bistability or sustained oscillations in a minimal local model whose equations prohibit them.

## 5. Identifiability and robustness

The two-stage response

    e(t)=A*tb/(tb-tm)*(exp(-t/tb)-exp(-t/tm))

is invariant under (tb,tm,A)->(tm,tb,A*tb/tm). This was rechecked exactly/numerically. More geometric time points alone do not assign the rates; occupancy plus geometry can distinguish them.

A finite-library test can distinguish MaxEnt selection from data identification. For a feasible p0 and contact observables F, project a geometry statistic G off the affine span of F. Its residual h has <h>=0 and <hF>=0. Then p_epsilon=p0*(1+epsilon*h) preserves the contact moments for sufficiently small epsilon, while <G> changes by epsilon*<h^2>. Positive residual variance exposes an unconstrained direction on that library. A four-state toy checked the algebra; no real chromosome-library ambiguity is claimed. Finite-library completeness and measurement tolerances are essential.

## 6. Other branches: decisive next experiments

**Local-to-global segregation:** Harju already reports reduced sister separation after imposed local extension. Separate sister distance, inter-sister contacts, mixing and topological linking. Independently vary rest length, stiffness and excluded-volume radius because their implementation changes these together. This can distinguish force transmission from swelling/steric effects. These new simulations have not been run.

**Genomic heterogeneity:** match replication age and window width before testing transcription orientation or domain boundaries. Zhang et al. (2024) motivate fork-specific effects; an unmatched left/right mean difference is insufficient. No new genomic analysis was performed.

**Dynamical inference:** maximum-caliber or dissipation bounds require a stated dynamical prior and mapping across replication states. Snapshot ensembles do not identify currents uniquely. This remains a longer-range branch.

## Steering recommendation

Investigate the moving-fork scaling and mechanical-sign branches together. They already produce explicit, testable calculations and can sharpen the coupled model. Keep feedback/intervention predictions as the mechanism-led alternative. Keep inference robustness as a serious alternative story, not merely a decorative control. Select the talk only after comparing supported scientific results. One minute introduces Harju; the rest should develop one question and two central results.

## Reply to Raphael — draft, not sent

I agree that we should first understand and reproduce the NAP model, then test torsional coupling. The conservation and binding calculations are reusable, but we need to distinguish occupancy from chromosome extension: the current model does not establish that NAPs explain the deformation qualitatively but fail quantitatively.

Two concrete directions now look useful. Varying fork speed gives different length-scale predictions for recovery behind and load transport ahead, and the trend survives an illustrative coupled-model test. A segment calculation also shows that the same binding-induced stiffness and contour changes can shorten one scale but extend another. The experimental GapR mechanics literature makes that worth checking before imposing a compaction law.

I suggest targeted polymer simulations when they test this mechanical relation or sister separation, rather than beginning with whole-chromosome MD. We can explore several directions and choose the strongest completed scientific result for the talk. The processed extension data are the next shared input for quantitative comparison; source facts, illustrative calculations and fitted predictions should remain separate.

## Sources and access

- Harju et al., DOI 10.1101/2025.04.03.647011, supplied April 8, 2025 main text: Figs. 2–5; local response and modeling sections. Supplement: sections 2, 5–7, Figs. S11–S13, Table S2.
- Wei et al., NAR 54, gkag729 (2026), DOI 10.1093/nar/gkag729. Publisher full text inspected, especially Fig. 3 mechanics and topology/binding discussion. In-vitro assay values are not a chromosome calibration.
- Arias-Cartin et al., EMBO J. 36, 301–318 (2017), DOI 10.15252/embj.201695513. Abstract/synopsis inspected in this round, not full text.
- Guo et al., Cell 175, 583–597.e23 (2018), DOI 10.1016/j.cell.2018.08.029. Identified through Harju and Wei; full text not newly retrieved; no parameter extraction claimed.
- Zhang et al., Nature Communications (2024), DOI 10.1038/s41467-024-47849-6. Publisher article consulted for fork-specific replication/transcription effects.
