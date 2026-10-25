# Reproduce the source result, then test a concrete mechanical mechanism

25 October 2026. Source-paper numerical reproduction plus a new finite-vector-chain calculation. These are not full MaxEnt/MD reruns or an identified biological mechanism.

## What is new, and what was recovered

An earlier user-project notebook, `Harju_Explorations.ipynb` dated 10 October, already contained exported model means and a Table S2 reproduction. It was recovered from the user's Library in this round. Earlier statements that no usable structural profiles were accessible were therefore too broad: the original HDF5 remained unavailable, but derived exports had survived. This round extracts, independently checks and re-executes those exports, and versions a small self-contained reproduction beside a NEW 3D bridge-release model.

The source basis remains the supplied 8 April 2025 main paper and supplied SI, not a reconciled later main-paper version. Source Table S2 was independently extracted from the supplied SI physical page 32 and compared with all 58 notebook entries. Its PDF SHA256 is `3681be785a0d61b82d7dc84026e45a80d0a304ac6abb7439d3a8532d38e5f685`. The notebook SHA256 is `c08c2c35035d9f5427d041d3c07ea01bf37dadfe4c6d6fa2a18dd0fe8bf5083c`.

The original HDF5 hash recorded by that notebook is provenance, NOT a hash independently rechecked in this round. The raw HDF5 and configurations were not acquired. The 405-locus means are retained in the downloadable audit package; the GitHub module includes compact window-level exports required for its self-contained reproduction. These values are model-inferred ensemble means, not independent biological replicates.

## 1. Actual source-result reproduction

Harju's Eq. (3)-(4) defines `d_n(i)=|r_(i+n)-r_(i-n)|` and the relative change in its ensemble mean. The usual endpoints are 40 kb apart. This local span is separate from the interval over which centre loci are averaged.

The author analysis was read at `PLSysGitHub/4D_MaxEnt_analysis@65451b795a580943b25b64ca4b839de5ad0ebd6e`, particularly `analyze_MaxEnt_local_extension.jl` and `src/Plots.jl`, lines 850-1120. The estimator was independently read at `SciML/CurveFit.jl@v0.6.1/src/expsumfit.jl`. The old `pjabardo` repository URL has moved. No current CurveFit algorithm was substituted for the pinned version.

Results:

* All **58** Table S2 estimates reproduced; largest absolute discrepancy **1.72e-12 min**.
* **46** fits have four observations and **12** have five, under the author selection.
* All three negative reported times are retained. Their fitted amplitudes are negative: a positive exponent does not imply that the resulting fitted curve rises.
* For 100-kb inclusive ahead windows, averaging both forks over 30, 45, 60 and 75 min gives **-5.3844%**, consistent with the source's approximately 5% compression. At 10 min the two means are positive; it is not included in this aggregate. This is a window mean, not a fitted front decay length.

| Time (min) | Fork 1 relative mean distance | Fork 2 |
|---|---:|---:|
| 10 | +2.498% | +1.745% |
| 30 | -3.922% | -4.251% |
| 45 | -6.431% | -7.444% |
| 60 | -5.125% | -5.454% |
| 75 | -5.224% | -5.224% |

The t=75 ahead windows overlap because the forks are near completion; these are not independent observations.

### The clock is estimator-dependent

The pinned integral estimator first fits `y=lambda I_trap(y)+b+ct`, then fits the amplitude and offset at fixed lambda. It is not direct nonlinear least squares on exponential residuals. For equally spaced, noiseless `y=c+A exp(-t/tau)`, nonzero A, its exact returned time is

\[
\widehat\tau=\frac{h}{2}\coth\left(\frac{h}{2\tau}\right).
\]

This follows by writing the cumulative trapezoidal sum as a constant, a term linear in t, and a term proportional to `exp(-t/tau)`. The coefficient of that exponential is `-h(1+q)/[2(1-q)]`, with `q=exp(-h/tau)`. Consequently, at h=15 min the ideal estimator approaches 7.5 min as the true recovery becomes arbitrarily fast. This identity does not prove that the real inferred response is an artefact. It motivates calibration and independent kinetic measurements.

A declared alternative positive-decay fit with free offset, nonnegative amplitude, and explicit fast and slow boundary models gives **33 finite, 22 fast-boundary and 3 slow-boundary optima** on the original selection. Requiring entire averaging windows behind stored mean forks gives **19 finite, 30 fast-boundary and 9 insufficient-point cases**. The selection and constraints differ; this is sensitivity, not a biological confidence interval or proof that any one fit is true. Windows overlap and inference uncertainty is unavailable.

## 2. New experiment: release one bridge in a finite 3D polymer

The motivating hypothesis is generic bridge eviction, not an assertion that GapR is an established in-vivo bridge. The literature distinguishes bending, stiffening, wrapping and bridging actions. Guo's mixed-probe EMSA found no bridging under its conditions; other assays discussed in the literature report it. The model below keeps this molecular attribution open.

Use a finite ideal Gaussian chain with N=80 bonds and endpoints fixed at `(0,0,-L/2)` and `(0,0,L/2)`. In reduced units kBT=1:

\[
\mathcal H=\frac{k}{2}\sum_{i=0}^{N-1}|\mathbf r_{i+1}-\mathbf r_i|^2
+\frac{g}{2}|\mathbf r_q-\mathbf r_p|^2
+\frac{\alpha}{2}\sum_{i=1}^{N-1}(x_i^2+y_i^2).
\]

The removable bridge joins p=28 and q=44. The optional alpha potential is transverse harmonic confinement, NOT a hard cylinder. The chain has no excluded volume, torsional topology, replication branching or strand duplication. Fixed endpoints supply reaction forces; no uniform axial spring-to-ground is inserted. Beads are effective network coordinates; no biological spatial or time calibration is claimed.

Primary illustrative parameters: k=3, g=0.03, L=20, alpha=0. These were explored as model controls, not fitted to Harju's amplitudes. A 30-case declared grid spans L=0,5,10,20,40 and g=0.005,0.01,0.02,0.03,0.05,0.1. The 10% example is not an independently predicted chromosome amplitude.

For each coordinate, the exact mean and covariance are `mu=H^{-1}f`, `C=H^{-1}`. For each segment we compute the actual **mean Euclidean distance**, not its projection or RMS. Independent Gaussian components allow the convergent one-dimensional formula

\[
\mathbb E|\mathbf R|=\frac1{2\sqrt\pi}\int_0^\infty\left[1-
\frac{\exp(-\sum_a t\mu_a^2/(1+2t\sigma_a^2))}
{\sqrt{\prod_a(1+2t\sigma_a^2)}}\right]t^{-3/2}\,dt.
\]

The implementation compactifies the integral, checks quadrature refinement, compares an exact isotropic formula, and verifies a marginal mean using 200,000 independently sampled vectors (0.57 sampling SEM discrepancy). Those draws are a check on the marginal calculation, not an MD trajectory.

### The result and its failed prediction

At the 16-bond endpoint span, complete removal of the illustrative bridge gives:

* **+10.0068%** in the segment spanned by the bridge;
* **-1.5507%** in a disjoint neighbouring segment;
* **+0.3565%**, rather than compression, in the neighbouring segment when the polar separation is zero.

The opposite signs survive the tested soft transverse confinement alpha=0.05. They do not occur in the zero-mean one-anchor control. For the primary unconfined chain, the neighbouring sign changes at L approximately **6.205** reduced units.

Mechanism: the intact shortcut carries part of the load and keeps its own span short. Removal expands that span and redistributes extension through the endpoint constraint. It also increases fluctuations. Mean shortening outside the released interval wins over that variance increase only when there is sufficient prestretch.

**The simple model fails to localise the compression.** For equal-size intervals wholly outside the bridge, the unconfined homogeneous chain gives the same response on both flanks, not a narrow ahead-of-fork decay. Thus it supplies a physically balanced, 3D counterexample to identifying a mechanism from signs alone, but it is not a complete explanation of Harju's spatial pattern.

### An independent analytical solution

Let the removed link span ell=q-p, and a measured interval have m bonds and overlap o with the bridge interval. The unbridged fixed-endpoint Gaussian chain gives

\[
a=\frac{\ell(1-\ell/N)}k,\quad
u=\frac{-o+m\ell/N}{k},\quad
v_0=\frac{m(1-m/N)}k,\quad \mu_0=\frac{mL}{N}.
\]

With the bridge present,

\[
\mu_g=\mu_0+\frac{gu\ell L/N}{1+ga},\qquad
v_g=v_0-\frac{gu^2}{1+ga}.
\]

Here v is the variance per component and the mean is axial. These formulas reproduce the full matrix calculation without a Hessian inversion. They explain the broad response: when o=0, the result depends on interval length but not position.

## 3. A restricted competing force model

Keep the bridge and its stiffness, but apply an equal-and-opposite force pair to its endpoints. Choose ONE amplitude to match the bridge-removal mean distance at the 16-bond span. The fitted reduced amplitude is approximately 0.158806.

| Endpoint span (bonds) | Bridge-removal change | Matched-force change |
|---|---:|---:|
| 8 | +6.135% | +5.989% |
| 16 (matched) | +10.007% | +10.007% |
| 24 | +6.089% | +6.843% |
| 32 | +4.025% | +4.802% |

This is a synthetic held-out-scale test, not a biological fit. The other-scale differences are below one percentage point and may be hard to distinguish given real inference uncertainty. A stronger difference in this model is the centred vector covariance trace: **+12.8%** at the matched scale after bridge removal, versus unchanged covariance for the deterministic-force control at fixed stiffness and noise. Scalar distance variance is a different observable.

For bridge incidence vector b, removal changes covariance by

\[
C_{\rm release}-C_{\rm bound}
=\frac{g(C_{\rm bound}b)(C_{\rm bound}b)^T}
{1-gb^TC_{\rm bound}b}\succeq0.
\]

It is positive semidefinite whenever the released network remains stable. A fixed force shifts the mean without altering this covariance. This does not contradict our earlier force/preferred-strain equivalence: preferred rest shifts at FIXED stiffness are not bridge deletion, which changes the Hessian. Active stochastic forces, unknown noise, or nonlinear mechanics can defeat this particular discriminator.

## 4. Dynamics without integration error

After release, we propagate exact Ornstein-Uhlenbeck moments for the fixed new Hessian:

\[
\mu(t)=\mu_\infty+e^{-Ht}(\mu(0)-\mu_\infty),\quad
C(t)=H^{-1}+e^{-Ht}[C(0)-H^{-1}]e^{-Ht}.
\]

The bridge is restored after three slow-mode times, followed by the corresponding exact propagation back towards the original state. This demonstrates reversible relaxation and covariance changes. No matching of this dimensionless time to a 10-minute biological rate is performed, and no stochastic binding law is claimed simulated.

## 5. What is now best for the eight-minute talk?

Use three linked steps: **reproduce a real inference; test a specified molecular action; show a prediction that can distinguish restricted models**. The current strongest story is not that the bridge model is the identified mechanism. It is that we can derive deformation from an explicit interaction instead of prescribing the desired extension, test it on the correct kind of 3D observable, and identify exactly why the minimal model still fails.

Suggested allocations: title 15 s, Harju 45 s, source reproduction 75 s, bridge-release mechanism 105 s, boundary/localisation test 90 s, matched-mean/covariance comparison 90 s, conclusion 60 s. Total 480 s. Keep estimator calibration, detailed kinetics, and older force/rest-strain equivalence in backup.

Raphael's proposed replication-eviction and supercoiling work remains relevant. The inherited-cycle RE model should provide the occupancy baseline; it is not overwritten. The bridge calculation supplies one explicit candidate mechanical action, not the universal action of a NAP. The topology model should next be asked to fix a measured discrepancy, such as localisation or a joint occupancy/topology observable, rather than merely improve an adjustable geometric fit.

A fair next extension must preserve the same observable and restrict extra parameters. Finite topology, excluded volume, multiple bridges and replication branching are absent here. Adding all of them at once would obscure which ingredient supplies localisation. The full original HDF5 and sampled configurations are still useful for checking scale mapping and orientation; obtaining them is not claimed completed.

## References and reading basis

1. Harju et al., supplied main text, DOI 10.1101/2025.04.03.647011, Eq.3-4 and Fig.4; SI sections 7.1-7.4 and Table S2. These are source-paper results, not new experiments.
2. Author analysis: https://github.com/PLSysGitHub/4D_MaxEnt_analysis/tree/65451b795a580943b25b64ca4b839de5ad0ebd6e .
3. Pinned estimator: https://github.com/SciML/CurveFit.jl/blob/v0.6.1/src/expsumfit.jl .
4. Arias-Cartin et al., EMBO J. (2017), DOI 10.15252/embj.201695513, Fig.8 and Model simulations: eviction, synthesis, uniform rebinding and inherited distributions. Biological motivation, not mechanical calibration.
5. Guo et al., Cell (2018), DOI 10.1016/j.cell.2018.08.029, Fig.5C and Fig.7: bridging assay limitation and topoisomerase effects. These conditions must not be merged with different in-vitro assays.
6. Wei et al., NAR (2026), DOI 10.1093/nar/gkag729, Fig.3 and Table S1: stiffness/contour changes constrain a separate constitutive hypothesis, not the bridge coefficient here.

The Gaussian-chain and rank-one identities are standard tools applied as explicit controls; no priority or broad novelty claim is made. The meaningful contribution is the source reproduction and falsifiable model comparison.
