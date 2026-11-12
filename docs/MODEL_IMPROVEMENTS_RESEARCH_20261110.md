# Literature-supported improvements to the GapR–supercoiling model

**Later evidence correction, 12 November:** selected Table S1 bending/contour
and BLI excerpts were already archived in October. The statements below about
absence were too broad; the missing object in the recent retrieval attempts
was the full original supplement/workbook. See the
[reconciliation and new test design](SUPERCOILING_TEST_DIRECTION_20261112.md).
No frozen numerical result below is altered by this correction.

Prepared and primary sources retrieved **10 November 2026**, Europe/Paris.
Remote baseline inspected: `364e2fe5fd6d5b5df01fc88ac12aee5f57ca13b3`.
Local work uses an authenticated partial snapshot of that remote tree;
the temporary local bootstrap commit is not a published project revision.
This is a bounded research/design note, not a report of new simulations,
experimental calibration, or a validated chromosome mechanism. The active
sampling work is specified separately in
[SAMPLING_BRIEF_20261110.md](SAMPLING_BRIEF_20261110.md).

## Decision

The most useful model improvement is a **conditional mechanical response
derived from resolved DNA configurations**, with separate state variables for
protein occupancy, natural twist and actual linking. A fitted local
contraction coefficient cannot establish that response. Before adding it to
the author chromosome model, complete the present topology/sampling gates and
measure an endpoint-displacement distribution under declared boundaries.

Two additions to the existing reading matrix sharpen this decision:

- Skoruppa and Schiessel's systematic DNA coarse-graining provides a method
  for transforming local frames and elastic fluctuations, but its validated
  resolution is far below a kilobase bead [S3]. It is useful for resolving
  local DNA; it does not authorize direct transfer of a duplex persistence
  length to the Harju effective chromosome.
- Delafrouz et al. explicitly separate confinement-generated contacts from
  additional folding interactions in an *E. coli* model [S4]. The applicable
  lesson is to preserve a matched confinement/loop-extrusion null. Their
  inferred interactions and numerical proportions are not Caulobacter data.

## 1. Evidence ledger: what is measured, fitted and missing

| Primary source | Inspected evidence | Meaning for this project | Unresolved |
|---|---|---|---|
| Wei et al. 2026 [S1] | Magnetic tweezers/BLI; approximate bending persistence 40→70 nm, torsional persistence 90→120 nm; relaxed-twist shift up to about 0.015 in conventional superhelical density at 0.25 pN | Distinct natural-twist, stiffness, contour and preparation effects | Joint parameter covariance, occupancy and condition-matched calibration; Table S1 still absent |
| Guo et al. 2018 [S2] | At 0.4 µM GapR, approximately fourfold enhancement of Caulobacter topo-IV positive-supercoil relaxation and twofold enhancement for gyrase in deliberately low-activity assays | Add a separately switchable catalytic mechanism | Absolute cellular rates; torque-dependent activity; direct recruitment/binding |
| Skoruppa and Schiessel 2025 [S3] | Analytic coarse-graining of base-pair-frame elasticity; finite-resolution validation and public PolyCG code | Benchmark an intermediate resolved-DNA discretisation | No calibrated 2.5-kb chromosome potential or GapR parameters |
| Delafrouz et al. 2026 [S4] | Confined 5-kb-bead *E. coli* ensembles and contact-based comparison with Hi-C | Null-control design | Transfer to a replicating Caulobacter chromosome or torsion-resolved kinetics |
| Lepage, Képès and Junier 2015 [S5] | Crankshaft sampling with checks of the swept surfaces, plus independent twist/writhe comparison | Continuous-path topology checks and independent numerical routes | Present implementation's mixing and continuum convergence |

Wei's apparent mechanical titration has `Kd≈475 nM` and Hill exponent
`≈3.25`. It is not a measured occupancy law or an off/on-rate ratio. Their
high-concentration, 0.5-pN strand-separated regime cannot be analysed as a
uniform intact duplex. Buffer wash retains bound protein for long periods;
it is not complete deproteinization. The article's copy-budget discussion
also rules out silently assuming chromosome-wide saturation [S1].

## 2. Preserve the actual scale and the observable

The inspected pinned author source uses a 4050-kb genome and the current
baseline has 1620 sites: **2.5 kb/site**, not 2 kb/site. The declared driver
conversion is 50 nm per simulation length unit. Neither number means a
2.5-kb duplex is a straight rod of length 50 nm. Source code, input settings,
and printed-paper calibration disagreements remain distinct; see
[SOURCE_METHODS_AUDIT_20261109.md](SOURCE_METHODS_AUDIT_20261109.md).

The source `polymer_chains` setup uses harmonic bonds, an angle coefficient
`k=0.05`, and soft nonbonded repulsion. It has no material DNA frame. Changing
that angle coefficient by `70/40` would be an effective-model sensitivity
experiment, not an experimentally calibrated GapR stiffness change. Its soft
crossings are also not recorded enzyme events. Source pin: [S0].

For each independently sampled chromosome conformation calculate

\[
d_\Delta(g,t)=\mathbb E_t\|r(g+\Delta/2)-r(g-\Delta/2)\|,
\qquad e_\Delta(g,t)=d_\Delta(g,t)/d_\Delta(g,0)-1.
\]

At the 2.5-kb grid, total separations 20/40/80 kb correspond to 8/16/32
steps, with centres and replication eligibility handled by the audited
loader. Preserve the mean Euclidean norm, same-endpoint baseline and declared
fork registration. Ring chords, projected tether extension, RMS distance,
contacts and an auxiliary torsional field are separate observables. The
existing 20/40/80-kb comparisons have already been inspected and cannot now
be relabelled as untouched validation data.

## 3. Recommended constitutive state and controls

Use a material/genomic coordinate `g` in bp, contour increment
`ds=a(b,g) dg` in nm, bound state `b`, preferred twist density `Omega0` in
rad/nm, and persistence lengths `A,C` in nm. The local resolved energy is

\[
\frac{E}{k_BT}=\frac12\int A\kappa^2\,ds+
\frac12\int C(\Omega_3-\Omega_0)^2\,ds+
\frac{E_{\rm excl}+E_{\rm boundary}+E_{\rm bind}}{k_BT}.
\]

Here `kBT` is in pN nm. Track a fixed bare material reference when `a` changes:
otherwise changing contour and changing preferred twist can accidentally
count the same natural-turn shift twice. For fixed material and rapidly
equilibrated twist in a declared closed ribbon,

\[
S=\int ds/C(s),\qquad
E_t/k_BT=2\pi^2[\Delta Lk-Wr-\Delta Tw_0(b)]^2/S.
\]

`S` is dimensionless; all linking/twist/writhe variables here are turns.
Binding changes `DeltaTw0` and possibly material coefficients; it does not
change the actual linking integer. A sequence-dependent binding free energy
may be added only with a stated source/fit, not by reusing the concentration
Hill exponent as an exponent in torsional stress.

**Controlled comparisons:** retain bare, natural-twist-only,
stiffness-only and combined material cases. For the first comparison hold
actual linking fixed. For the second hold the effective excess
`DeltaLk−DeltaTw0` fixed while matching every other term. The latter is an
exact shape-distribution degeneracy for this fixed-material energy and is a
strong implementation control. In the former, the sign of the mean-distance
change must be an output. A positive natural-twist shift can reduce a positive
elastic excess or drive it negative; monotonic compaction is not imposed.

If occupancy later fluctuates, integrate thermal twist consistently. For
discrete increments with measure `product dtheta_i`, stiffnesses
`a_i=C_i/ell_i`, total angle `T`, and `S=sum 1/a_i`, constrained Gaussian
integration gives

\[
Z_t\propto\frac{\prod_i a_i^{-1/2}}{\sqrt S}
e^{-T^2/(2S)},\qquad
F_t/k_BT=T^2/(2S)+\tfrac12\sum_i\log a_i+\tfrac12\log S+\mathrm{const}.
\]

This is a finite-discretisation derivation under that explicit measure.
State-dependent determinant terms must be retained or consistently absorbed
into independently calibrated binding free energies. No continuum determinant
or cutoff-independent binding model is claimed. Current chains have fixed
material, so these terms are shape-independent constants there.

## 4. A defensible bridge to the 3D chromosome

**Proposed next mapping experiment; not implemented/calibrated here.** For a
resolved domain with fixed genomic content, define the boundary variables
`Y=(R,u_left,u_right,...)`, where `R` is endpoint displacement in nm and the
unit vectors are endpoint tangents. Retain the chosen link/torque boundary
condition and protein state. From the declared microscopic measure define

\[
W(Y,N,b)=-k_BT\log\!\int e^{-\beta E(X,N,b)}
\delta(\mathcal C X-Y)\,d\mu(X)+\mathrm{const}.
\]

This is a conditional potential of mean force, not a formula for a prescribed
rest length. For an isotropic displacement distribution, a measured radial
density `p(r)` is not a Cartesian density: use

\[
W(r)=-k_BT\log[p(r)/(4\pi r^2)]+\mathrm{const}.
\]

The radial Jacobian is essential. Under confinement or tangent constraints,
isotropy need not hold, so a scalar radial potential may be insufficient.

Before inserting this response into the author baseline:

1. Reproduce full endpoint and tangent distributions in matched bare and
   protein-conditioned fine-scale ensembles, not only their mean chord.
2. Validate two adjacent blocks and at least two block sizes. A sum of local
   PMFs neglects interblock correlations and is an approximation requiring a
   check. Short closed rings are numerical controls, not automatically the
   correct boundary ensemble for blocks of a long chromosome.
3. Use a conditional **difference** `DeltaW=W_b−W_bare` only if the retained
   baseline already reproduces the same bare ensemble. Otherwise refit the
   common bare description once; adding the full DNA PMF on top of an existing
   effective spring would double-count material entropy.
4. Obtain both mechanical forces and torques from the same free energy:
   `F=−partial W/partial R` (pN),
   `tau=(1/(2*pi))*partial W/partial N` (pN nm per radian convention).
   Check finite differences and mixed derivatives. Do not independently
   multiply bond length, stiffness and excluded-volume radius by one gain.
5. Compare internal relaxation to the source forcing schedule. If unresolved
   modes retain memory, instantaneous equilibrium PMFs do not alone define
   correct chromosome dynamics; retain a slow state or calibrate a dynamical
   closure. Monte Carlo steps never become biological minutes by labeling.

Skoruppa and Schiessel [S3] offer an intermediate local-frame calibration
route and explicit limits, not the missing chromosome-level map. Their
preprint and published abstract have different resolution wording; retain
that version distinction rather than claiming an arbitrary-kilobase theorem.

## 5. Occupancy and enzyme mechanisms remain separate

Use finite site capacities and a protein inventory in one declared unit,
such as tetramers. With free count `F=V c`, bound counts `B_i`, and no net
synthesis, enforce `F+sum B_i=constant`. Fork eviction returns bound proteins
to that pool. An illustrative association law
`dB_i/dt=kon_i*c*(S_i−B_i)−koff_i*B_i` has `kon` in
volume/(number*time) and `koff` in inverse time. These coefficients remain
unidentified until matched kinetic evidence is available; the formula is a
model choice, not a new inference from Wei.

For declared type-II strand-passage events record `N -> N±2`, event time,
enzyme channel and chemical work separately. Guo's enhancement factors [S2]
can constrain an assay-specific sensitivity study, but they do not determine
the event rate law or its sign in every state. A thermal topology-changing
null should satisfy its declared equilibrium rate ratio. ATP-driven gyrase
requires chemical driving; imposing passive detailed balance on that active
channel is not correct. Conversely, arbitrary global link resets are not a
microscopic enzyme model. For subdivided or replicating domains, establish
the closure/junction ledger before interpreting each allocation as an integer.

## 6. Falsification and implementation priorities

| Priority | Concrete change or experiment | Failure means |
|---|---|---|
| Now | Finish independent starts, both meshes, swept crossing checks, fixed-proposal recording, and existing Rhat/ESS gates for the rod | No equilibrium material-effect conclusion from failed chains |
| Now | Complete a matched original 3D baseline with correct inherited SMC inputs, controls and audited mean-distance readout | Initial conditions/confinement/SMC remain confounded with a GapR claim |
| Next | Matched-link versus matched-effective-excess material controls; compare mean, variance and tangent statistics | A mean chord alone cannot select a mechanism |
| Next | Recover Wei S1 and fit the same force/preparation conditions; reserve an unused force/slope | Material endpoints remain approximate sensitivity choices |
| Then | Resolved-domain conditional PMFs and adjacent-block transfer test | Scalar local spring replacement is inadequate |
| Then | Mechanical-only versus separately catalytic perturbation with one shared mapping and protein budget | Reject that parameterized candidate if no independently constrained region fits both ahead and wake observations |

The useful discriminating measurements are joint occupancy plus geometry,
controlled actual topology before/after complete protein removal, and a
catalytic perturbation with occupancy/mechanics measured in parallel. These
are proposed experiments, not observations already present in Harju's data.
Existing profile failures constrain the tested laws; they do not disprove
GapR biology as a whole.

## Sources and access status

- **S0 — pinned author code.**
  [PLSysGitHub/loop-extrusion_with_replication at dc4a0d](https://github.com/PLSysGitHub/loop-extrusion_with_replication/tree/dc4a0d00986ea15470a25f90b1d5ffd99da72902).
  Read the available `src/bacterial_species.py` and
  `src/simulations_3D/replicating_smcs.py` alongside the project's source
  manifest, author-baseline README and methods audit. The source-generation
  mismatch with the older deposit remains unresolved.
- **S1 — Wei et al. (2026),** “GapR stiffens AT-rich and overtwisted DNA
  leading to differential effects on transcription based on gene context.”
  [DOI 10.1093/nar/gkag729](https://doi.org/10.1093/nar/gkag729);
  [publisher](https://academic.oup.com/nar/article/54/14/gkag729/8743814);
  [PMC13408042](https://pmc.ncbi.nlm.nih.gov/articles/PMC13408042/).
  Primary indexed Results/Methods inspected and cross-checked against the
  existing ledger. Direct PMC challenge/OUP-CDN limitations persist; no new
  acquisition of Supplementary Table S1. Public genomic analysis code is
  [GapR_ATvsSC](https://github.com/lucykwi/GapR_ATvsSC),
  [Zenodo DOI 10.5281/zenodo.21224551](https://doi.org/10.5281/zenodo.21224551);
  it is not substituted for mechanics data.
- **S2 — Guo et al. (2018),** “A bacterial chromosome structuring protein
  binds overtwisted DNA to stimulate type II topoisomerases and enable DNA
  replication.” [DOI 10.1016/j.cell.2018.08.029](https://doi.org/10.1016/j.cell.2018.08.029);
  [PMC6173638](https://pmc.ncbi.nlm.nih.gov/articles/PMC6173638/).
  Primary Results and Fig. 7/S7 assay descriptions inspected. Stimulation is
  established under those assays; an in-vivo torque-dependent rate is not.
- **S3 — Skoruppa and Schiessel (2025),** “Systematic coarse-graining of
  sequence-dependent structure and elasticity of double-stranded DNA.”
  [DOI 10.1103/PhysRevResearch.7.013044](https://doi.org/10.1103/PhysRevResearch.7.013044);
  [published abstract](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.7.013044);
  [arXiv v1 full text](https://arxiv.org/html/2409.05510v1);
  [PolyCG](https://github.com/eskoruppa/PolyCG).
  Published abstract and primary preprint model/method overview inspected.
  Full published PDF request timed out; not presented as line-by-line
  reconciliation of the preprint with the published article. Published
  abstract validates roughly one helical repeat with translations, several
  repeats for rotational-only descriptions. No 2.5-kb parameter set inferred.
- **S4 — Delafrouz et al. (2026),** “Disentangling polymer confinement from
  specific-folding interactions reveals the drivers of Escherichia coli
  chromosome organization.”
  [DOI 10.1093/nar/gkag979](https://doi.org/10.1093/nar/gkag979);
  [PMC13687565](https://pmc.ncbi.nlm.nih.gov/articles/PMC13687565/).
  Primary abstract, introduction and polymer-model/Hi-C methods inspected;
  published 22 October 2026 on the primary PMC article. This is a
  model-dependent *E. coli* comparison, not a direct Caulobacter test.
- **S5 — Lepage, Képès and Junier (2015),** “Thermodynamics of Long
  Supercoiled Molecules: Insights from Highly Efficient Monte Carlo
  Simulations.” [DOI 10.1016/j.bpj.2015.06.005](https://doi.org/10.1016/j.bpj.2015.06.005);
  [PMC4571024](https://pmc.ncbi.nlm.nih.gov/articles/PMC4571024/).
  Primary numerical-method passage inspected: endpoint exclusion alone is
  insufficient; swept-surface crossings are rejected.

No Zotero operation, remote/GitHub write, source-code change, new biological
measurement or claim of completed mechanism validation was made for this
note. It should accompany, not replace, actual simulation execution receipts.
