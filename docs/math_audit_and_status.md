# Mathematical audit and execution status

24 October 2026. Source-based review, not biological validation. This supersedes blanket claims that the research programme is complete.

## Source basis

[H] Harju et al., supplied main text posted 8 April 2025, DOI 10.1101/2025.04.03.647011. [S] Its Supplementary Information. Page numbers below are printed pages. Later-version reconciliation is not claimed. The original PDFs have not been silently corrected.

## What the paper establishes

The model selects a maximum-entropy ensemble on a specified time-dependent polymer configuration space. Constraints are summed cis/trans contact means and mean origin separation [H pp. 2-4, Eqs. (1)-(2); S pp. 5-6, (S1)-(S8)]. The separately inferred time-point energies do not determine biological trajectories [H p. 3]. Independent tagged-locus microscopy tests means and variability, with detection-limit correction [H p. 4 and Fig. 2; S pp. 7-8].

The local observable is d_n(i)=|r_(i-n)-r_(i+n)| and E_n(i,t)=<d_n(i)>_t/<d_n(i)>_0-1. The usual n corresponds to 20 kb on each side, hence a 40-kb endpoint separation [H pp. 6-7, (3)-(4)]. Occupancy, load, mean distance and RMS distance are distinct.

Hi-C-only inference retains the local sign pattern but not the same near-origin recovery; origin-only inference does not reproduce the fork pattern [S p. 12, section 7.3]. Thus pattern and recovery have different robustness. The tested origin-pulling/loop-extrusion models do not generate the local wake [S p. 14]. NAP/supercoiling coupling is explicitly suggested by the authors [H p. 9, Discussion], not a newly discovered proposal by this project.

The final MD modification prescribes rest length, stiffness and excluded-volume changes together, rather than explicitly simulating NAP binding or supercoiling [H pp. 8,11]. The ~300-kb wake is speed times recovery time; 50-100 kb ahead is an averaging interval, not a fitted decay length. The imposed MD profile uses 600 kb behind and 100 kb ahead [H pp. 7,11, Eq. (5)]. The supplement explicitly allows strand passing and does not conserve chain topology [S pp. 9-10].

## 1. Conservation and localization

For sites S_i, bound amounts B_i and a globally mixed free pool F=Vc,

    dB_i/dt = k_on,i c (S_i-B_i) - k_off B_i,
    d(F + sum_i B_i)/dt = P(t).

A fork event with eviction fraction epsilon has

    S_i+ = 2 S_i-, B_i+ = (1-epsilon) B_i-,
    F+ = F- + epsilon B_i-.

This conserves protein and changes daughter-averaged occupancy by (1-epsilon)/2. Maintaining fixed targets c0 and theta0 during growth requires

    P(t) = theta0 dS_total/dt + c0 dV/dt.

The existing matched-supply pilot fixes volume, so its supply covers newly created sites only; it is not a calibrated synthesis model.

For identical unreplicated site classes in a common free pool,

    d(theta_1-theta_2)/dt = -(k_on c+k_off)(theta_1-theta_2).

Equal occupancies remain equal. Ahead/background localization therefore requires a distinguishing affinity, transport or other mechanism. The older local-exchange Part 6 model and the globally mixed coupled pilot are different declared models.

## 2. Moving-frame scaling

A locally recovering deficit behind a constant-speed fork has ell_b=v tau. Harju already uses this relation [H p. 7]; this alone is not our novelty claim.

For a separate load transported and removed with constant D,kappa>0,

    D s'' + v s' - kappa s = 0,
    ell_a = 2D/(v+sqrt(v^2+4D kappa)),
    d ell_a/dv = (v/sqrt(v^2+4D kappa)-1)/(2 kappa) < 0.

Thus recovery and ahead-load lengths respond oppositely to speed at fixed other parameters. One observed length only identifies D=v ell_a+kappa ell_a^2. Multiple speeds can recover common D and kappa; interventions that alter both require a different inference model. Finite domains and mechanical filtering can change geometric widths.

Re-executed full-model load lengths at equal replicated length 1053 kb were 65.4432, 50.0118 and 32.8804 kb at v=13,26,52 kb/min. Refinement to 810 cells and dt=0.0125 min gives approximately 65.38,49.91,32.62 kb. These are simulated load lengths, not fits to Harju geometry.

## 3. Feedback: uniqueness and stability

For the declared local system

    gdot = f(g,s)=a(n-g)(1-g)exp(gamma s)-b g,
    sdot = h(g,s)=J-(k0+kG g)s,

assume a,b,J,k0>0, gamma,kG>=0, 0<=g<=min(n,1), s>=0. This domain is invariant; s is bounded by max(s(0),J/k0). In the interior,

    f_g=a exp(gamma s)(2g-n-1)-b<0,
    f_s>=0, h_g=-kG s<=0, h_s=-(k0+kG g)<0.

Substituting s=J/(k0+kG g) yields a strictly decreasing occupancy equation, positive at the lower boundary and negative at the upper. There is exactly one equilibrium. Its Jacobian has negative trace and positive determinant. Negative divergence excludes periodic orbits in the simply connected physical interior. This does not cover spatial, delayed or cooperative models.

For a hypothetical readout C=A g+B s, A,B>0,

    dC*/dg* = A-B J kG/(k0+kG g*)^2.

A dose-response minimum can occur without bistability. This is competition between prescribed contributions; its coefficients are not calibrated biological measurements.

## 4. Polymer mechanics

For an unconfined continuum WLC,

    <R^2>=2 lp L-2 lp^2(1-exp(-L/lp)).

This is not the paper's <|R|>. The sampler measures <|R|> directly and independently checks the exact discrete-chain second moment. If contour and persistence change by factors q and p, mean-distance ratios approach q for nearly straight segments and sqrt(pq) in the Gaussian long-chain regime. q<1<pq allows opposite signs across scales.

Active release: seed 241026, 16,000 paired samples, persistence 40 -> 70 nm, steps 5 -> 4.5 nm, hypothetical q=0.9. The shortening is not an experimentally fitted value. Maximum discrete-second-moment discrepancy: 2.763 Monte Carlo standard errors. Regeneration reproduced stored tables byte-for-byte. At finite step size the long-chain ratio differs slightly from the continuum reference sqrt(pq).

Older notes describe different sample counts/shortening choices; do not blend them with the active release. The free-chain control omits confinement, self-avoidance, bridges and topology. It is not a quantitative prediction for 40-kb chromosome segments.

## 5. Two clocks and inverse ambiguity

With u(0)=1, e(0)=0,

    udot=-u/tb, tm edot+e=A u,
    e(t)=A tb/(tb-tm)[exp(-t/tb)-exp(-t/tm)].

Unknown gain permits the exact symmetry (tb,tm,A)->(tm,tb,A tb/tm). At equal times tau the continuous limit is A(t/tau)exp(-t/tau). New tests verify that limit against ODE integration. Different known initial conditions/gain can alter identifiability. This is not an empirical comparison of one- and two-rate fits to Harju's six snapshots.

For fixed measured means F and an unmeasured G, constrained local exponential tilting has susceptibility

    Var(G)-Cov(G,F) Cov(F,F)^+ Cov(F,G).

In the executed finite-state example F=(1,0,0), G=(1,2,10), <F>=0.2, possible <G> spans [1.8,8.2], MaxEnt selects 5, and residual variance is 12.8. This does not bound Harju's real chromosome ensemble; sampled configurations and uncertainty estimates remain necessary.

## 6. Two toy controls: precise interpretation

Signed topology: Delta C=(sigma0+delta)^2-sigma0^2, sigma0<0, shows that a positive increment need not increase a symmetric compaction proxy. It is a stipulated constitutive counterexample, not explicit DNA topology dynamics.

Sister separation: 2L alpha j/[alpha m+N-m] is separation of conditional mean axial positions for Gaussian chains with fixed fork/polar endpoints. It is not generally E[|r_1-r_2|]. The revised slide labels this. No new confined replication MD was run. Reduced sister separation after imposed local extension is already in Harju [H p. 9, Fig. 5].

## 7. Printed source relations to check before reuse

These are findings in the supplied written equations, not established implementation bugs.

1. S p. 10, section 6.2: preserving Nm when changing N to N' requires per-bead m'=m N/N'. The printed m N'/N does not preserve mass. The inverse factor also applies to per-bead additive drag at fixed total Rouse drag. A Langevin-frequency implementation needs its own convention checked.
2. S p. 10, between (S10) and (S11): with drag zeta, tau0=b^2 zeta/(kBT). The printed b^2 kBT/zeta has wrong units and does not algebraically yield (S11). Equation (S11) is consistent with the corrected time. The authors subsequently calibrate times against short-time MSD [S p. 11]; the typo alone does not invalidate those simulations.
3. H p. 11 before Eq. (5): Rg proportional to lp Lc^nu is not a dimensionally complete two-length law with dimensionless prefactor. The ideal long-chain limit gives Rg^2=lp Lc/3. Kuhn-segment scaling at fixed dimensionless interactions gives R proportional to b_K^(1-nu) Lc^nu; solvent/excluded-volume parameters may add factors. Do not use the printed proportionality as a universal occupancy-to-mechanics map. Prescribing k -> k/x^2 when segment sizes scale by x is a separate modeling rule.

Both PDF pages were rendered and visually checked. The source documents were not changed.

## 8. Execution ledger

| Branch | Executed or derived | Remaining |
|---|---|---|
| Part 6 NAP model | Independent reaction/front checks; four scenarios; 88-case scan; 160/320/640 refinement rerun | Biological parameter fitting |
| Coupled model | Six unit tests; six equal-progress speed/control cases and three finer cases rerun | Explicit topology; fitted chromosome extension |
| Mechanics | 16,000 paired-chain sampler rerun with moment checks | Confined/bridging/topological polymer dynamics |
| Feedback | Uniqueness/stability proof and numerical dose response | Experimental perturbation discrimination |
| Relaxation | Exact rate-label ambiguity and equal-rate limit | Empirical fits and timing/baseline uncertainty |
| Inference | Finite-state ambiguity and covariance calculation | Real-ensemble bounds/reweighting |
| Signed topology | Quadratic counterexample | Signed topological dynamics/calibration |
| Segregation | Separation-of-means Gaussian control | Confined replication/segregation MD |
| Genomic heterogeneity | Question/covariate plan | Actual transcription/CID/arm analysis |
| Maximum caliber | Proposal | Transition-model inference |

This pass: 8 retained release tests, 6 coupled unit tests and 8 new mathematical audit tests passed. Part 6 maximum protein ledger error: 1.397e-13 in normalized units. These are floating-point checks, not proof certificates. Hosted CI success is not asserted.

Checking/reusing the NAP equations, controlled torsional coupling and primary experimental reading are sound directions. Occupancy enrichment is not established compression; coupling need not improve agreement or preserve signs. The processed HDF5 was not acquired, and no Harju structural curve is claimed reproduced. The presentation image has been removed from the live native deck; correspondence remains outside the scientific presentation.
