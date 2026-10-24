# Ranked research directions

## Decision criterion

The project needs a direction that can produce a defensible result quickly, uses the existing checked work, and creates at least one falsifiable prediction rather than only another qualitative curve.

| Rank | Direction | Scientific value | Time/risk | Decision |
|---:|---|---|---|---|
| 1 | Coupled NAP--torsional-load moving-front model | Directly addresses the mechanism proposed but not explicitly modeled by Harju *et al.* | Moderate; reuses current code | **Primary project** |
| 2 | Robustness and identifiability of the relaxation time | Establishes what the 10--20 min decay can and cannot identify | Low | Run in parallel as a control |
| 3 | Mechanical calibration from GapR single-DNA data | Replaces arbitrary spring changes with experimentally constrained mechanics | Moderate | Best quantitative add-on |
| 4 | Transcription/CID dependence and arm asymmetry | Connects fork speed, topological barriers, and local wake structure | Moderate data work | Strong alternative if data align cleanly |
| 5 | Synchronization and observation-model robustness | Tests whether population mixtures distort the inferred wake | Moderate/high | Important methodological backup |
| 6 | Reduced explicit polymer simulation | Tests whether the assumed mechanical map emerges microscopically | High | Optional after the reduced model works |
| 7 | Maximum-caliber temporal inference | Couples independently inferred time points into a dynamical model | High | Future work, not deadline work |

## 1. Coupled NAP--torsional-load moving front

### Question

Can a mass-conserving NAP model, with binding enhanced by fork-generated torsional load and load removal enhanced by bound GapR/topoisomerase activity, localize enrichment ahead of the fork while producing a depleted, relaxing wake behind it?

### Minimal equations

In a coordinate \(\xi=x-v_f t\) moving with the fork, use

\[
-v_f b'=R(b,c,s;S(\xi)),
\]
\[
-v_f c'=D_c c''-R+P,
\]
\[
-v_f s'=D_s s''+j(\xi)-[k_0+k_G b]s.
\]

A transparent starting reaction law is

\[
R=k_{\rm on}c\,e^{\gamma s}(S-b)-k_{\rm off}b.
\]

This is an effective load model, not an explicit twist/writhe model. Keep the distinction in every figure.

### First deliverables

1. Verify protein conservation and positivity.
2. Recover the uncoupled Part 6 limits when \(\gamma=k_G=0\).
3. Produce a phase diagram in protein supply, mixing, affinity sensitivity, and load removal.
4. Test whether the model generates localization ahead rather than enrichment of all unreplicated DNA.
5. Compare widths, signs, and relaxation time with the Harju observable without fitting every output independently.

### Falsification conditions

Reject this minimal mechanism if no physically plausible parameter region simultaneously gives an ahead-localized response, a depleted wake, and the observed hierarchy of length and time scales.

## 2. Relaxation-time robustness and identifiability

Harju *et al.* infer decays of order 10--20 min, but the reported fits vary with genomic region and averaging scale. Test:

- common versus arm-dependent versus hierarchical relaxation times;
- one-stage versus two-stage relaxation;
- sensitivity to baseline and replication-time uncertainty;
- synthetic recovery under the six experimental time points.

For a two-stage occupancy--mechanical response,

\[
\dot u=-u/\tau_b,\qquad \tau_m\dot e+e=A u,
\]

so

\[
e(t)=\frac{A\tau_b}{\tau_b-\tau_m}
\left(e^{-t/\tau_b}-e^{-t/\tau_m}\right).
\]

Geometry alone can fail to label the two rates. This provides a concise negative result even if the coupled biological model remains incomplete.

## 3. Mechanical calibration from GapR micromechanics

Wei *et al.* report that GapR shortens contour length while increasing bending and twist stiffness, and that binding is enhanced on overtwisted DNA. This makes a universal rule such as “more GapR means more compaction” unsafe.

Use the measured changes to constrain a coarse-grained segment model:

\[
R_{\rm seg}=\mathcal G(L_c,\ell_p,C,\sigma,\text{confinement}).
\]

The practical target is a range, not a single exact map. Propagate that range into \(E_n\) and ask whether the sign is robust.

## 4. Transcription, topological barriers, and arm asymmetry

The two replication arms do not necessarily experience the same transcriptional landscape. Zhang *et al.* show that arm-specific replication--transcription conflicts alter replication speeds in *C. crescentus*. Harju *et al.* also infer fork positions using smoothed copy-number profiles and note late slowing.

A tractable analysis is to align the fork wake with:

- highly expressed genes and their orientation;
- chromosome-interaction-domain boundaries;
- local fork speed;
- GapR ChIP signal or positive-supercoiling maps where transferable.

The decisive test is whether relaxation/compaction heterogeneity remains after conditioning on replication age and uncertainty. This is more informative than comparing raw chromosome-arm averages.

## 5. Synchronization and observation model

The experiment measures a synchronized but non-identical population. Let \(T\) be the local fork-passage time. A single-cell response \(e(t\mid T)\) is observed as a mixture

\[
\bar e(t)=\int e(t\mid T)\rho(T)\,dT.
\]

Timing variation can distort onset and short-window fits even when the asymptotic decay rate is unchanged. The rigorous version must mix contact counts and copy-number weights before inference, not average inferred strain curves afterward.

## 6. Reduced polymer simulation

A small-domain simulation is useful only if it answers a narrower question than the Harju whole-chromosome MD:

- Do bridge-forming NAPs, stiffness-changing NAPs, and topology-sensitive binders produce the same sign in \(E_n\)?
- Can the mechanical map be calibrated without prescribing the target extension?

A generic NAP-attraction polymer simulation is no longer a strong standalone novelty claim: Forte, Orlandini, and Marenduzzo (2026) already study explicit replication with NAP-mediated clustering and find a finite interaction-strength regime with stepwise expansion and segregation. Use that work as a benchmark and differentiate the project through the **fork-localized wake and topology-sensitive binding**.

## Recommended deadline plan

### Day 1

- Consolidate data and exact observables.
- Implement the spatial load field and regression tests.
- Produce uncoupled and coupled controls.

### Day 2

- Scan a bounded dimensionless parameter grid.
- Generate the phase diagram and model-selection figures.
- Run the relaxation identifiability analysis.

### Day 3

- Calibrate a mechanical-response range from literature.
- Freeze figures and write results/limitations.
- Build the 8-minute deck from the storyboard.

Do not start a whole-chromosome topology-resolving MD model unless the reduced system has already produced a clear, stable result.
