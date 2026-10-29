# Topology-sensitive recruitment: affinity does not specify kinetics

**29 October 2026.** Extension of the chromosome project at baseline `4b472e5d8bb360f3c8b720e0a28903208e8d20a5`. This note advances the finite-pool NAP/load model without changing the source profiles or silently treating occupancy as chromosome extension.

## Result and scientific purpose

The previous pilot implemented topology recognition by increasing association alone. The literature motivates preferential binding and topoisomerase stimulation, but does not identify that kinetic implementation or calibrate its rates. We compare faster association, slower dissociation and a split route with exactly the same **hypothetical equilibrium binding law**. Their transient recruitment differs. The main result is a model-discrimination calculation, not a new biological mechanism or a fit to GapR experiments.

The same-affinity comparison is essential because the fork creates a finite exposure, not a static binding experiment. A change in a binding curve does not determine whether occupancy can respond before the fork arrives. Conversely, the tested moving-fork models retain local enrichment under both routes: the earlier qualitative recruitment result survives this particular challenge, although its amplitude is not uniquely determined.

## What the sources actually support

- **Harju et al.**, DOI 10.1101/2025.04.03.647011, supplied 8 April 2025 version, Eqs. (3)-(4), Fig. 4 and Discussion: the structural observable is a relative change in the mean Euclidean distance between endpoints 40 kb apart. NAP unbinding and supercoiling are proposed explanations, and coupling is explicitly suggested. Neither the new calculations nor the retained kinetic pilot directly calculate that structural statistic.
- **Arias-Cartin et al.**, DOI 10.15252/embj.201695513, Fig. 8 and Model simulations: replication eviction, redistribution over existing DNA copies, synthesis and inheritance motivate the baseline. The present finite-capacity model with finite association/dissociation rates is our extension, not the authors' instantaneous RE algorithm.
- **Guo et al.**, DOI 10.1016/j.cell.2018.08.029, Figs. 3 and 7: topology recognition, topoisomerase stimulation and changes in replication progression motivate the source/removal coupling. They do not fix whether a coarse-grained affinity enhancement operates through association or retention, nor its scalar-load dependence.
- **Wei et al.**, DOI 10.1093/nar/gkag729, kinetic Methods, Fig. 6 and Discussion: washout is slow, competing DNA facilitates exchange, and quantitative competition kinetics are explicitly left for further work. The paper cautions that apparent binding does not follow a simple classical on/off equilibrium near the apparent Kd. Our two-state family is therefore an intentionally limited control; its Kd must not be identified with the reported apparent titration constant without a separate model.

Publisher full text for Wei and primary Guo records were checked on 29 October. Sources support the mechanisms above, not the numerical choices or the identity of our effective load with torque, twist, writhe or linking number. No additional full-paper/supplement census is claimed.

## A matched-affinity family

Let the uncalibrated recognition factor be

\[
a_i=1+g\frac{s_i}{h+s_i}\geq1.
\]

Introduce a kinetic split parameter \(0\leq\alpha\leq1\):

\[
k_{+,i}=k_+a_i^\alpha,\qquad
k_{-,i}=k_-a_i^{\alpha-1}.
\]

Association is multiplied by free concentration \(c=F/V\). At \(\alpha=1\), recognition increases association only; at \(\alpha=0\), it decreases dissociation only. All routes have

\[
\frac{k_{-,i}}{k_{+,i}}=\frac{k_-}{k_+a_i}.
\]

This is a mathematical construction for a fair comparison, not a claim that the molecular transition state has been measured.

### Exact finite-pool equilibrium

For fixed capacities \(C_i>0\), fixed positive \(a_i\), positive basal rates and total protein \(N\), stationary bound counts are

\[
B_i^*(F)=C_i\frac{k_+a_iF}{k_-V+k_+a_iF},\qquad
F+\sum_iB_i^*(F)=N.
\]

The left side is strictly increasing in \(F\), with derivative at least one. The endpoint signs bracket exactly one root in \([0,N]\). Thus **the complete equilibrium profile and free pool are independent of alpha**, not just a single-site occupancy at prescribed concentration. Independent Radau integrations of a three-compartment system recover that common equilibrium to approximately \(7\times10^{-17}\) in the executed example. This numerical agreement is a consistency check, not a rigorous floating-point error bound.

### Exact finite exposure

At fixed free concentration, put \(u=k_+c\), \(v=k_-\) and start from \(\theta_0=u/(u+v)\). During a constant affinity pulse of duration \(T\),

\[
\theta_\infty=\frac{au}{au+v},\qquad
\lambda_\alpha=a^\alpha(u+v/a),\qquad
\theta_\alpha(T)=\theta_\infty-(\theta_\infty-\theta_0)e^{-\lambda_\alpha T}.
\]

The equilibrium is identical, but the association-only rate is \(a\) times the retention-only rate. For \(a>1\) and \(T>0\),

\[
1\leq\frac{\theta_1(T)-\theta_0}{\theta_0^{\rm route}(T)-\theta_0}\leq a,
\]

where \(\theta_0^{\rm route}\) denotes the alpha=0 trajectory, not the initial occupancy. The bounds follow from \(1\leq(1-e^{-ax})/(1-e^{-x})\leq a\). They are conditional on clamped free concentration, identical initial state, and the two-state rates; they are not asserted for the moving finite-pool model.

In the declared illustrative example, \(u=0.015\), \(v=0.03\) per minute, \(a=7\), \(T=4\) min. Every route starts at 1/3 and has sustained-pulse equilibrium 7/9. Occupancy after the four-minute pulse is **0.36633 (retention), 0.41539 (split) and 0.51878 (association)**. After the pulse all routes return to identical basal rates. These are synthetic values, not experimental GapR parameters. Four minutes is an illustrative exposure, not an inferred measured residence time.

## Moving-fork calculations

The imported model retains synthesis, volume growth, replication doubling of site capacity, eviction to a shared free pool, equal division, and multicycle initialisation. Load is generated at the advancing parent boundary, transported and removed by a basal plus occupancy-dependent sink. The present fork speed is fixed at 25 kb/min and the arm is 2,000 kb; no fit to the source's fork trajectories is implied.

The protein update solves one monotone scalar equation:

\[
B_i^{n+1}=\frac{B_i^n+\Delta t\,k_{+,i}F^{n+1}C_i/V}
 {1+\Delta t\,k_{-,i}+\Delta t\,k_{+,i}F^{n+1}/V},\quad
F^{n+1}+\sum_i B_i^{n+1}=F^n+\sum_i B_i^n+P\Delta t.
\]

It preserves nonnegative pools, capacity bounds and the specified total. An optional compiled implementation uses the same backward-Euler equations, tridiagonal solve and scalar balance; it is checked against the reference SciPy implementation, including a complete 80-cell cycle. It is acceleration, not a change in physical model.

At 45 minutes, average occupancy 30-100 kb ahead minus that 200-300 kb ahead gives:

| Route | No removal feedback (160 cells) | Removal feedback (160 cells) | Feedback, finest grid (2,560 cells) |
|---|---:|---:|---:|
| Retention: alpha=0 | 1.05274 pp | 0.65852 pp | **0.70421 pp** |
| Split: alpha=1/2 | 1.17234 pp | 0.70610 pp | Not run at finest grid |
| Association: alpha=1 | 1.32594 pp | 0.76467 pp | **0.84044 pp** |

The 160-cell production time step is 0.0125 min; the finest-grid time step is 0.00625 min. The finer numbers are not a direct comparison with Harju's geometric percentage-point contrast. All quantities in this table are **protein occupancy**.

Each main control is also run as a one-cycle intervention from the **same** no-recognition periodic birth state. The largest difference from the separately inherited comparison is below 0.000064 percentage points for the six declared cases. Thus the channel effect in this example is not explained by comparing incompatible birth profiles. This does not establish initial-condition independence for every parameter regime.

### Refinement and accuracy

At fixed dt=0.00625 min, halving the spatial cell width from 1.5625 to 0.78125 kb changes the contrast from 0.69882 to 0.70421 pp for retention and from 0.83221 to 0.84044 pp for association: approximately 0.77% and 0.99%, relative to the coarser result. Halving the time step at 1,280 cells changes the contrasts by approximately 0.43% and 0.50%. These are empirical refinement differences, not certified errors. Some spatial dependence remains; the channel difference of 0.13624 pp is substantially larger than the last refinement changes.

The largest protein-accounting residual over the additional fine-grid and rate-scale cases is below 5e-13 normalised units. The largest checked load-ledger residual is below 6e-12 load-kb. Load transferred out of the parent interval is still a ledger: daughter-DNA topology and precatenation remain unresolved.

## Exchange rate and inherited background

Multiplying both basal rates by a common factor leaves the equilibrium affinity unchanged. We evaluated factors 0.1, 1, 10 and 100 at 320 cells, together with a no-recognition baseline for **each factor**. This subtraction matters: the slow-exchange baseline itself has a 1.77348-pp near/far occupancy contrast due to history and replication, whereas the factor-one baseline has 0.02544 pp. Comparing raw contrasts alone would mix recognition with that inherited background.

The additional contrast from recognition, after this matched subtraction, is approximately:

| Common rate factor | Retention route | Association route |
|---:|---:|---:|
| 0.1 | 0.07794 pp | 0.27467 pp |
| 1 | 0.65094 pp | 0.77085 pp |
| 10 | 3.57146 pp | 4.26189 pp |
| 100 | 7.97624 pp | 8.37084 pp |

This is an exploratory, finite-rate/grid comparison. It is not a universal monotonicity theorem or a calibration to washout times. In particular, none of these rates was set equal to the 110-minute FRAP estimate.

## What this adds to the project and talk

The retained source-profile and figure reproductions establish what must be explained. This extension adds a controlled challenge to the molecular interpretation: **a preference for stressed DNA does not identify the recruitment kinetics**. It also gives a concrete discriminating assay: record the approach to binding during a controlled finite exposure, not only the eventual binding level. If free concentration and the relevant imposed state are fixed, measuring both the limiting occupancy and relaxation rate gives \(k_+c=\lambda\theta_\infty\) and \(k_-=\lambda(1-\theta_\infty)\) within the two-state model. In a cell, the free pool and active turnover must also be measured or modelled; a mechanical proxy alone is not a direct bound-protein measurement.

For the eight-minute talk, this can support one model/control slide after a source reproduction. It should not replace the chromosome-distance question or generate a new eight-slide theory detour. The code preserves every previous branch and changes no source data or earlier mechanical assumptions.

## Execution and unfinished obligations

Executed: 27 new tests; 31 retained kinetic/robustness tests; 10 retained source-profile tests (**68 passes**); six channel/feedback cases, six common-birth interventions, 16 independent time/space refinements, eight exchange cases and four matched no-recognition controls. The full repository and hosted CI were not verified. Detailed logs, parameters and hashes accompany the code.

The original HDF5 could not be downloaded in this round (the connector rejects binary output; direct access also failed). No new source-data fit, full MaxEnt inference, wet-lab validation, whole-chromosome MD, explicit twist-writhe dynamics or new-paper novelty claim is made. Geometry coupling, the fate of transferred load and uncertainty in the inferred structural profiles remain the main open steps.
