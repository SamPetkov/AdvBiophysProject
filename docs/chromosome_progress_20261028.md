# Chromosome replication: source robustness and a kinetic recruitment test

28 October 2026. Repository baseline: `eb112cc66e94eab24ea9b0202f7410a346685416`.

## Scientific question

Can replication-driven protein redistribution and topology-sensitive interactions explain the spatial chromosome response inferred by Harju et al., without assigning a target deformation profile?

This update advances two connected tasks: an adversarial check of the inferred structural target and a finite-pool kinetic model of recruitment. It does not fit protein occupancy to chromosome strain, identify the biological mechanism, or rerun the full MaxEnt inference. Earlier DNA-crosslink and mechanical alternatives remain conditional comparators.

## 1. The structural target is not equally robust at every time

The source observable is the relative change in mean Euclidean distance between genomic endpoints, Harju main text Eqs. (3)-(4). Here the endpoints remain 40 kb apart. We separately vary the genomic windows over which that local statistic is averaged.

Inputs are recovered exports of the authors' inferred-model means, retained in `analysis/chromosome_profile_audit/inputs/fork_profiles.csv`. SHA-256: `68ca5ccb92afdff63f71328e6b7b40d4332d8fbd529d08a0be02e66318b1f0c8`. This is not a newly authenticated HDF5, raw Hi-C or independent cell trajectories. No source values are changed.

For an ahead window N and more distant window F define

\[
\Delta(N,F,t)=100\,[\operatorname{mean}_{d\in N} E(d,t)-\operatorname{mean}_{d\in F} E(d,t)].
\]

Negative values mean stronger near-fork compression. The nominal windows remain 30–100 and 200–300 kb. We also examine the declared Cartesian product of near-window starts 30/40/50/60, ends 80/100/120/140, far-window starts 160/180/200/220/240, ends 280/300/320/350 kb, and fork shifts −20/−10/0/10/20 kb. These are exploratory choices, not estimated measurement uncertainty.

### Stronger exclusion rule

Every 40-kb segment must be wholly ahead of **both** the nominal and shifted fork and fit within the assigned half of the unreplicated interval. The previous nominal-window shift check allowed some segments to cross the nominal fork after a negative shift. Twelve of those thirty old sensitivity comparisons are now excluded; the eighteen retained comparisons remain negative. The six unshifted nominal values are unchanged. No truncated window is silently used.

| Time, arm | Nominal contrast (percentage points) | Range over admissible choices | Negative / admissible choices |
|---|---:|---:|---:|
| 10 min, right | +3.864 | +0.759 to +6.060 | 0 / 1360 |
| 10 min, left | +3.212 | +1.477 to +5.929 | 0 / 1360 |
| 30 min, right | −1.029 | −1.652 to +0.461 | 1115 / 1360 |
| 30 min, left | −3.318 | −4.735 to −0.494 | 1360 / 1360 |
| 45 min, right | −7.384 | −8.433 to −1.594 | 1360 / 1360 |
| 45 min, left | −3.735 | −7.363 to −1.055 | 1360 / 1360 |
| 60 min, right | −6.599 | −8.108 to −2.397 | 1360 / 1360 |
| 60 min, left | −3.192 | −4.927 to −1.830 | 1360 / 1360 |

At 75 minutes the unreplicated interval is too short; all these comparisons are excluded. At 30–60 minutes, 7915 of 8160 admissible choices are negative; all 245 counterexamples are on the right arm at 30 minutes. **These counts quantify specification sensitivity, not biological confidence, statistical significance or independent replication.** The 45–60-minute contrast is the more robust current target within this grid. Full choices, including exclusions, are exported by the code.

This remains consistent with the source's qualitative ahead compression, but adds a more demanding spatial comparison. Harju's SI §7.2 already varies ahead averaging lengths and notes increasing scatter; the present check is not claimed as the first consideration of averaging scale.

## 2. Replace an imposed preference with explicit binding kinetics

The last allocation experiment prescribed a near-fork affinity profile. The present model instead evolves a local effective load and lets it influence binding. It is a reduced, conditional model, not a simulation of twist and writhe.

Let B_i be bound protein **count across all existing copies** of bin i, C_i its binding capacity, F the well-mixed free pool, and V(t) cell volume in units of birth volume. Between replication events,

\[
R_i=k_{on}\frac{F}{V}\,a(s_i)(C_i-B_i)-k_{off}B_i,
\quad \dot B_i=R_i,\quad \dot F=P-\sum_iR_i.
\]

Thus \(F+\sum_iB_i=N_{birth}+Pt\). Saturation is explicit, and a dimensionless occupancy is \(\theta_i=B_i/C_i\). A constant synthesis rate \(P=N_{birth}/T\) doubles total protein over a full cell cycle. The model volume is \(V=2^{t/T}\).

Fork passage performs the count-conserving event

\[
C_i^+=2C_i^-,\qquad B_i^+=(1-\epsilon)B_i^-,\qquad F^+=F^-+\epsilon B_i^-.
\]

At division B and F are halved and capacity returns to one copy. Complete cycles are iterated to a periodic birth state before recording the displayed cycle. This retains replication history but differs from Arias-Cartin's unsaturated instantaneous-rebinding limit: finite rates, a free pool and saturation are explicit extensions.

### Implicit binding update

Given F' the backward-Euler update is

\[
B_i' = \frac{B_i+\Delta t k_{on}a_i F'C_i/V}
 {1+\Delta t k_{off}+\Delta t k_{on}a_iF'/V}.
\]

Solve \(F'+\sum_i B_i'=F+\sum_iB_i+P\Delta t\). Its left side is strictly increasing because each B_i' is nondecreasing in F' and the F' term has derivative one. At zero it does not exceed the target; at the target it is at least the target. The unique root therefore gives nonnegative free count and \(0\le B_i'\le C_i\), with no post-hoc clipping or normalisation. A small-step comparison with independent ODE integration is included.

A useful limiting control is exact: with no free protein, no dissociation and no synthesis, increasing affinity alone does not redistribute an already bound pool. This is one reason the preceding instantaneous allocation was not a kinetic mechanism.

### Load dynamics and feedback

On the unreplicated part of one arm,

\[
\partial_t s = D_s\partial_x^2s-[k_0+k_G\theta(x,t)]s,
\qquad J=qv_f\text{ injected at the moving fork}.
\]

The discrete source is an influx into the first unreplicated cell, with reflecting finite-volume diffusion boundaries. Binding uses the bounded, illustrative law

\[
a(s)=1+g\frac{s}{s_{1/2}+s}.
\]

Guo supports topology-sensitive binding and stimulation of load-removing topoisomerases; it does not supply this functional law or its coefficients. There is no chromosome mechanical readout in this module.

When a cell is replicated, its load leaves the parent-domain calculation and is recorded as **transferred**, rather than silently removed. The numerical ledger is

\[
Q_{remaining}+Q_{removed}+Q_{transferred}=Q_{injected}.
\]

The fate of that transferred load on daughters is not modelled. This ledger does not establish conservation of DNA linking number. Signed baseline supercoiling, twist/writhe partition, precatenanes, transcription and fork stalling are not resolved.

A nonlocal-transport control adds \(h(\bar s-s)\), integrated exactly. It conserves integrated load and deliberately represents an extreme well-mixed relocation process, not a calibrated plectoneme hopping kernel. van Loenhout motivates testing a nonlocal alternative, not using our h as a measured rate.

## 3. Executed kinetic results

Parameters are fully declared in `kinetics.Parameters`. The standard example uses a 2000-kb arm, imposed speed 25 kb/min, 80 cells, time step 0.025 min, and reduced protein-count units. Rates, capacity, affinity and load scale are illustrative. They are not inferred from the source structural curves or identified with assay-derived rate constants.

At 45 minutes after initiation, the near-minus-far **occupancy** contrast is:

| Control | Contrast (occupancy percentage points) |
|---|---:|
| Replication and binding alone | +0.0259 |
| Load present, recognition disabled | +0.0259 |
| Recognition, removal feedback disabled | +1.2769 |
| Recognition plus removal feedback | +0.7332 |
| Same coupling plus nonlocal transport | +0.3587 |
| Both on/off rates multiplied by 10 | +3.9507 |

These are not predicted extension percentages. The first two give identical protein dynamics, as required when load does not influence recognition. Faster exchange changes both on and off rates while preserving their ratio; the result demonstrates kinetic dependence, not a quantitative prediction for competitor-DNA experiments.

The nine-case gain/removal grid has gain 0/3/6 and feedback 0/0.4/0.8. Increasing feedback reduces the local occupancy contrast in the tested nonzero-gain examples. This is not a global monotonicity theorem.

At the default parameters the warm-up converges in three generations, with a birth-occupancy difference about 7e-9; the stopping criterion is 2e-6. Across the six examples the protein accounting error is below 4e-14 reduced units and the load-ledger error below 1.3e-12. In the coupled example, roughly 10.94 of 40 injected load units are removed and 29.06 are transferred out of the parent domain. The large transferred fraction makes daughter-load dynamics a material missing piece, not a small technical correction.

## 4. Refinement is separated from conservation

At 45 minutes, refining the time step at 80 cells gives occupancy contrasts 0.81968 (0.2 min), 0.73317 (0.025), 0.72683 (0.0125), 0.72366 (0.00625). Holding the 0.025-min step fixed and increasing cells gives 0.73317 (80), 0.77184 (160), 0.80399 (320); the 320-cell result is 0.79629 at step 0.0125.

The sign and control ordering survive these checks, but the amplitude is still spatially sensitive. Simultaneous co-refinement can accidentally cancel errors, so it is not used to claim a sub-percent converged prediction. The present result is qualitative mechanism feasibility with numerical uncertainty reported, not a calibrated quantitative explanation.

Thirty-one new tests and ten retained source-profile tests pass locally. These are not a full repository test run, hosted CI, an experimental validation or a novelty certification.

## 5. Evidence-to-assumption ledger

| Source evidence | What it motivates | What remains our assumption |
|---|---|---|
| Arias-Cartin Fig. 8 and Methods: eviction, uniform rebinding over DNA copies, synthesis and inherited profiles | Count-aware replication baseline and multicycle initialisation | Saturation, finite rates, volume law and one-arm symmetry |
| Guo Fig. 7/S7: GapR promotes positive-supercoil removal by type-II topoisomerases | Recognition/removal feedback | Scalar load, saturating affinity, local removal law, imposed fork speed |
| Wei Methods/Fig. 6: buffer wash and competing-DNA transfer differ | Exchange-rate sensitivity | An in-vivo exchange law or numerical rate; neither is inferred here |
| van Loenhout Figs. 3–4: continuous diffusion and hopping are distinct processes | Local versus nonlocal transport control | Uniform relocation kernel and its rate; not the measured diffusion of twist |
| Harju Eq. (3)-(4), Fig. 4 and SI §§7.1–7.3 | Exact structural statistic and source-profile target | Any occupancy/load-to-geometry law; none has been fitted here |

## 6. Whole-project status and useful next decisions

| Direction | Current status | Next defensible decision |
|---|---|---|
| Source-statistic reproduction | Earlier 58-entry and figure-level reproductions retained; profile robustness extended here | Reconcile original HDF5/version and test other scales without conflating them with averaging windows |
| NAP redistribution/topological coupling | Finite-pool event-driven kinetic pilot executed here | Resolve parent-to-daughter load transfer; constrain exchange and source laws before a structural fit |
| DNA mechanics and crosslinks | Earlier WLC, vector observation and conditional-crosslink controls retained, not rerun here | Compare protein-specific actions on a common geometry and observable; do not equate GapR with a generic crosslink |
| Alternative transmitted-force mechanism | Analytical null and its counterexamples retained | Restrict physically admissible sources/boundaries; geometry alone cannot distinguish arbitrary force from preferred-strain changes |
| Inference/MaxEnt robustness | Prior mathematical diagnostics retained, no chromosome-ensemble bounds | Obtain actual configuration samples and resolve orientation/constraint uncertainty |
| Signed topology and nonlocal transport | Nonlocal sensitivity run here; no signed twist–writhe dynamics | Make source, boundary and topoisomerase accounting physically explicit |
| Genomic/transcriptional heterogeneity | No new association analysis | Acquire matched annotation and condition-specific data, then control replication age and overlapping windows |
| Global segregation and MD | No new whole-chromosome MD | Add only a targeted simulation that distinguishes specified mechanisms using the same statistic |
| Presentation | Existing dark deck retained; stale uniqueness claims corrected separately | Explain source (~1 min), one reproduction, one tested extension and the failed/untested prediction |

An eight-minute talk does not require presenting every branch. The current substantial story is a source reproduction, a robust spatial target, and a conservative kinetic extension whose success is occupancy localisation and whose unresolved step is chromosome geometry. Its biological relevance must not be overstated. No reply-to-collaborator material belongs in the scientific deck.

## References and source versions

1. Harju et al., *Learning the dynamic organization of a replicating bacterial chromosome from time-course Hi-C data*. DOI 10.1101/2025.04.03.647011. Analysis remains grounded in the supplied 8 April 2025 main PDF plus supplied SI. The linked revised version is not newly reconciled here.
2. Arias-Cartin et al., *Replication fork passage drives asymmetric dynamics of a critical nucleoid-associated protein in Caulobacter*. EMBO J. DOI 10.15252/embj.201695513. Fig. 8; Model simulations.
3. Guo et al., *A bacterial chromosome structuring protein binds overtwisted DNA to stimulate type II topoisomerases and enable DNA replication*. Cell (2018). DOI 10.1016/j.cell.2018.08.029. Figs. 5–7, S7, STAR Methods.
4. Wei et al., *GapR stiffens AT-rich and overtwisted DNA leading to differential effects on transcription based on gene context*. NAR (2026). DOI 10.1093/nar/gkag729. Methods and Figs. 3, 6–7. Assay measurements are not cellular rebinding rates.
5. van Loenhout et al., *Dynamics of DNA Supercoils*. Science (2012). DOI 10.1126/science.1225810. Figs. 3–4; main text. Its 21-kb tensioned-DNA measurements do not calibrate genomic stress transport in a chromosome.

Source-derived statements above are distinct from new derivations and illustrative numerical calculations. No third-party PDFs are redistributed or relicensed in this update.
