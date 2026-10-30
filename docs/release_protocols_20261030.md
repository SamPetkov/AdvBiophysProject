# Which recovery measurement distinguishes the kinetic routes?

30 October 2026. Extension of `analysis/kinetic_channels`, baseline commit
`005622e9a78e0a749899d2949700ba6eec167d6a`. The spatial chromosome model and its
parameters are unchanged. These are synthetic measurement-design controls,
not a new fit to Harju, an in-vivo GapR calibration or explicit DNA topology.

## Source-derived distinction

Wei et al. [1], Methods (printed pp. 3–4) and Fig. 6, remove protein from the
solution in washout experiments; the magnetic-tweezer procedure subsequently
measures tether behaviour at specified linking numbers and tensions. Their
comparison of binding at different linking numbers uses separate loading and
washout stages. Neither procedure is the ideal operation “instantaneously
return the affinity factor to one while retaining free protein” used in our
previous illustrative recovery plot. A protein-free sink is also different from
setting the initial free pool to zero in a closed chamber: proteins that detach
can rebind in the latter.

Their BLI measurements show a stronger signal loss with competing DNA than in
buffer alone [1, Fig. 6d]. The present model has no facilitated-exchange state
or competitor law; it must not reinterpret either endpoint as a measured
intrinsic rate. Guo et al. [2] motivate recognition of overtwisted DNA and
GapR–topoisomerase coupling, not the numerical affinity gain used here.
Arias-Cartin's 110-minute FRAP estimate [3, Fig. 7] is not used as a binding
rate. This is a clarification of **our experimental proposal**, not a claim that
these authors confused their protocols.

## 1. Exact ambiguity survives a finite pool

Let B_i be bound counts, C_i site capacities, F the free count and V volume:

$$\dot B_i=k_+q_\alpha a^\alpha(F/V)(C_i-B_i)
-k_-q_\alpha a^{\alpha-1}B_i,\qquad F+\sum_iB_i=N.$$

Assume a common known affinity factor a=A>1 during a plateau. Choose

$$q_\alpha=A^{1-\alpha}.$$

Then the **two effective microscopic rates**, not merely their ratio, are
identical for every alpha:

$$q_\alpha k_+A^\alpha=k_+A,\qquad
q_\alpha k_-A^{\alpha-1}=k_-.$$

Consequently all bound populations and the depleted free pool follow the same
trajectory from the same state. This is exact even though finite-pool recovery
is nonlinear. The basal ratio k_-/k_+ and therefore the pre-pulse equilibrium
also agree; the unknown basal time scale is what changes between candidates.
No parameter was fitted to experimental data.

This theorem requires the affected populations to share the same factor A.
An unperturbed background has a=1 and different rate multipliers, so it can
break exact matching by exchanging proteins with the common pool (section 4).
It is not a general non-identifiability theorem for the full spatial fork model.

## 2. Three interventions are not interchangeable

| Intervention at pulse end | Affinity after switch | Free protein | Prediction for matched homogeneous candidates |
|---|---|---|---|
| Stop protein supply by ideal washout | Remains A | Removed; detached protein exported | **Identical entire washout trace** |
| Reset the affinity | Returns to 1 | Retained in a finite pool | Curves can separate |
| Washout and affinity reset | Returns to 1 | Removed; detached protein exported | Curves can separate |

For fixed-A washout, each bound population obeys

$$B_i(T+u)=B_i(T)e^{-k_-u},$$

independent of alpha. Measuring this common effective off rate supplies no
independent basal-rate information. Even with a heterogeneous background,
normalized target-site survival is identical when target rates were matched.

After a closed-pool affinity reset, all rates are instead multiplied by
q_alpha. Therefore recovery is exactly time-rescaled within the homogeneous
model: B_alpha(T+u)=B_reference(T+q_alpha u). The clamped-concentration inverse
formula in `observation_design.py` must **not** be applied to this nonlinear
finite-pool trace. The implementation evolves the free pool explicitly.

## 3. Executed finite-pool control

Unit total capacity, V=1, initial occupancy 1/3, initial free/bound ratio 1,
k_-=0.03/min, and k_+ chosen to make that initial state an equilibrium. The
hypothetical common affinity factor is A=7 for four minutes. There is no DNA
replication, synthesis or growth during this isolated assay control. All routes
reach occupancy 0.4706928 at switch time. They would reach 0.5501407 under a
long sustained exposure, not the clamped-reservoir value 7/9.

| Protocol | Largest alpha=0 versus alpha=1 difference (percentage points) |
|---|---:|
| Sustained affinity | 0 (exact) |
| Protein washout with unchanged affinity | 0 (exact) |
| Affinity reset, finite pool retained | 8.6406 |
| Washout and affinity reset | 29.1703 |
| Affinity decays to baseline over 2 min; pool retained | 7.7891 |

Nonzero values are maxima over the declared 0.1-minute grid on [0,40] min,
not biological effect sizes or optimised experiment durations. The combined
protocol changes two inputs and is not preferable merely because this
illustrative difference is larger.

The affinity-decay control uses a(t)=1+(A-1) exp[-(t-T)/tau_a]. For tau_a=100
min the maximum difference within this window is only 0.08695 percentage
points and occurs at its boundary. Stopping the load-generating process does
not establish an instantaneous affinity reset. An independent record of the
perturbation history is essential for interpretation.

## 4. Heterogeneous-background stress test

Twenty declared cases vary the perturbed-site fraction (5%,25%,50%,100%) and
initial free/bound ratio (0.1,0.3,1,3,10). The same analytic target-rate matching
is used in every case; no additional fit hides the background differences.
For 100% perturbed sites the rise is identical at all five pool ratios. With
an unperturbed background, its response can change the free pool and break the
match. In the tested grid the largest rising-phase difference is 3.7730
occupancy percentage points; for 25% perturbed sites and free/bound ratio 1 it
is 0.15583 points. These examples do not show that real chromosome data can or
cannot resolve the mechanism: no measurement-noise or detection model is fitted.

This is why the finite-pool homogeneous theorem and the spatial moving-fork
model must remain separate claims. Both are useful; neither substitutes for the
other.

## 5. Code and checks

`release_protocols.py` adds explicit interventions to the existing kinetic
module. Bound counts, free protein and exported protein are integrated together.
Washout adds the removed initial free pool to the export ledger, then exports
all detached proteins. No silent clipping or loss of protein is used. The on
and off phases are integrated separately so the discontinuity is hit exactly.

Checks include an independently derived closed-pool Riccati solution, exact
washout exponentials, rate matching, time rescaling, a heterogeneous-background
counterexample, a Radau versus DOP853 comparison, and convergence of the retained
implicit binding step. Across eight independent integrator comparisons, the
largest occupancy difference is 1.93e-9. The maximum relative budget error in
the declared production comparisons is 4.55e-16 (rounded upper value).

**113 local tests pass with RuntimeWarnings as errors:** 22 new protocol tests,
50 retained channel/reliability tests, 31 retained progress tests and ten
retained profile tests. This is not a full repository test or hosted CI claim.
The new work does not rerun the 2,560-cell fork simulations, full MaxEnt,
whole-chromosome MD or experimental kinetics.

Commands from the repository root:

```sh
python -m unittest discover -s analysis/kinetic_channels -p 'test*.py' -v
python analysis/kinetic_channels/run_release_protocols.py
python analysis/kinetic_channels/make_release_figures.py
```

## 6. Presentation decision

Keep the existing scientific question and eight-minute allocation: approximately
one minute on Harju, then reproduction, conservative recruitment, and one
measurement-design result. On the experimental-design slide, say **controlled
affinity reset**, not generic “release” or “washout.” Use the finite-pool reset
figure as the main visual and unchanged-affinity washout as the counterexample.
The useful message is: a time trace identifies a mechanism only together with
the intervention that produced it. Do not add these controls as a new separate
main-story branch.

The source-derived structural reproduction remains central. These equations
predict occupancy, not Harju's mean Euclidean segment distance [4]. The
mechanical observation map and spatial biological validation remain unresolved.
The original public HDF5 download was attempted again but failed (connector
binary rejection and unavailable network resolution); no newly acquired source
profile or HDF5 authentication is claimed.

## References

1. Wei et al. (2026), *GapR stiffens AT-rich and overtwisted DNA leading to
   differential effects on transcription based on gene context*, NAR 54,
   gkag729. DOI 10.1093/nar/gkag729. Supplied main PDF, pp. 3–4 (protocols),
   pp. 11–13 (kinetic limits and Fig. 6). Supplementary workbook is not re-fitted
   in this update.
2. Guo et al. (2018), *A bacterial chromosome structuring protein binds
   overtwisted DNA to stimulate type II topoisomerases and enable DNA
   replication*. DOI 10.1016/j.cell.2018.08.029. Source of biological motivation,
   not this rate family or gain.
3. Arias-Cartin et al. (2017), *Replication fork passage drives asymmetric
   dynamics of a critical nucleoid-associated protein in Caulobacter*. DOI
   10.15252/embj.201695513. Fig. 7 and slow spontaneous dissociation discussion.
4. Harju et al., DOI 10.1101/2025.04.03.647011, supplied 8 April 2025 main paper,
   Eqs. 3–4 and Fig. 4; supplied supplement section 7. No reconciliation of the
   linked later version is claimed here.
