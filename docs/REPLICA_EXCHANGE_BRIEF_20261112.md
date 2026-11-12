# Confirmed experiment: an equal-budget exchange-sampler comparison

12 November 2026. **Confirmed by the user:** "Approve the bounded comparison".
**Executed:** see the [completed results](REPLICA_EXCHANGE_RESULTS_20261112.md).
Both fixed budgets completed; neither sampler passed the predeclared gates.
This changes the
sampling algorithm, so the user's supplied AGENTS.md research checkpoint
applies before major implementation or production. The completed
[fixed-kernel follow-up](PROGRESS_20261112.md) remains a separate result.

## Question, deliverables and acceptable outcomes

Can Hamiltonian replica exchange improve global-size sampling of the
96-vertex baseline at a matched crankshaft-proposal budget, while retaining
its original equilibrium target and topology constraints?

Deliver explicit transition/measure derivation and numerical tests, source
snapshots, all chain/target-slot histories, exchange/round-trip counts,
wall time, diagnostics for all five existing observables and ESS per wall
second. A failed comparison or no detectable improvement is an acceptable
result. Neither passing diagnostics nor improved efficiency establishes
ergodicity, a continuum limit or a biological GapR mechanism.

## Fixed model and two genuinely different methods

Use the existing `L=1`, 96-vertex equilateral, same-component closed polygon,
radius `0.0015 L`, `A/L=0.1`, `C/L=0.2`, integer actual linking `N=2` and
product bond-direction measure conditioned on closure. Physical target is
natural shift zero. No confinement, binding, enzyme, SMC or changed bending
calibration is added.

1. **Plain reference:** four independent fixed-target chains with the
   present topology-screened crankshaft mixture and recording convention.
2. **Exchange candidate:** four independent ensembles, each containing five
   auxiliary Hamiltonian slots. All have the same geometry support and
   actual `N=2`; prescribed natural shifts are `[0,.5,1,1.5,2]` turns.
   Only slot 0 estimates the physical baseline. Auxiliary shifts are a
   numerical mixing device, not protein binding dynamics or linking creation.

Start each reference/ensemble from the corresponding authenticated final
baseline polygon. Within an ensemble, cloned initial slot geometries are
not independent replicas for inference. Declare new independent proposal
and swap RNG streams before execution; retain their seeds. Four independent
target-slot histories, not twenty auxiliary slots, enter Rhat/ESS.

## Transition rule and proof obligations

Write dimensionless Hamiltonian `U_r(X)=E_r(X)/kBT`. The proposed joint target
is the product of the five declared fixed-slot Boltzmann distributions under
the same supported configuration measure. A symmetric neighbour-pair
exchange of `X_r,X_s` uses

```text
alpha = min(1, exp[-U_r(X_s)-U_s(X_r)+U_r(X_r)+U_s(X_s)])
```

Attempt swaps after each 100 local proposals per slot, using a random
odd/even set of disjoint neighbour pairs. Record on a fixed 50-proposal
grid after all updates due at that index; include rejected moves and swaps.
Track walker identities separately from Hamiltonian slots. A swap is an
extended-ensemble Monte Carlo operation, not a claimed physical interpolation
or a biological-time step. Every stored polygon must remain valid and in
the declared component; all local moves keep the continuous-sweep screen.

Validate the swap ratio/product stationary measure on an independently
enumerated finite-state toy model and through an independent energy route.
Test identical-Hamiltonian acceptance, forbidden/invalid geometry, and the
zero-swap reduction to the original local kernel with separate RNG streams.
Each component kernel must preserve its declared measure. Do not infer
reversibility of an arbitrary composition merely because its components are
reversible; prove the invariant target for the schedule actually implemented.

Method precedent is [Hukushima and Nemoto (1996)](https://doi.org/10.1143/JPSJ.65.1604),
whose [primary preprint, section II](https://arxiv.org/pdf/cond-mat/9512035)
defines a product ensemble and configuration exchanges at different
temperatures. The proposed natural-shift Hamiltonian ladder is our
adaptation, to be validated for this model; that paper does not validate a
DNA implementation or guarantee faster mixing here.

## Equal proposed work and analysis

Per independent plain chain, discard 25,000 warmup proposals and retain
100,000. Per independent exchange ensemble, discard 5000 proposals in each
of five slots, then retain 20,000 per slot. Each method thus uses **500,000
total local proposals** across its four independent units, including warmup.
Counts must be fixed before inspecting its outcome. Exchange overhead means
equal proposals are not equal CPU time; report both, including ESS/second.

At stride 50 the plain chains have 2000 retained draws each; target exchange
slots have 400 each. Do not truncate or invent draws to match them. Compare
all five scalar diagnostics under the existing `Rhat <=1.01`, bulk/tail
ESS >=400 and no-stuck-half criteria. Report failures rather than treating a
short candidate as an equilibrium sample. Record all final states and
regular snapshots for the archived independent geometry/energy auditor.

Use the existing rank/folded methods and documented MCSE assumptions;
[Vehtari et al.](https://doi.org/10.1214/20-BA1221) motivate checking scale and
tail mixing as well as means. Shared starting polygons across methods are
not independent biological replicates. Efficiency estimates and mean
agreement are descriptive unless their sampling assumptions hold; there
is no ground-truth equilibrium mean supplied by the failed baseline.

## Compute, stopping and non-goals

First run implementation checks and a short measured pilot. On the current
cost scale each method projects about six minutes conservatively. Require
its measured conservative projection to fit below 520 s before production;
otherwise stop and revise the cost brief. Each production block has a hard
**600-second cap and at most four CPU workers**: at most two such blocks,
one per method. Preserve incomplete results. No GPU, cluster submission,
paid compute, production chromosome ensemble or molecular calibration.

The first milestone is correctness of the new sampler, followed by this
one bounded efficiency comparison. Do not adapt the ladder, stopping count,
thresholds or warmup after seeing the comparison. Any larger production or
changed Hamiltonian requires another concrete checkpoint. This comparison
does not supply a resolved-to-chromosome observation law or Wei Table S1.
