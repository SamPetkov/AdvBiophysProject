# Equal-budget Hamiltonian exchange: completed comparison

12 November 2026. The user confirmed the
[predeclared brief](REPLICA_EXCHANGE_BRIEF_20261112.md) with
**"Approve the bounded comparison"**. Both methods completed their fixed
budgets. **Neither passed the sampling gates. This five-slot exchange
ladder did not improve the measured baseline sampling efficiency at this
budget.** No longer run or retuned ladder was launched after that result.

## Evidence and scope

- [Native comparison receipt](../Supercoiling/results/exchange_comparison_20261112/comparison_receipt.json),
  including source digests and the two authenticated campaign receipts.
- [Full analysis and all-slot audit](../Supercoiling/results/exchange_comparison_analysis_20261112/summary.json).
- [Separate target-frame audit](../Supercoiling/results/exchange_comparison_target_audit_20261112.json).
- [Tests, exact summary replay and swap/observation joins](../Supercoiling/results/exchange_comparison_verification_20261112/verification.json).
- [Implementation](../Supercoiling/replica_exchange.py),
  [execution driver](../Supercoiling/run_replica_exchange_comparison.py),
  [analysis](../Supercoiling/analyze_replica_exchange.py) and
  [focused tests](../Supercoiling/test_replica_exchange.py).

This is an equilibrium-sampler control for a dimensionless closed rod. It
does not estimate a GapR effect or Harju's chromosome-distance statistic.
The earlier [500k-per-chain continuation](PROGRESS_20261112.md) is a
separate, longer retained history; the new histories are not appended to
it or counted as additional equilibrium replicates.

## Model, measure and transition argument

The state is a closed equilateral polygon with 96 vertices, contour
`L=1`, nonadjacent clearance greater than `2r`, and `r/L=0.0015`.
Use the product bond-direction sphere measure conditioned on closure,
fixed bond lengths and the noncrossing component reached from the circle.
This is the inherited reference measure; no equivalence to uniform
Cartesian constraint-surface measure is asserted. The invariant
observables are independent of rigid translation/rotation.

`A` and `C` are bending and torsional persistence lengths; `A/L=0.1`,
`C/L=0.2`. Actual ribbon linking is `N=2` turns. At Hamiltonian slot `s`,
the prescribed natural shift is `h_s` turns and `delta_s=N-h_s`.
Writing `W(X)` for signed writhe in turns, dimensionless energy is

```text
B(X) = A sum_i [1 - t_(i-1) dot t_i] / ell_bar_i
K    = 2*pi^2*C/L
U_s(X) = E_s(X)/kBT = B(X) + K [delta_s - W(X)]^2.
```

Here `t_i` is the unit bond tangent and
`ell_bar_i=(ell_(i-1)+ell_i)/2` is the mean adjacent bond length.

The fixed shifts are `[0, 0.5, 1, 1.5, 2]`, hence effective linking
`[2, 1.5, 1, 0.5, 0]`. Slot 0 is the physical baseline. All slots retain
actual `N=2`; changing a natural reference does not create linking.
The homogeneous, equilibrated twist reduction and bending discretisation
are unchanged. No finite-segment persistence correction is applied.

On common support with measure `mu`, define

```text
pi_s(dX) = Z_s^(-1) exp[-U_s(X)] mu(dX)
Pi(dX_0,...,dX_4) = product_s pi_s(dX_s).
```

A symmetric swap of neighbouring configurations `X_i,X_j` has log ratio

```text
log R = U_i(X_i) + U_j(X_j) - U_i(X_j) - U_j(X_i)
      = 2*K*(delta_i-delta_j)*(W(X_j)-W(X_i)),
alpha = min(1, exp(log R)).
```

The second identity assumes identical exact contour lengths and material
parameters. The implementation uses the four directly evaluated energies
with measured contour lengths; their stored identities are audited. The
exchange is an involution preserving the product reference measure. Thus
`Pi(X)*alpha(X,SX) = Pi(SX)*alpha(SX,X)` in exact arithmetic. Integrating
the auxiliary slots leaves precisely `pi_0` as the baseline marginal.
This establishes the exchange target, conditional on the declared measure
and inherited local kernels; it is not a proof of practical convergence.

For each slot, the unchanged local kernel uses state-independent arc
selection, symmetric rotation angles, and the symmetric continuous-sweep
screen before Metropolis acceptance. The reference measure is invariant
under rigid crankshaft rotations of an arc about its fixed endpoint chord;
these rotations preserve both bond lengths and the closure constraint.
Indeed, conditional on the complementary arc, the selected bond directions
have a fixed vector sum. Their conditional product measure is invariant
under rotations about that sum, giving a uniform orbit angle.
The sweep restriction is symmetric under reversal. Under these exact
geometric assumptions the local Metropolis kernel preserves `pi_s`.
Numerical screen/energy controls are inherited from the
[closed-domain work](../Supercoiling/CLOSED_DOMAIN.md).

A product of local updates therefore preserves `Pi`. Each disjoint
odd/even neighbour-swap round also preserves `Pi`, as does their
state-independent random mixture. The implemented composition of local
updates followed by swaps preserves `Pi`; **reversibility of that full
composition is not required or asserted**. Both the intermediate local
record at proposal 50 and the post-swap record at proposal 100 preserve
the same marginal if initialized at stationarity. Adequacy of the finite
warmup remains an empirical question.

The independently enumerated nine-state, two-slot test checks detailed
balance, composed stationarity and the correct marginal. Separate NumPy
rod energies check the ratio's sign and factors. Further tests cover
identical Hamiltonians, invalid support, exact zero-swap reduction,
post-swap recording, walker continuity, deadline checkpoints and archive
corruption. Finite fixtures do not establish rod ergodicity or formal
floating-point topology preservation.

The product-ensemble exchange construction follows the method of
[Hukushima and Nemoto (1996)](https://doi.org/10.1143/JPSJ.65.1604).
The natural-shift ladder is our adaptation; that reference does not
validate this DNA model or guarantee improved mixing.

## Fixed budgets and execution

Each method has four independent units. Each starts from the corresponding
authenticated endpoint of the earlier fine-baseline continuation. Within an
exchange unit, all five slots initially clone that endpoint. Only **four
slot-0 histories** enter inference. Twenty slot histories are not twenty
independent baseline chains. Methods share starts but have distinct RNG
streams; no independent-method confidence interval is inferred.

| Quantity | Plain | Exchange |
|---|---:|---:|
| Independent units | 4 chains | 4 ensembles |
| Slots per unit | 1 | 5 |
| Warmup proposals per slot | 25,000 | 5,000 |
| Retained proposals per slot | 100,000 | 20,000 |
| Aggregate warmup local proposals | 100,000 | 100,000 |
| Aggregate retained local proposals | 400,000 | 400,000 |
| Total local proposals | **500,000** | **500,000** |
| Retained target draws per unit, stride 50 | 2,000 | 400 |
| Campaign wall time, four CPU workers | **171.484 s** | **170.593 s** |

Each campaign stayed below its separate 600-second cap. Wall time includes
startup, compilation/cache loading, checkpoints and terminal checks.
The sum of per-worker sampling timers was 626.37 s for plain and 651.28 s
for exchange; these overlapping worker timers are **not CPU-time
measurements**. Sequential execution on one machine is not a repeated
timing benchmark. Equal local proposals exclude the extra exchange work;
wall time includes it. There is no physical time per proposal.

Proposal seeds are `202611120000+chain` for plain and
`202611121000+chain` for exchange, with `SeedSequence` child streams for
each slot and a separate swap stream. Swaps occur every 100 proposals per
slot using two disjoint neighbour pairs selected by random parity. All
observations include rejections and are recorded after updates due at that
index. No history was truncated to match draw counts.

Python 3.12.13, NumPy 2.3.5, Numba 0.68.1, SciPy 1.17.0 and Matplotlib
3.10.8 on Windows were used, with BLAS/OpenMP threads limited to one.
Pinned packages are in
[requirements-sampling.txt](../Supercoiling/requirements-sampling.txt).
The frozen generator source is in each campaign's `source_snapshot/`.
The receipt's `base_commit=e28bbdb` denotes the parent study lineage;
the sampler was implemented in `f556006` and its numeric archive fix in
`e2018c9`. Source SHA256s, rather than that parent commit alone, identify
the actual execution code.

## Diagnostics and observed efficiency

The original rule is unchanged: rank/folded split `Rhat <= 1.01`, bulk and
tail ESS each at least 400, and no stuck halves for **all five** observables.
The diagnostic conventions follow
[Vehtari et al.](https://doi.org/10.1214/20-BA1221).

| Observable | Plain Rhat | Exchange Rhat | Plain bulk ESS | Exchange bulk ESS | Plain tail ESS | Exchange tail ESS |
|---|---:|---:|---:|---:|---:|---:|
| Writhe | 1.00766 | 1.02421 | 265.4 | 84.2 | 457.8 | 250.6 |
| Total energy | 1.02633 | 1.06087 | 156.9 | 64.0 | 378.5 | 153.9 |
| Bending energy | 1.02728 | 1.05214 | 163.0 | 70.7 | 420.6 | 146.5 |
| Radius of gyration | 1.03864 | 1.13329 | 92.4 | 22.8 | 238.2 | 166.5 |
| Mean L/4 chord | 1.04376 | 1.09741 | 84.6 | 36.0 | 322.9 | 85.8 |

**All five complete gates fail for both methods.** No chain was classified
as stuck, but this does not excuse Rhat/ESS failures. The short new plain
run's failures do not erase the earlier longer study's better diagnostics.

| Observable | Plain bulk ESS / wall s | Exchange bulk ESS / wall s | Exchange / plain |
|---|---:|---:|---:|
| Writhe | 1.548 | 0.494 | 0.319 |
| Total energy | 0.915 | 0.375 | 0.410 |
| Bending energy | 0.951 | 0.414 | 0.436 |
| Radius of gyration | 0.539 | 0.134 | 0.248 |
| Mean L/4 chord | 0.493 | 0.211 | 0.428 |

These are **descriptive diagnostic estimates under failed gates**, not
precise asymptotic efficiency ratios. The comparison supplies no evidence
that this ladder solves the slow size mode at its approved budget. It does
not rule out every exchange ladder, longer run or different sampler.

![Matched-budget traces and diagnostics](../Supercoiling/results/exchange_comparison_analysis_20261112/exchange_comparison.png)

Descriptive means are `Rg/L=0.0952825` versus `0.1001145`, and mean
chord/L `0.1391183` versus `0.1436179`, for plain versus exchange. Their
differences are not interpretable equilibrium effects or biological
intervals. In particular, the auxiliary natural shifts are a numerical
device; this is not a preferred-twist treatment comparison.

## Exchange traffic and independent geometry audit

Production accepted **600 of 1600 swaps (37.5%)** across four ensembles:

| Neighbour slots | Attempts | Accepted | Acceptance |
|---|---:|---:|---:|
| 0–1 | 407 | 142 | 34.9% |
| 1–2 | 393 | 158 | 40.2% |
| 2–3 | 407 | 141 | 34.6% |
| 3–4 | 393 | 159 | 40.5% |

Acceptance alone did not ensure mixing. Production target-to-slot-4-to-target
walker round trips were **1, 1, 0, 0** by ensemble. This count starts its
journey tracking in production; warmup excursions are not counted as full
production trips. Walker locations are recorded at every observation and
each swap round is on that grid. This limited traffic is consistent with,
but does not prove the cause of, the failed target diagnostics.

The independent archived NumPy geometry route replayed **1000 saved slot
polygons**, including warmup and all auxiliary slots; scalar bounds were
checked on **20,000 all-slot rows**. Maximum observable errors were
`2.09e-14` turns in writhe, `1.42e-13 kBT` in total energy,
`1.14e-13 kBT` in bending, `4.17e-17 L` in radius of gyration and
`1.12e-16 L` in chord. Maximum bond drift was `2.33e-13 L`.
Minimum saved nonadjacent clearance exceeded `0.0030185 L`, above `2r`.

The independent target-only auditor separately passed all **480 retained
target polygons and 9600 target scalar rows**. The event audit checks the
energy identities, acceptance decisions, neighbour/parity schedule,
walker permutations and phase continuity. A separate join checks all
**2000 warmup-plus-production swap events** against their recorded
post-update writhe, bending and total energy. These checks audit saved
states and records; they do not independently reconstruct geometry at every
unsaved swap or local proposal.

## Pilot failure, correction and verification boundary

The first short pilot passed its cost projection but failed archive
authentication: `swap_accepted` used NumPy Boolean arrays, which the strict
historical numeric verifier rejects. That failed
[audit](../Supercoiling/results/exchange_pilot_target_audit_20261112.json)
and its raw
[pilot receipt](../Supercoiling/results/exchange_speed_pilot_20261112/comparison_receipt.json)
are retained. The storage field was changed to numeric `int8`; the sampling
rule was unchanged. A regression test protects the format.

The repeated
[numeric pilot](../Supercoiling/results/exchange_speed_pilot_numeric_20261112/comparison_receipt.json)
and its
[target-frame audit](../Supercoiling/results/exchange_pilot_numeric_target_audit_20261112.json)
passed before production. Conservative projections were 436.86 s and
420.16 s, below the 520-s go/no-go threshold. Each pilot comparison used
24,000 local proposals; neither supplies equilibrium inference.
The more extensive
[auxiliary/event pilot audit](../Supercoiling/results/exchange_pilot_full_audit_20261112/summary.json)
was developed alongside production, not claimed as a preproduction check.

Ten focused exchange tests pass with runtime warnings treated as errors.
The verification command exactly reproduces all scientific summary values
and authenticated-file ledgers, allowing only timestamp/input-location
metadata to vary. Existing earlier 79-test and historical-replay receipts
remain separate evidence. No new full-repository sweep or green hosted CI
is claimed.

## Reproduction and next scientific decision

For a read-only production-data replay (tests include small fixtures), use
the pinned sampling environment and a fresh output directory:

```bash
python -W error::RuntimeWarning Supercoiling/verify_replica_exchange_comparison.py --input Supercoiling/results/exchange_comparison_20261112 --analysis Supercoiling/results/exchange_comparison_analysis_20261112/summary.json --output .cache/exchange_verification_new
```

Exact summary replay has been checked in the recorded Windows environment.
On another platform, roundoff in the audit-error statistics may fail that
strict equality check even when geometric tolerances pass. Retain the
mismatch and run `analyze_replica_exchange.py` into a fresh directory for a
tolerance-based audit; do not rewrite the archived summary.

The archived production command, which **does launch new simulation** and
must use a new output path, is:

```bash
python Supercoiling/run_replica_exchange_comparison.py --parent Supercoiling/results/sampling_extension_n96_baseline_20261112 --output .cache/exchange_production_new --cost-gate Supercoiling/results/exchange_speed_pilot_numeric_20261112/comparison_receipt.json
```

This approved comparison is complete. The next useful mathematical targets
are specified in the updated
[agent handoff](../MATH_AGENT_HANDOFF_20261112.md): derive a justified global
proposal or an explicit conditional observation law, while retaining
independent mesh and chromosome-relaxation checks. No retuned ladder,
larger simulation, molecular calibration or chromosome coupling has been
silently started. Those require a new concrete research brief under the
user's AGENTS.md checkpoint.
