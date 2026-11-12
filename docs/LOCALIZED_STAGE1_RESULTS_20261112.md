# Localized stiffness / torque relaxation: Stage 1 completed

12 November 2026. The user confirmed the
[implementation/pilot brief](LOCALIZED_SUPERCOILING_BRIEF_20261112.md) with
"Go on". The separate prototype and bounded execution pilot are complete.
**43 tests pass; all eight cases complete 200 proposals each; independent
energy replay agrees with the saved states and counters.** This validates
implementation/execution. It does not estimate an equilibrium material
effect or establish the biological supercoiling hypothesis.

[Stage receipt and exact commands](../Supercoiling/results/localized_stage1_20261112/receipt.json) ·
[pilot/source/input receipts](../Supercoiling/results/localized_stage1_20261112/pilot/receipt.json) ·
[independent replay](../Supercoiling/results/localized_stage1_20261112/verification.json) ·
[cost projection](../Supercoiling/results/localized_stage1_20261112/cost_projection.json).

Implementation was frozen at `9b9429f191380bc73db46ae8e22a934d039a7a10`
before the formal validation/pilot run. Historical source kernels, parent
arrays and previous numerical results were not modified.

## Governing model and measure

The state is the inherited equilateral closed polygon with `L=1`, 48 or
96 vertices, nonadjacent clearance greater than `2r`, `r=.0015 L`, and the
same noncrossing component reached from the circle. The reference measure
is product bond-direction sphere measure conditioned on closure/fixed
bonds. This is not a claim about uniform Cartesian constraint-surface
measure, smooth tube thickness or molecularly calibrated chromosome beads.

Let edge persistence lengths be `A_i,C_i>0`, edge lengths `ell_i` and unit
tangents `t_i`. Vertex bending uses the predeclared interface convention:

```text
Abar_i = (A_(i-1)+A_i)/2
ellbar_i = (ell_(i-1)+ell_i)/2
U_b = sum_i Abar_i*(1-t_(i-1) dot t_i)/ellbar_i.
```

For prescribed natural edge angles `theta0_i` (radians), define
`H=sum theta0_i/(2*pi)` turns and dimensionless compliance `S=sum ell_i/C_i`.
At fixed actual linking `N`, the fast-equilibrated Gaussian twist reduction is

```text
U_tw = 2*pi^2*(N-Wr-H)^2/S
tau/kBT = 2*pi*(N-Wr-H)/S.
```

The independent constrained-quadratic calculation, derivative test and
equal-H/S control validate the signs/factors under this declared model.
Fixed material Gaussian determinant terms are shape-independent for fixed
bonds. Fluctuating binding states, anisotropic/frame-dependent bending and
twist–bend coupling would require further terms and are absent here.

For `actual_link=None`, the global twist constraint is released. The
shape-dependent minimized twist term and torque are zero, while **physical
C remains positive**. This branch is distinct from `N-H=0`, which still
penalizes nonzero writhe. Writhe remains a geometric diagnostic in both
branches. No biological time is assigned to a proposal.

The four conditions at each mesh are bare-fixed, patch-fixed, bare-relaxed,
patch-relaxed. Bare `A=.1 L`, `C=.2 L`, `H=0`; fixed-link uses `N=2`.
The fixed material-coordinate patch covers edges `[0,n/4)` and multiplies
only A by `1.6626188030963334`. This is the archived listed-mean bending
ratio at 800/0 nM, transferred as an explicitly prescribed sensitivity.
It is not a measured per-bound-protein coefficient or occupied fraction.
Contour shortening, binding kinetics, enzymes, fork motion, SMC and
confinement are not added by this implementation.

## Separate kernel and transition check

[`localized_domain.py`](../Supercoiling/localized_domain.py) adds the material
energy and released-constraint branch. It imports the unchanged compiled
continuous-sweep proposal and scalar geometry from `fast_closed_domain.py`.
The proposal distribution remains state-independent in arc/angle choice,
with symmetric angles. For each prescribed material target, the reverse
rotation has the same reference-measure Jacobian and symmetric sweep screen;
Metropolis acceptance uses the new energy. Under those exact-arithmetic
assumptions the declared target is invariant. This is not an irreducibility,
mixing-rate or floating-point topology proof.

The independent [`localized_reference.py`](../Supercoiling/localized_reference.py)
uses NumPy tangent differences, the original independent polygonal writhe
implementation and direct compliance sums. It shares neither compiled
material-energy arithmetic nor Metropolis acceptance code with the new kernel.
Geometric proposals in the replay intentionally share the frozen screen.

Tests cover homogeneous trajectories, exact zero-patch identity, independent
torque-relaxed Metropolis, positive C in the relaxed branch, constrained
quadratic twist energy, torque derivatives, equal-H/S profiles, circle/patch
interfaces and mesh limit, rotations/translations/relabeling/scaling, signed
reflection, rejection holds, partial recording tails, empty compilation calls,
source tampering and expired-pilot checkpoints. Original screened-move
reversal/sweep and independent geometry checks also pass.

## Execution and retained observations

The pilot uses the authenticated chain-0 baseline endpoint at each mesh.
All four conditions at that mesh share that starting polygon. They are not
four equilibrium replicas of one target. Seeds are
`202611120700+100*(n==96)+condition_index` in the frozen condition order.
The source proposal generator consumes four 50-proposal chunks. Warm/JIT
calls consume no random variates and make **zero proposals**.

There are 1600 actual pilot proposals total, with observations/snapshots
after proposals 50,100,150,200, including rejections. Local quarter/half
chords are stored for every origin alongside each saved polygon and explicit
midpoint coordinates. Quarter-chord midpoint is `(origin+n/8) mod n`, half
midpoint `(origin+n/4) mod n`; their profiles must not be aligned by the
same origin index without using these coordinates. Overlapping origins are
not independent samples. Saved XYZ coordinates retain relative directions.

| Component | Count / measured wall time |
|---|---:|
| New focused tests | 18; 9.76 s process wall |
| Frozen fast-kernel checks | 11; 4.06 s |
| Original geometry/energy checks | 14; 1.05 s |
| Eight-case pilot, including process startup/import | **14.83 s**, below 60 s |
| Pilot driver's internal campaign clock | 11.56 s |
| Independent audit process | 18.32 s, below 120 s |
| Entire formal Stage 1 driver | 48.29 s |

The test commands each had 120-s caps. The pilot wrapper enforces a 60-s
subprocess cap; the driver stops work earlier to preserve/terminate only its
own workers. At most four workers ran, with BLAS/OpenMP threads one.
Numba caches were warmed by validation. Per-case zero-proposal startup/load
timers were 0.56–0.59 s; these are not isolated cold-compilation benchmarks.
The first exploratory 16-test invocation before the formal run is not added
to the 43-test count.

Runtime: Python 3.12.13, NumPy 2.3.5, Numba 0.68.1, SciPy 1.17.0 on Windows.
The environment remains separate from the original NumPy-1.26/Cython source
environment. [`requirements-sampling.txt`](../Supercoiling/requirements-sampling.txt)
and all relevant source snapshots are retained.

## Independent replay and its limits

The audit authenticates parent receipts, initial coordinates, material arrays,
source snapshots, seeds, mode labels, regular grids and NPZ digests. It
regenerates and replays **all 1600 proposal variates** using independent
NumPy energies with the frozen screened proposal. Accepted/sweep-rejected
counts and all **32 saved coordinates** agree; maximum coordinate discrepancy
is zero. The two bare-fixed cases also agree exactly with the frozen
homogeneous trajectory at all saved checkpoints.

Maximum saved observable discrepancies are `8.66e-15` turns for writhe,
`5.69e-14 kBT` for total/bending energy, `4.17e-17 L` for Rg and
`8.33e-17 L` for mean quarter chord. Full local profiles agree exactly.
Maximum bond drift is `1.284e-13 L`; minimum saved clearance is
`0.0037227 L`, above `2r`.

The generator does not archive a separate acceptance flag at every unsaved
step; the comparison is the independently reconstructed path's counters and
saved states. The replay shares the screened geometry proposal and does not
independently certify every continuous sweep. The original screen tests and
sampled reversal/sweep fixtures are numerical evidence, not a formal topology
proof. Four records per case supply no useful equilibrium/uncertainty claim.
No transient pilot difference is reported as the stiffness/supercoiling effect.

## Measured cost and the next checkpoint

Worst measured post-JIT target-function wall time per proposal was
`0.00109763 s` at n=48 and `0.00219110 s` at n=96. These timers include the
small pilot's checkpoint/reference work and exclude process imports/exit.
They are neither CPU-time measurements nor reliable long-run rates.

The [proposed independent-chain study](LOCALIZED_SAMPLING_BRIEF_20261112.md)
uses these observations to cost four chains for each of eight groups,
50k warmup and 400k retained proposals per chain. It is **not launched**.
The planning calculation gives about **1.94 hours nominal**, **4.41 hours
with its conservative multiplier/startup allowance**, and a **6-hour sum
of hard block caps**, on at most four local CPU workers. Production storage
and recording must be validated before execution; tiny pilot I/O cannot
guarantee long-run performance. The old fine-baseline mixing failure remains
a warning about statistical adequacy, not a threshold to relax.

Reproduce the capped Stage 1 fixture into a new directory (this makes a new
execution pilot, not just analysis):

```bash
python Supercoiling/run_localized_stage1.py --output .cache/localized_stage1_new
```

Audit retained data without new sampling:

```bash
python Supercoiling/audit_localized_pilot.py --input Supercoiling/results/localized_stage1_20261112/pilot --output .cache/localized_audit_new.json
```

The latter regenerates existing variates for verification; it produces no
additional independent trajectory. Use the frozen source versions/pinned
environment. Retain cross-platform roundoff mismatches rather than rewriting
the historical receipts. Larger sampling needs the separate production brief's
confirmation, as agreed before Stage 1.

Recompute only the planning projection into a new file:

```bash
python Supercoiling/summarize_localized_stage1.py --input Supercoiling/results/localized_stage1_20261112 --output .cache/localized_cost_new.json
```

This authenticates the Stage 1 receipts and does not launch sampling.
