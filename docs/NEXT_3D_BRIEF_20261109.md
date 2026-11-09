# Next 3D checkpoint: a resolved DNA-domain control

**Confirmed by the user on 9 November 2026:** validate closed-domain mechanics
first. Geometry/energy implementation and bounded execution checks have now
started; equilibrium production has not. This is the concrete brief for the
confirmation required by the user's AGENTS.md before a major 3D rewrite or
expensive simulation campaign.

## Question and acceptance criterion

Can one consistently specified closed-domain elastic-rod model reproduce
the expected twist-to-writhe transfer and its sign, before adding GapR,
forks, chromosome confinement or SMC? First validate its geometry and energy;
only then ask how a preferred-twist or stiffness perturbation changes shape.

Deliver a runnable geometry/energy module, analytical limiting-case checks,
bounded numerical benchmarks and a source/units/parameter manifest. A valid
outcome may be failure of the discretisation or sampling. No Caulobacter or
GapR mechanism is established by these benchmarks.

## Definitions, conditions and units

- Closed, non-self-intersecting centreline r(s), contour s and length L in nm.
  Total ribbon linking N is an integer. Natural twist density omega0 is in
  rad/nm; Lk0=L*omega0/(2*pi) need not be an integer. DeltaLk=N-Lk0 is in turns.
- Wr is the signed geometric writhe of the closed centreline, calculated by
  an independently checked polygonal method. Fast homogeneous twist
  equilibration gives E_twist=2*pi^2*kBT*C/L*(DeltaLk-Wr)^2. This is an
  equilibrium assumption, not a validated DNA relaxation rate.
- Bending energy is (kBT*A/2)*integral(curvature^2 ds). A and C are persistence
  lengths in nm. kBT is in pN nm; derivatives with respect to angle give torque
  in pN nm, and derivatives with respect to linking turns give 2*pi*torque.
- Begin with a planar circle and fixed contour/bond lengths. Use a finite
  tube radius and reject moves whose continuous sweep can cause an unrecorded
  crossing. No topoisomerase, active motor, fork or protein source/sink.
- Baseline parameter choices and any bare-DNA reference values must be
  sourced before use. First tests use dimensionless L/A and C/A; changes of
  preferred linking are prescribed perturbations, not inferred GapR occupancy.

## Distinct routes

1. Polygonal centreline with analytically integrated homogeneous twist,
   sampled at fixed linking by reversible, self-avoiding moves.
2. Independent material-frame formulation for small reference configurations,
   used to check the reduced twist energy and linking/sign convention.

Retain the original effective chromosome polymer as a separate control.
Its 2.5-kb/50-nm effective bonds do not inherit bare-DNA persistence lengths.
Do not identify the existing auxiliary load q with geometric writhe.

## Evidence and validation gates

- Planar-circle writhe zero; rigid rotation/translation invariance; mirror
  sign reversal; agreement with an independent quadrature/reference method.
- Refinement at successively smaller segment lengths, including close
  approaches. Document branch conventions and degeneracies explicitly.
- Energy/torque derivatives, zero-linking symmetry for achiral parameters,
  constant total linking and no unrecorded strand passages along moves.
- Fixed-linking versus torque-relaxing controls; bare versus prescribed
  preferred-twist/stiffness perturbations. Do not assert compaction in advance.
- If sampling is added, record random seeds, acceptance, stationarity,
  autocorrelation and independent replicas. Refine move size and segment length.
  A local minimum or short numerical trajectory is not an equilibrium proof.
- GapR concentration calibration remains blocked by unavailable Wei Table S1.
  No quantitative chromosome prediction precedes a justified mapping to the
  same mean Euclidean 20/40/80-kb observable.

## Cost and stopping point

First stage: geometry and energy checks on tens to hundreds of vertices;
target a few CPU minutes per benchmark, with a hard initial ten-minute run
cap. Measure cost before proposing equilibrium sampling. A development block
is likely several hours; that estimate is not a measured simulation cost.
No paid compute, week-long ensemble, whole chromosome rod, or active
replication/topoisomerase model is included in this proposed stage.

The current original-polymer pilot and single approximately 80-minute source
schedule provide an execution/cost baseline only. The source's production
ensembles are a separate computational commitment and remain unfinished.
