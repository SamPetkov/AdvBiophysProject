# Closed-domain geometry and elastic-energy controls

The user approved this stage on 9 November under the [research brief](../docs/NEXT_3D_BRIEF_20261109.md).
It is separate from the source chromosome polymer and its effective springs.

**10 November extension:** the [sampling brief](../docs/SAMPLING_BRIEF_20261110.md)
now has authenticated multi-chain results, compiled geometry, exact continuation
and independent saved-frame replay. See [the new progress report](../docs/PROGRESS_20261110.md).
Coarse scalar diagnostics pass; fine-baseline size mixing and mesh dependence
remain unresolved. The frozen campaigns retain the bending discretisation
below; no later persistence calibration is silently applied to these samples.

## Model and derivation

The centreline is a closed polygon with nonzero edges. All coordinates and
the persistence lengths A,C use the same length unit. The reference model is
homogeneous, isotropic and achiral; no physical DNA or GapR values are fitted.
An integer total ribbon linking N and a declared natural linking Lk0 give
DeltaLk=N-Lk0. Linking and writhe are measured in turns.

For uniform C and a fixed centreline, minimise

`E_tw/kBT = (C/2) integral (omega(s)-omega0)^2 ds`

subject to `integral omega ds = 2*pi*(N-Wr)`. A Lagrange multiplier makes
the excess twist density uniform. Equivalently, Cauchy-Schwarz gives the
minimum

`E_tw/kBT = 2*pi^2*C/L * (DeltaLk-Wr-DeltaLk_natural)^2`.

Changing the natural reference changes stress; it does not create linking.
The torque is `tau/kBT = 2*pi*C/L * residual`, because differentiation with
respect to linking **turns** gives `2*pi*tau`. These are analytical consequences
of the stated homogeneous, fast-equilibrated twist assumption. They do not
specify relaxation kinetics or a replicated strand network.

Bending uses the explicit tangent-difference WLC discretisation
`E_b/kBT = A sum_i (1-cos(theta_i))/ell_bar_i`. It approaches the continuum
Kirchhoff energy as spacing decreases; it is not the complete DER algorithm.
The circle reference has `E_b/kBT -> pi*A/R` and zero writhe.

## Independent geometry and topology routes

`closed_domain.py` computes the Gauss segment-pair integral through a signed
spherical quadrilateral split into two triangles. With the convention
`(dx cross dy) dot (x-y) / |x-y|^3`, an unordered self-pair contributes twice.
Signs, area branches and crossing degeneracies are explicit. The separate
`quadrature_writhe` evaluates the double Gauss integral directly by tensor
Gauss-Legendre quadrature; it shares no solid-angle formula.

Material-frame checks transport normals by the minimal tangent rotation.
For vertex tangent bisectors this is a smooth-curve approximation: the
finite-spacing residual in `Lk-Tw-Wr` is retained and refined. Framed planar
circles independently recover linking -2,-1,0,1,2. Integer linking is computed
from two disjoint curves, not obtained by defining `Tw=N-Wr` and calling the
result a check.

Primary geometry sources: [Au 2008](https://doi.org/10.3970/cmes.2008.029.151),
[Wardetzky's author note](https://ddg.math.uni-goettingen.de/pub/Rods_Oberwolfach.pdf)
and the [van Oosterom-Strackee formula](https://doi.org/10.1109/TBME.1983.325207).
See the [reading-status ledger](../literature/supercoiling_20261109/README.md).
These are independently implemented formulae, not copied library code.

## Bounded Metropolis execution control

Crankshaft proposals preserve edge lengths and rotate an interior arc rigidly.
A segment with radial extent R moves by at most
`d=2*R*sin(abs(angle)/2)` anywhere in a move with `abs(angle)<pi`.
Segment distance is Lipschitz in its endpoints, so an endpoint clearance
larger than `2*radius+d` certifies the continuous sweep. Testing the maximum
of start/end clearance gives the same criterion for the reverse proposal.
Both moving segments rotate together and preserve their mutual distance;
fixed/fixed pairs also do. Adjacent segments are exempt. This is a sufficient,
conservative screen for nonadjacent polygon segments, not a smooth-tube
curvature constraint or a formal floating-point proof.

Accepted configurations use the Boltzmann rule for the bending plus minimised
twist energy. Energy can change through thermal sampling; this is not a
microcanonical energy-conservation experiment. No Monte Carlo move is assigned
a biological time. A zero-torque comparator removes the closed material
constraint (a nicked-ring ensemble); it does not continuously change the
integer linking of an intact closed ribbon.

Initial runs use contour L=1 arbitrary unit, A/L=0.1, C/L=0.2, clearance
radius/L=0.0015, 48/96 vertices, seeds 17/37, and 2,000 proposed moves per
case. N=-2,0,2 uses Lk0=0; this is an achiral reference rod, not a calibrated
DNA helix. Nicked controls are separate. Short runs close to the initial
circle are execution checks; they do not establish equilibrium or a
twist-to-writhe phase diagram. Sampling/refinement failures remain visible.

```bash
python -W error::RuntimeWarning -m unittest discover -s Supercoiling -p test_closed_domain.py -v
OPENBLAS_NUM_THREADS=1 python -W error::RuntimeWarning Supercoiling/run_closed_domain.py --sample --steps 2000 --max-seconds 600
```

The first command checks geometry, signs, independent integrals, ribbon
linking, near-parallel and near-crossing limits, mesh convergence, dimensional
invariance, reversible sweep screening and torque derivatives. The second
retains numerical receipts, seed-labelled traces and actual configurations.
Neither validates chromosome compaction or a GapR mechanism. There is no
protein binding, SMC, fork, confinement or topoisomerase in this model.

## Executed controls and observed limits

Fourteen focused tests pass. Independent direct quadrature agrees with the
solid-angle result within the declared `1e-10` tolerance. Circle bending and
the nonplanar material-frame residual show approximately second-order mesh
convergence. The nonplanar `Lk-Tw-Wr` residual is about `1.2e-4` turns at
512 vertices; it is not silently rounded to zero.

Both 16-case, 2,000-move campaigns completed: proposal bounds 0.05 and 0.25
rad took 131.02 and 147.31 seconds respectively. Maximum absolute bond-length
drift was below `2e-15` in the reference L=1 unit. An additional crowded-curve
audit checked 45 proposals: 13 accepted and 32 rejected. Forward/reverse
screening agreed in every case, and accepted sweeps passed an independent
33-angle rotation check. This supplements the conservative bound with
numerical evidence; it is not a floating-point topology proof.

The short runs **fail an equilibrium/convergence claim**. At 96 vertices and
DeltaLk=-2, the 0.05-rad runs end near zero writhe, whereas the 0.25-rad runs
end at -1.86 and -1.52 turns. Both meshes, both seeds and both proposal bounds
are retained. Move counts cannot be compared as equal physical time.

The prescribed, fixed-contour deformation family supplies an independent
energy check: mirrored curves have opposite writhe and equal bending cost;
opposite linking selects opposite handedness. Lower-energy trial states
exist for ±2 turns in this chosen model. These are variational upper bounds,
not global minima or a buckling threshold. The nicked comparator has no twist
penalty and retains its lowest tested energy at the ring.

The homogeneous energy has an exact reference degeneracy: increasing both
DeltaLk and the natural linking shift by the same amount leaves the energy
of **every** centreline unchanged. Shape data alone cannot identify those
two contributions in this model. The identity is not an empirical statement
that GapR changes linking.

```bash
python Supercoiling/closed_domain_landscape.py
python Supercoiling/run_closed_domain.py --sample --steps 2000 --proposal-angle .25 --output Supercoiling/results/closed_domain_angle025_20261109
python Supercoiling/audit_closed_sweeps.py
python Supercoiling/make_closed_domain_figures.py
```

![Geometry and energy checks](results/closed_domain_landscape_20261109/geometry_energy_checks.png)

![Finite-sampling controls](results/closed_domain_landscape_20261109/sampling_controls.png)

![Actual preliminary rod configurations](results/closed_domain_landscape_20261109/last_configurations.png)

Eight 10,000-move extensions subsequently completed in 232.14 seconds. Their
shared saved prefixes reproduce the corresponding 2,000-move runs exactly
(zero writhe/energy difference in all eight comparisons). The first half is
discarded for a limited two-seed split-chain diagnostic. Writhe Rhat spans
1.09–1.46 and energy Rhat 1.17–2.21, failing the declared 1.05 diagnostic
threshold. These longer controls strengthen the evidence that equilibrium
has **not** been established; no effective sample size or biological error
bar is claimed. Actual recorded step indices are retained without imputation.

```bash
python Supercoiling/run_closed_domain.py --sample --steps 10000 --proposal-angle .25 --links -2 2 --max-seconds 600 --output Supercoiling/results/closed_domain_longer_20261109
python Supercoiling/check_closed_sampling.py
python Supercoiling/make_closed_domain_figures.py
```

![Longer sampling controls](results/closed_domain_landscape_20261109/longer_sampling_controls.png)
