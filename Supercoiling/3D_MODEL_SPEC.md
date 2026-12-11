# Three-dimensional GapR / topology model: specification and evidence gates

Status: research specification, not a validated torsional chromosome
simulation. The user approved [closed-domain geometry/energy controls](CLOSED_DOMAIN.md),
which are now implemented separately. The original 3D polymer baseline is implemented in
`author_baseline/run_3d_pilot.py`; its source forces are separate from the
new hypotheses below. See [current model tests](../docs/MODEL_COMPARISON_20261109.md).

## Carriers and scales

Harju's original mechanistic bead represents 2.5 kb with a nominal spatial
bond scale of 50 nm. That is an effective chromosomal segment, not 2.5 kb of
bare duplex drawn as a straight 50-nm rod. DNA-scale bending/twist persistence
lengths cannot be assigned to those bonds without a coarse-graining argument.
The source 3D model permits crossings through a soft repulsion and has no
material frame; it cannot directly certify a conserved DNA linking number.

Keep two materially different routes alive:

1. **Resolved-domain mechanics.** A closed or end-frame-constrained DNA domain
   uses a centreline and a material frame at a spatial discretisation small
   compared with the bending persistence length. Compare a fixed-linking
   ensemble with a torque-relaxing ensemble before forks or SMC are introduced.
2. **Effective chromosome plus auxiliary torsion.** Retain the original
   chromosome polymer and couple an explicitly coarse-grained torsional field
   through a free energy/observation operator calibrated on the resolved-domain
   calculations. Here the auxiliary field is not automatically the geometric
   writhe of the chromosome bead path. Use that name only if it is computed.

For either route retain transparent, leaky and closed gates; passive
insulation and active motor twist/pushing must be separate mechanisms.
New evidence for eukaryotic SMC twist is a comparator, not a measured
Caulobacter torque injection law. Bacterial collision and extrusion studies
need organism-specific conditions and uncertainties.

## Energy and kinetics

For a resolved duplex with contour coordinate s (nm), material-frame
curvature/twist strain Omega (rad/nm), and local bound state b:

E = (kBT/2) integral [A(b)(Omega1^2+Omega2^2)
                    + C(b)(Omega3-Omega30(b))^2] ds
    + E_excluded_volume + E_boundary + E_SMC + E_binding.

A,C are in nm, kBT in pN nm; each term is an energy. A changed preferred
twist changes stress and the natural reference; it does not create linking
in an insulated domain. Changing contour length requires a material/bp
coordinate so that the same twist shift is not counted a second time.

As an independent equilibrium route, a homogeneous closed-domain model
with fast equilibration of twist can integrate out twist to obtain
E_twist = (2*pi^2*kBT*C/L)*(DeltaLk - Wr - DeltaLk_natural)^2.
This formula requires a defined closed ribbon, fixed linking, and a
validated geometric writhe calculation. It does not on its own define an
open replication junction or a polymer dynamics algorithm. Exact polygonal
writhe methods and intersection controls must be independently checked.

Use a finite protein pool: free plus bound proteins equals the declared
total, with explicit synthesis/degradation if present. Fork eviction moves
protein back to the free pool. Binding energy may depend on sequence and
elastic stress, but a concentration-response Hill coefficient cannot simply
be reused as a Hill law in supercoiling density. Binding free energies
constrain equilibrium rate ratios; separate association and retention
implementations can still generate different transients.

For fixed-domain linking variables N_i, mu_i=dF/dN_i=2*pi*tau_i and passive
flux J_ij=M_ij*(mu_i-mu_j) give nonnegative dissipation M_ij*(mu_i-mu_j)^2.
Moving boundaries require a conservative moving-domain update and transfer
ledger, not just a permeability mask attached to a moving position. Active
motor work and catalytic chemical work must be accounted separately.

## Topology and replication obligations

- Define the closed strands/ribbons or the fixed closure before using
  Lk=Tw+Wr. Check planar, mirrored, rotated and refined configurations.
- Track parent/daughter domains and junction boundary rotations. A retained
  fraction of fork unwinding is an input model, not a proof of conservation
  of the entire replicated strand network. Specify how fork rotation and
  daughter intertwining balance parent load.
- Declare allowed strand passages and their linking increments. A soft
  excluded-volume barrier is not an event-resolved topoisomerase mechanism.
- A numerical update must not allow unrecorded strand crossings. Include
  checks along accepted moves, not only at saved snapshots.
- Molecular binding episodes need event IDs. Reusable columns in the
  existing SMC HDF5 are positions of slots, not authenticated molecule IDs.

## Acceptance sequence

1. Authenticate source inputs; complete original 3D execution and estimate
   production cost. Keep realization counts and source scheduling explicit.
2. Reuse/audit the [retained Table S1 excerpts](../analysis/source_grounded_revision/source_values.json)
   and recover the complete original workbook/missing calibration inputs.
   The [source reconciliation](../docs/SUPERCOILING_TEST_DIRECTION_20261112.md)
   preserves two summary discrepancies and unknown pairing. Match force,
   substrate, preparation, units and linking reference. Resolve or bracket
   the source P-normalisation question.
   Reserve a force or slope not used for calibration.
3. Validate straight/twisted/plectonemic or closed-ring limits, the torque and
   force derivatives of one energy, signed linking accounting, and the
   no-protein/no-motor/no-topoisomerase limits.
4. Refine rod spacing, numerical step/tolerance and domain size. Establish
   equilibrium/autocorrelation or dynamical relaxation, with independent
   realizations. Passing a short execution run is insufficient.
5. Calibrate a single observation operator for mean Euclidean distances at
   20/40/80-kb scales. Reserve times/scales and avoid per-time fit gains.
6. Confront both ahead-fork contrasts and behind-fork recovery. Report failed
   cases, identifiability and uncertainty; do not require a preferred route
   to succeed.

The minimal-cell study [Maytin et al. 2026](https://doi.org/10.1002/pro.70604)
is a useful implementation comparator, but explicitly omits supercoiling and
represents topoisomerases through reduced excluded volume during
minimisation. Its swelling/equilibration procedure and separate biological
clock must not be imported as measured Caulobacter kinetics. The exact
missing link here remains a supported map from GapR-conditioned duplex
mechanics and topology to a confined chromosome segment's distance statistic.
