# Reliable kinetics and a presentation-ready discrimination test

30 October 2026. Baseline: `339cfe1c89f153111d13c7d1acc8411491209e7d`.
This update improves the existing chromosome NAP/load code. It adds neither a
new biological mechanism nor another mechanical analogy.

## 1. Numerical corrections

The reference binding solver used an absolute free-protein root tolerance of
5e-15. Multiplying all amounts and the accessible volume by the same factor
should preserve concentration and occupancy. It did not: in the declared
three-compartment regression case the relative protein-balance error was 0.95%
at factor 1e-12 and 53.05% at 1e-18. The published model runs used normalised
amounts of order one; this stress test does not invalidate their outputs.

Both reference and accelerated updates now solve for x=F_new/P_total in [0,1].
The reference equilibrium calculation is treated likewise. There is no change
to the binding equations, load source, eviction, synthesis or geometry assumptions.
The compiled path uses a compensated positive sum and rejects root nonconvergence.
The public binding step also rejects over-capacity inputs even at tiny amount scales.

The pulse control also uses non-positive exponents and `expm1`, avoiding
an overflowing unused branch for long pulses. A warning-as-error regression
checks this limit.

The cycle iterator validates its iteration limit and tolerance, and by default
raises an error rather than returning an unconverged inherited state as though
it were periodic. `require_converged=False` explicitly requests diagnostics only.

## 2. Independent verification

A simultaneous adaptive DOP853 integration independently solves the coupled
binding/load ODE on a fixed parent interval. It is not a copy of the split-step
algorithm. Twelve comparisons cover alpha=0, 0.5, 1 and four step sizes from
0.1 to 0.0125 min. Binding and load errors decrease approximately linearly with
step size, as expected for the first-order split. This check freezes the domain
and volume: it is not an independent validation of every replication event.

Two 160-cell, 0.0125-minute-step inherited-cycle runs were repeated after the fix:

| Channel | Previous contrast (percentage points) | Corrected solver |
|---|---:|---:|
| Retention, alpha=0 | 0.6585193539524303 | 0.6585193539523915 |
| Association, alpha=1 | 0.7646738047956181 | 0.7646738047955515 |

Thus the correction leaves these previous conclusions unchanged to rounding.
The 2560-cell refinement was not rerun in this update.

Ninety-one local tests pass: 27 retained channel tests, 23 new reliability/design
tests, 31 retained progress tests and ten retained profile tests. This is not
all repository modules, a formal numerical error bound, or hosted CI verification.

## 3. Stronger interpretation of the kinetic-channel experiment

The earlier comparison fixed both basal rates. Under that condition, matched
affinity channels give different finite-exposure recruitment. But that does not
mean a single recruitment trace identifies which rate changed when basal rates
are themselves unknown.

For known affinity factor a>1, calibrated initial occupancy p in (0,1), and
clamped free concentration, define the basal relaxation rate lambda0. In the
stipulated two-state family,

    theta_a = a*p / (1+(a-1)*p)
    lambda_a = lambda0 * a**(alpha-1) * (1+(a-1)*p).

During a pulse of duration T,

    theta(t) = p + (theta_a-p)*(1-exp(-lambda_a*t)).

Every alpha can fit the complete on-phase exactly by choosing

    lambda0(alpha) = lambda_a/[a**(alpha-1)*(1+(a-1)*p)].

This is exact structural non-identifiability within the stated model, not a
statement that all biological binding laws are equivalent. More on-phase
samples alone cannot resolve it. Sensitivities to log(lambda0) and alpha are
proportional; the on-phase sensitivity matrix has rank one.

After the bias is removed, the excess decays at lambda0. An ideal on/off
experiment can therefore identify alpha:

    alpha = 1 + [log(lambda_a/lambda0)-log(1+(a-1)*p)]/log(a).

The formula does not apply unchanged to a varying finite free pool, unknown
input pulse, unknown occupancy calibration, non-two-state kinetics or strongly
heterogeneous binding. Guo motivates topology recognition and topoisomerase
coupling, not these numerical rates [2]. Wei explicitly cautions against a
simple classical-equilibrium interpretation of GapR dissociation [3].

## 4. Executed synthetic design

Take p=1/3, a=7, T=4 min and a reference alpha=1 with lambda0=0.045 min^-1.
The on-phase rate is 0.135 min^-1. Matching its full rising trace requires basal
rates 0.315, 0.119058809 and 0.045 min^-1 for alpha=0, 0.5 and 1.

All on-phase curves coincide. After release they separate. For two predictions
with the same pulse-end excess and distinct decay rates r1,r2, their maximum
absolute separation occurs at

    u* = log(r2/r1)/(r2-r1).

For the extreme routes, u*=7.2071 min after release and the separation is
11.4926 occupancy percentage points. These numbers depend on deliberately
chosen synthetic rates: they are neither a recommended biological delay nor a
measurement. The criterion optimises noiseless absolute separation for two
specified candidates, not full experimental information. A separate numerical
optimizer and independently integrated two-stage ODE check the formulas.

The rise-only sensitivity matrix has rank one; adding post-release observations
makes it rank two for the declared parameters. This identifies a useful type of
measurement, not guaranteed practical identifiability with unknown noise.

## 5. Presentation selection

The proposed narrative is **reproduction -> conservative mechanism -> prediction**.
Use the retained 16-minute Figure 4C reproduction and a source-profile example
as the empirical starting point. Harju's observable is the normalised mean
Euclidean distance between genomic endpoints, not occupancy [1, Eqs. 3-4].

Then show the conserved finite-pool model and its no-recognition / no-feedback
controls. The kinetic contrast is a conditional prediction; no occupancy-to-strain
map has been calibrated. Finally show the pulse/release test to explain what
additional measurement would constrain the mechanism. Do not present the unit
bug as a biological result or crowd the main talk with every numerical test.

The exact pulse non-identifiability is a standard rate-equation consequence
applied here, not a claim of a new general identifiability theorem. The value is
a reproducible, source-motivated model comparison and a concrete falsification
or measurement requirement. No complete molecular explanation of Harju's wake
or publication novelty is established.

## Sources and evidence levels

[1] Harju et al., DOI 10.1101/2025.04.03.647011: supplied 8 April 2025 main text,
Eqs. 3-4, Fig. 4C (16 min), Discussion; supplied SI sections 7.1-7.3. Source
version reconciliation and fresh HDF5 acquisition are not claimed here.
[2] Guo et al., Cell (2018), DOI 10.1016/j.cell.2018.08.029, Summary and Figs. 3/7.
[3] Wei et al., NAR (2026), DOI 10.1093/nar/gkag729, kinetic Methods and the
section "GapR-DNA complexes are extremely stable in protein-free solution".
[4] Arias-Cartin et al., EMBO J. (2017), DOI 10.15252/embj.201695513, Fig. 8
and Model simulations: source of eviction, synthesis and inheritance assumptions.

The existing supplied papers ground the model motivation. All formulas in
sections 3-4 and the new numerical tables are our model calculations; no new
external literature review or wet-lab data acquisition is claimed in this update.
