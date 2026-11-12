# Advanced biophysics project — handoff for mathematical work

**Superseding 12 November sampling checkpoint:** use the
[current handoff](MATH_AGENT_HANDOFF_20261112.md) and
[completed exchange comparison](docs/REPLICA_EXCHANGE_RESULTS_20261112.md).
Both matched-budget samplers fail their gates; the candidate's descriptive
ESS/second is lower. The broader context below remains retained history.

**12 November update:** the subsequent 32-chain/3D work is in
[PROGRESS_20261110.md](docs/PROGRESS_20261110.md). A further four-chain
fine-baseline extension is in
[PROGRESS_20261112.md](docs/PROGRESS_20261112.md): size ESS improves but Rhat
still fails. Historical replay now versions only explicit provenance
metadata while preserving all scientific values. The mathematical context
below remains anchored to its stated snapshot; consult these newer reports
before treating its execution status as current.

**Later same-day simulation addendum:** consult
[PROGRESS_20261110.md](docs/PROGRESS_20261110.md) and
[MODEL_IMPROVEMENTS_RESEARCH_20261110.md](docs/MODEL_IMPROVEMENTS_RESEARCH_20261110.md)
before using this earlier snapshot. New ring samples identify slow global-size
modes and finite-mesh bias; new source-force chromosome controls identify
relaxation-schedule sensitivity. A conditionally derived endpoint/tangent
potential, finite-segment bending calibration and validated large-scale sampler
moves are now concrete next mathematical targets. The original handoff below
retains its dated evidence boundaries.

Prepared **10 November 2026**, Europe/Paris. This is a context document and
menu of mathematical questions, not a report of new calculations or a claim
that the biological mechanism has been resolved.

Repository: **[SamPetkov/AdvBiophysProject](https://github.com/SamPetkov/AdvBiophysProject)**,
branch `main`. The scientific/code snapshot inspected for this handoff is
**`db39cccaa47e6b6fbba9520e0efe02f3b797c29f`**. Later commits may contain
this document or subsequent work: inspect the actual head before editing.

Local Windows repository:

```text
C:\Users\petko\OneDrive - Université Paris Sciences et Lettres\Documents\AdvBioPhys\AdvBiophysProject
```

## 1. The scientific question

We study the replicating *Caulobacter crescentus* chromosome, principally
Harju et al., [DOI 10.1101/2025.04.03.647011](https://doi.org/10.1101/2025.04.03.647011).
The proposed ingredients are replication-generated torsional stress, GapR
binding/mechanical changes, topoisomerases, SMC loop extrusion and chromosome
confinement. The question is whether a physically specified combination
explains the local chromosome-distance pattern and whether the available
observations can distinguish the mechanisms.

Harju's inferred ensembles show a compacted region ahead of replication
forks and an extended/recovering wake behind them. These are **inferred
polymer-distance statistics**, constrained by Hi-C and microscopy. They are
not direct measurements of DNA twist, writhe, torque, GapR occupancy or SMC
loop interiors. Separately inferred time-point ensembles are not measured
trajectories of the same chromosomes.

The main missing link is a defensible observation map:

```text
protein state + DNA mechanics + topology + confinement
                          -> ensemble distribution of endpoint positions
                          -> Harju's mean Euclidean distance statistic
```

A fitted conversion from occupancy or an auxiliary load to compaction does
not establish this map. A useful mathematical result may instead show
nonidentifiability, a conditional bound, a sign restriction, or the precise
extra observation needed to distinguish mechanisms.

## 2. User instructions and working boundaries

- Keep code, evidence, failed cases and progress on GitHub. Preserve the
  existing `Reproduction/`, `Supercoiling/` and `analysis/` structure.
- **Do not create a Zotero library/folder.** The user explicitly cancelled
  that work. The literature collection lives in the repository.
- For substantive new mathematics/physics, first formulate a concise,
  editable research brief: exact question and deliverable; assumptions,
  definitions, units and boundaries; methods; evidence and checks; compute
  cost and stopping criteria. The supplied `AGENTS.md` instructions require
  confirmation before a broad investigation, major rewrite or expensive
  simulation. Small calculations/explanations may proceed with their
  relevant assumptions stated. Existing approval covers the recorded briefs,
  not an unrestricted production campaign.
- Separate analytical results, conditional model deductions, numerical
  evidence and biological hypotheses. Do not assume a preferred mechanism
  must succeed. State exact missing lemmas or calibration inputs.
- Prefer a bounded mathematical task with an auditable artifact over
  another large simulation that leaves the observation law unspecified.

Previously confirmed briefs:
[overall research](docs/RESEARCH_BRIEF_20261109.md),
[closed-domain mechanics](docs/NEXT_3D_BRIEF_20261109.md), and
[Procida inheritance control](docs/PROCIDA_HYPOTHESES_BRIEF_20261109.md).
Their completed stages and incomplete scientific questions must stay distinct.

## 3. Define the observable before doing mathematics

Let `g` be a genomic centre, `Delta` the **total endpoint separation** in kb,
and `r(g,t)` a spatial position in an ensemble at time `t`. Define

\[
d_\Delta(g,t)=\mathbb E_t\left[\left\|r(g+\Delta/2,t)-r(g-\Delta/2,t)\right\|\right],
\qquad
e_\Delta(g,t)=\frac{d_\Delta(g,t)}{d_\Delta(g,0)}-1.
\]

The standard separation is `Delta=40 kb`; 20 and 80 kb are also available.
Thus the 40-kb statistic uses endpoints 20 kb to either side of the centre.
Do not confuse endpoint separation with an averaging half-width or fork
distance. The source's `n` conventions depend on the routine.

Key distinctions:

- `E[||R||]` is not `sqrt(E[||R||^2])`, a projected extension, or a norm of
  mean coordinates. Averaging normalized profiles and normalizing averaged
  distances are also different operations.
- `e` is a dimensionless fractional change; tables labelled `pp` use
  `100*e`, in percentage points.
- The newer comparison uses near centres **30–150 kb** and far centres
  **200–300 kb**, registered to each ensemble's own mean forks. Endpoints
  must lie entirely on the assigned arm/side; eligible centres are shared
  when taking ahead/wake contrasts. Earlier pilot results used 30–100 kb.
  Their numerical contrasts cannot be mixed.
- Ensemble-mean fork registration is not per-realization registration.
  Time points, genomic windows and inferred samples are correlated;
  profile RMSE does not supply biological confidence intervals.

At 60 min, 40-kb endpoint separation, using the newer windows:

| Contrast, percentage points | Inferred right | Released origin+SMC right | Inferred left | Released origin+SMC left |
|---|---:|---:|---:|---:|
| Ahead near minus far | −5.55 | −2.86 | −2.70 | −0.10 |
| Wake near minus far ahead | +2.40 | −5.17 | +6.82 | +3.00 |

These are descriptive comparisons under the declared conditions. They
challenge those baselines; they do not reject every possible SMC model.
Source: [hypotheses/data report](docs/HYPOTHESES_AND_PROCIDA_20261109.md).

## 4. What is already complete, and what is not

| Work | Established status at the pinned snapshot | Boundary |
|---|---|---|
| Deposited inference outputs | Complete 337,515,746-byte MaxEnt archive checksum-verified; 83,000 conformations freshly postprocessed across 18 model/time conditions; source distance/organisation summaries agree | No new Hi-C processing, image segmentation or MaxEnt inference |
| Figure/table checks | Microscopy source-table processing, density checks, Figure 4 calculations and all 58 Table S2 entries checked | One Hi-C-only zero-time contact-map discrepancy remains: 50 symmetric cells differing by 0.00025 |
| Reduced GapR candidates | Five routes compared with common readout; frozen pilots miss profiles, and calibrated SMC/GapR proxies can have rank-zero parameter Jacobians | Failure of the chosen proxy/geometry law does not exclude the proteins biologically |
| Force-clamp mechanics | One free energy gives consistent torque/extension; preferred-twist, stiffness and catalytic controls are separated | Not the chromosome-distance observable; missing Table S1 prevents a full experimental calibration |
| Closed-domain rod | Fourteen geometry/energy tests, independent writhe quadrature, material-frame checks and bounded Monte Carlo campaigns completed | Sampling fails existing convergence diagnostics; no equilibrium GapR/rod result |
| Original 3D source | One nominal 80-min CUDA source schedule completed: 80 finite saved configurations, 3143.82 s, replayable movie | First-generation 1D input; no published 20-generation warm-up in that trajectory; no 200-trajectory ensemble or explicit DNA twist |
| SMC inheritance control | Four lineages × 26 generations; 104 native trajectories retained, 832 arrays and 100 inheritance links verified; Procida job 68155 took 73 s | Four simulated paths are not biological replicates or a convergence certificate |
| Next 3D inputs | Eight native inputs: all four lineages at generations 1 and 21; exact logical dataset hashes and lossless HDF5 regeneration | No new 3D trajectories from these inputs have been run |
| Verification | Earlier full sweep: 591 tests, one Windows symlink skip; later focused clean-snapshot close-out: 25 tests plus full inheritance replay and expected rejection of a corrupted copy | These are separate recorded scopes, not a newly rerun combined test count |

The inheritance study found mean initial circular head separation of
**487.6 kb at generation 1 versus 433.5 kb at generations 21–26**. Late
variation is substantial. This statistic is a source loop-size proxy, not
Harju's Euclidean segment distance. See
[full results](docs/PROCIDA_INHERITANCE_RESULTS_20261109.md) and
[clean-snapshot closure](compute/procida/results/20261109/inheritance/closure_verification/README.md).

Closed-domain 10,000-move controls have writhe Rhat 1.09–1.46 and energy
Rhat 1.17–2.21, failing the declared 1.05 diagnostic threshold. More moves
are not a biological clock, and passing a diagnostic would still be
numerical evidence rather than a proof of equilibrium.

## 5. Mathematical models already available

### 5.1 Resolved closed rod: useful starting point, restricted state space

Use a closed nonintersecting centreline of contour length `L`, with a
specified ribbon/material frame and total linking `Lk_tot` in integer turns.
Let `Lk_bare` be the declared natural bare reference, and write

\[
\Delta Lk=Lk_{\rm tot}-Lk_{\rm bare},\qquad
\eta=\Delta Lk-Wr-\Delta_{\rm nat}.
\]

`Wr` is signed geometric writhe in turns; `Delta_nat` is an additional
preferred linking shift relative to the **same** bare reference. Do not
count the natural reference twice: on a fixed contour,
`Delta_nat=(1/(2*pi))*integral(omega_nat(s)-omega_bare(s)) ds` in turns.
If changing contour length, define a material/base-pair coordinate first.
For homogeneous torsional persistence length `C`, minimizing the twist
energy at fixed centreline gives

\[
\frac{E_{\rm tw}^{\min}}{k_BT}=\frac{2\pi^2 C}{L}\eta^2,
\qquad
\frac{\tau}{k_BT}=\frac{2\pi C}{L}\eta,
\qquad
\frac{\partial E}{\partial(\Delta Lk)}=2\pi\tau.
\]

`A,C,L` have the same length unit; physical applications use nm,
`kBT` uses pN nm, and torque uses pN nm. Twist density uses rad/nm.
For positive heterogeneous `C(s)` the corresponding constrained minimum is

\[
\frac{E_{\rm tw}^{\min}}{k_BT}
=\frac{2\pi^2\eta^2}{\int_0^L ds/C(s)}.
\]

This is a **minimum mechanical energy** under a stated twist constraint.
The consequences of fully integrating thermal twist modes when material
properties/binding states vary are a proposed mathematical question below,
not a completed result.

Bending is `E_b/kBT=(A/2) integral kappa(s)^2 ds`; the implemented polygon
discretisation is `A sum_i (1-cos(theta_i))/ell_bar_i`. Writhe uses a Gauss
segment-pair integral checked against independent direct quadrature.
Material-frame linking is checked independently rather than simply defining
`Tw=Lk-Wr` and calling that a validation.

Existing controls use `L=1`, `A/L=0.1`, `C/L=0.2`, clearance radius/L=0.0015,
48/96 vertices and `Lk_bare=0`, with linking −2, 0, +2 and a separate nicked
comparator. This is an **achiral dimensionless reference**, not calibrated
duplex DNA. Crankshaft moves preserve polygon bond lengths; a conservative
sweep screen rejects possible unrecorded crossings. Thermal Monte Carlo
energy is allowed to fluctuate; microcanonical energy conservation is not
the acceptance criterion. No biological time is assigned to a move.

Start with [CLOSED_DOMAIN.md](Supercoiling/CLOSED_DOMAIN.md),
[closed_domain.py](Supercoiling/closed_domain.py),
[test_closed_domain.py](Supercoiling/test_closed_domain.py), and
[sampling diagnostics](Supercoiling/check_closed_sampling.py).

### 5.2 Force-clamp mechanics is a separate ensemble

[two_phase.py](Supercoiling/two_phase.py) uses stretched/plectonemic bulk
branches and a common-tangent construction; [loop_gate.py](Supercoiling/loop_gate.py)
uses their chemical potentials to transfer linking between fixed domains.
Both derive observables from one energy:

\[
\mu_i=\partial F_i/\partial N_i=2\pi\tau_i,\qquad
J_{ij}=M_{ij}(\mu_i-\mu_j),\quad M_{ij}=M_{ji}\ge0,
\qquad \dot N_i=-\sum_jJ_{ij}.
\]

Passive exchange conserves total linking and dissipates energy. Changing a
preferred twist reference does not create linking. A catalytic process that
changes total linking is a distinct mechanism requiring its own ledger.
The phase-allocated linking variable is not independently computed writhe.
The reduced gate variables are continuous turn allocations, not the separate
topological integers of two permanently closed disjoint rings.

The approximate low-force mechanics uses reported-range `A=40–70 nm` and
`C=90–120 nm`, but concentration interpolation is assumed; the Hill response
is a mechanical preparation response, not measured occupancy or a binding
law in supercoiling density. Width calibration is not independent validation.
At 0.25 pN, the high-force expansion parameter is about 0.49–0.64, limiting
quantitative accuracy. Read [MECHANICS.md](Supercoiling/MECHANICS.md) before
using any of its numerical predictions.

### 5.3 Gaussian networks and force/remodelling equivalence

[geometry.py](Supercoiling/geometry.py) already computes the exact mean norm
for a centred isotropic 3D Gaussian spring network using effective resistance.
For pair displacement with per-coordinate variance `v`,

\[
\mathbb E\|R\|=\sqrt{8v/\pi},\qquad
\sqrt{\mathbb E\|R\|^2}=\sqrt{3v}.
\]

That identity does not extend unchanged to anisotropic/non-Gaussian confined
chromosomes. The contact-to-plectoneme conversion is a conditional proxy.
[Explicit loop/count work](analysis/explicit_loop_readout/README.md) already
handles overlapping, nested and duplicate Gaussian contacts and averages
the norm over declared loop/count distributions. Do not rediscover it as a
new GapR mechanism.

An exact existing identifiability result uses

\[
E(q)=\tfrac12(Bq-a)^T W(Bq-a)+\tfrac12q^TPq-f^Tq,
\qquad H=B^TWB+P.
\]

On a constrained coordinate space where `H` is positive definite, the
parameter choices `(a,0)` and `(0,B^T W a)` differ only by a constant energy.
They have identical normalized equilibrium distributions and, with the
stated common mobility/noise, identical dynamics. Thus even nonlinear
distance observables cannot distinguish these unrestricted source labels.
Changing stiffness generally changes covariance. See
[existing theorem, assumptions and tests](analysis/linear_source_equivalence/README.md).
Nonlinear geometry, restricted admissible forces, variable noise and
graph-changing replication require new statements; they are not automatic
counterexamples or automatic extensions of the theorem.

### 5.4 Finite protein accounting and moving domains

For bound counts `B_i`, site capacities `S_i`, free count `F=V*c` and
concentration `c` expressed as number/volume, a basic declared model is

\[
\dot B_i=k_{{\rm on},i}c(S_i-B_i)-k_{{\rm off},i}B_i,
\qquad
\frac{d}{dt}\left(F+\sum_i B_i\right)=P(t).
\]

Here `k_on` has volume/(number·time), `k_off` has 1/time, and `P` is net
protein production in number/time. Using nM requires an explicit conversion
to counts. Fork eviction returns protein to the free pool. Equal equilibrium
affinity does not identify association versus retention kinetics.
[Kinetic-channel work](analysis/kinetic_channels/README.md) and
[its reliability corrections](docs/kinetic_reliability_20261030.md) already
study that distinction; review them before proposing another equivalent ODE.

For a **declared scalar** turn-density field `u(s,t)` on a moving interval
`[a(t),b(t)]`, with `partial_t u=-partial_s J+S-R`, the inventory identity is

\[
\frac{d}{dt}\int_{a(t)}^{b(t)}u\,ds
=J(a)-J(b)+\int_a^b(S-R)\,ds+\dot b\,u(b)-\dot a\,u(a).
\]

If `s` is kb and `t` min, `u` is turns/kb, `J` turns/min and `S,R`
turns/(kb·min). Boundary sweep and fork injection must not be double-counted.
This identity alone does not prove conservation for a branched replicated
DNA ribbon network. [Shrinking-parent work](analysis/shrinking_parent/README.md)
already implements a conditional scalar inventory; extending to actual
parent/daughter topology remains open.

## 6. Candidate mathematical work — choose one bounded question

These are proposals for another agent, not completed new results. Do not
attempt every route in one campaign. A good first deliverable is an exact
statement, derivation/proof or counterexample, assumptions, small independent
checks and a clear implication for the available observations.

### A. Identifiability under realistic restrictions

**Question:** after restricting allowable forces, material changes and
observations, which mechanism parameters can the measured distance profiles
identify? Extend or delimit the existing harmonic equivalence, or the
homogeneous rod's invariance under a common shift of `DeltaLk` and `Delta_nat`.

**Deliverable:** an explicit equivalence class or local/global identifiability
statement, with quantifiers, rank conditions and a concrete discriminating
observable or perturbation. State when covariance/response measurements add
information and when they do not. Start with finite dimension and a declared
gauge. A rank-zero optimizer Jacobian is evidence of local nonidentification,
not a theorem that every conceivable experiment is uninformative.

### B. Heterogeneous twist free energy and binding thermodynamics

**Question:** for a fixed finite discretisation, what changes when thermal
twist modes are integrated out rather than merely minimized, particularly
when `C` and natural twist depend on occupancy?

**Deliverable:** define a material-frame measure and boundary/linking
constraint; calculate the constrained partition function or prove its
reduction under explicit assumptions. Identify whether normalization/entropy
terms depend on binding state, length or shape. Derive any binding free-energy
differences and equilibrium rate ratios from the same model, with a finite
protein budget. Recover the uniform fixed-material limit. Do not assume
that a continuum determinant or its cutoff dependence is already settled.

### C. A faithful observation operator or useful distance bounds

**Question:** which conclusions about `E[||R||]` survive if only moments,
contacts or a coarse load field are known? Can one distinguish proposed
mechanisms using mean distances at several genomic scales?

**Deliverable:** an exact tractable example, rigorous bounds with their
required hypotheses, or an explicit nonuniqueness construction. Handle
anisotropy/nonzero mean if relevant. Do not replace the mean norm by RMS.
If a bound assumes a hard contour/extension cap, establish that cap for the
chosen model; soft harmonic bonds do not automatically supply one. Compare
against the existing Gaussian/contact calculations before claiming novelty.

### D. Conservative moving-domain and replication-junction mathematics

**Question:** what closed curves, boundary rotations and inventories are
needed to model parent stress, daughter intertwining and fork rotation
without creating or losing turns by a changing domain convention?

**Deliverable:** one precise, tractable junction/domain model, its state
space, sign convention, conservation/work ledger and transparent limits.
Separate a scalar transport surrogate from a topological statement about
closed ribbons. Specify allowed strand passages and integer increments.
The general branched-network problem may be hard: expose the missing lemma
rather than burying it inside an undefined retained-torsion fraction.

### E. Sampling validity and the accessible configuration space

**Question:** does the actual proposal/rejection rule sample the declared
Boltzmann measure on its accessible state space, and how can its slow modes
be diagnosed or improved under the existing topology constraint?

**Deliverable:** audit proposal symmetry/detailed balance, hard-clearance
screening and the configuration/knot sector reachable from the initial
circle. Fixed ribbon linking alone is not a complete description of all
centreline topology. Distinguish stationarity, reversibility, irreducibility
and mixing. A reversible conservative rejection rule may still mix poorly.
Any new algorithm must reproduce geometry/sign/energy checks and compare
independent initial conditions and discretisations. Do not promise that an
Rhat threshold proves ergodicity or that Monte Carlo moves measure minutes.

### F. Conditional no-go results and informative perturbations

**Question:** which features of a common-profile/arm-asymmetry or finite-pool
model are mathematically incapable of explaining the retained pattern under
specified assumptions, and which additional measurement breaks the ambiguity?

**Deliverable:** a limited theorem/counterexample and an experiment-design
criterion. Useful existing starting points include identical-site symmetry
in a common free pool and the exact two-arm MSE decomposition in
[discussion_synthesis_20261107](analysis/discussion_synthesis_20261107/README.md).
Do not promote a theorem about one constitutive law into a no-go theorem for
all GapR/NAP mechanisms. Simple `wake length = fork speed * recovery time`
scaling is already part of the source discussion and does not by itself
identify a binding off-rate.

For low-compute work, A, B or C are especially useful first choices. The
agent should select according to expertise and formulate a brief, rather
than presuming a biological answer or launching all six routes.

## 7. Evidence and physical sign checks to retain

The [literature folder](literature/supercoiling_20261109/README.md) contains
20 entries with reading status and limitations. This handoff performs no new
literature search; statuses below are the recorded 9 November evidence.

| Source | Useful constraint | Do not infer |
|---|---|---|
| Harju main/supplement | Correct distance observable, source controls and reproduction conventions | Direct measurements of linking or a dynamical coupling between inferred time points |
| [Guo 2018](https://doi.org/10.1016/j.cell.2018.08.029) and [Guo 2021](https://elifesciences.org/articles/67236) | Overtwist recognition/topoisomerase effects; positive-supercoiled tether extension can increase after GapR addition | A universal local compaction spring or calibrated cellular first-order relaxation rate |
| [Wei 2026](https://doi.org/10.1093/nar/gkag729) | Separate natural twist, stiffness, contour/preparation and catalytic mechanisms | Measured occupancy from a Hill preparation response; Table S1 values that were not acquired |
| [Arias-Cartin](https://doi.org/10.15252/embj.201695513) | Replication-associated GapR redistribution/eviction hypothesis | Occupancy loss alone determines the sign of chromosome expansion |
| [Marko 2007](https://doi.org/10.1103/PhysRevE.76.021926) | Thermodynamically consistent force-clamp branches and derivatives | Equivalence of a stretched tether and a confined replicated chromosome |
| Geometry sources in the rod documentation | Independent writhe/material-frame checks | A formal floating-point topology proof or a complete discrete elastic-rod implementation |

Important sign/null checks:

- For a free torsion-relaxed WLC at fixed contour, increasing bending
  persistence increases mean-square endpoint distance. Loss of a stiffener
  therefore does not automatically produce an extended wake. This limiting
  second-moment statement is not the confined chromosome's mean-norm law.
- At fixed total linking, a natural positive twist shift can reduce existing
  positive stress or create negative mechanical excess, depending on the
  reference state. Adding GapR need not always compact DNA.
- The declared density-only null,
  `rho/rho0=(1+t/85)*exp(-log(2)*t/125)` and `d/d0 ~ (rho/rho0)^(-1/3)`,
  is spatially uniform and has zero near-minus-far contrast.
- Bacterial SMC torsional insulation and active twist injection are distinct
  hypotheses. Eukaryotic motor measurements are not Caulobacter parameters.

## 8. Data, code and provenance map

| Need | Start here |
|---|---|
| Durable current state | [CONTINUE_HERE.md](CONTINUE_HERE.md), [progress](docs/PROGRESS_20261109.md) |
| Plot/status overview | [Reproduction/GALLERY.md](Reproduction/GALLERY.md), [panel registry](Reproduction/README.md) |
| Fresh inferred-ensemble summaries and input hashes | [raw_ensembles receipt](Reproduction/results/20261109/raw_ensembles/receipt.json); NPZ files beside it |
| Ready-to-use normalized ahead/wake data | [profiles.csv](Supercoiling/results/baseline_hypotheses_20261109/profiles.csv), [contrasts.csv](Supercoiling/results/baseline_hypotheses_20261109/contrasts.csv), [calculation](Supercoiling/check_baseline_hypotheses.py) |
| Reduced-pilot failures/identifiability | [MODEL_COMPARISON](docs/MODEL_COMPARISON_20261109.md), [calibration receipt](Supercoiling/results/calibration_20261109/receipt.json) |
| Source version/length/time ambiguities | [SOURCE_METHODS_AUDIT](docs/SOURCE_METHODS_AUDIT_20261109.md) |
| Native SMC data and next 3D inputs | [inheritance results](compute/procida/results/20261109/inheritance/README.md), [compute instructions](compute/procida/README.md) |
| Existing original 3D execution and replay | [Figure5 README](Reproduction/Figure5/README.md), [source runner](Supercoiling/author_baseline/run_3d_pilot.py) |
| Requirements before any new chromosome/GapR model | [3D_MODEL_SPEC](Supercoiling/3D_MODEL_SPEC.md) |
| Full bibliography and source-reading caveats | [reading matrix](literature/supercoiling_20261109/README.md), [references.json](literature/supercoiling_20261109/references.json) |

The ready-to-use `profiles.csv` columns are `model,time_min,scale_kb,arm,side,
distance_from_fork_kb,observed,predicted,residual_pp`. `observed` and
`predicted` are fractional changes; `residual_pp` uses percentage points.
The comparison covers times 30/45/60 min, separations 20/40/80 kb and both
arms/sides. These conditions have already been examined: do not relabel
their reuse as an untouched prospective validation set.

Source pins are separate:

- Author analysis/data repository commit:
  `65451b795a580943b25b64ca4b839de5ad0ebd6e`.
- Vendored author simulation code commit:
  `dc4a0d00986ea15470a25f90b1d5ffd99da72902`.
- Our Procida simulation deployment: `2600621`; final recorded analysis:
  `e2780e9`; clean-snapshot verifier: `4ca357b`; closure evidence: `db39ccc`.

**Array trap:** released author MD distance arrays have shape
`[separation,time,monomer]`, despite both first dimensions having length six.
They must be transposed to `[time,separation,monomer]`. Shape inspection
alone cannot detect an accidental swap. Per-time MaxEnt arrays have a
different layout. Use the audited loader rather than guessing.

**Native SMC conventions:** `p['L']=1620` lattice sites and `p['N']=40`
initial SMCs; these symbols are not the rod's linking integer. Native saved
leg arrays are `4800 x 80`, use `-1` for unbound slots and sites `0..3239`
for the two chromosome copies. Project modulo 1620 only when the intended
readout requires it. Native fork column 0 decreases and column 1 increases;
the analysis summaries also involve Julia/one-based indexing conventions.
Do not silently transfer an indexing rule between datasets. Source times
are irregular: use the strict preceding sample and first-frame fallback,
not frame number as seconds. Slots can detach/rebind and are not molecule IDs.

Other provenance limits: supplied Harju main/supplement versions are not
fully reconciled; the source commit is not proven to be the original deposit's
generating revision; source bond/time conventions need calibration; Wei
Table S1 was not acquired. Read the methods audit before treating a printed
scaling relation or default parameter as experimentally validated.

## 9. Practical reproduction and compute

The existing local `.venv` is Python 3.11.15. Unchanged author-source and
inheritance verification use NumPy 1.26.4, Cython 3.0.12 and h5py 3.12.1;
the retained 25-test verifier itself needs NumPy/h5py, not compilation.
Additional analysis modules may require SciPy/Matplotlib: use their own
requirements. Do not upgrade the original Cython environment to NumPy 2
without an intentional compatibility investigation.

From the repository root, using a **new** output path:

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
.venv/Scripts/python.exe compute/procida/verify_inheritance.py --output .cache/verify_math_handoff_new
```

Portable equivalent with the documented environment active:

```bash
OPENBLAS_NUM_THREADS=1 python compute/procida/verify_inheritance.py --output .cache/verify_math_handoff_new
```

This runs 25 focused tests, checks 104 native generations/832 arrays and
100 inheritance links, replays scientific tables/distributions exactly and
regenerates all eight HDF5 inputs. It starts no stochastic simulation.
The earlier clean-snapshot audit also verified rejection of a deliberately
corrupted copy. Choose scoped mathematical tests for new work; do not claim
that this command reruns all historical research modules.

Procida was verified through the user's existing SSH alias `procida` and
bastion. Use Slurm, a new isolated project directory and a job-local PATH
including `/home/petkov/.local/bin:/usr/local/bin:/usr/bin:/bin`. Do not alter
shell profiles, copy credentials or touch unrelated jobs. The recorded
bounded jobs are complete. No GPU was advertised on the inspected node;
this is not an inventory guarantee for the whole cluster.

One earlier original full source schedule took 52.4 GPU-minutes on the
laptop; linear extrapolation to 200 trajectories was 7.28 GPU-days per
setting before controls. Production was not launched. Do not use that
extrapolation as a measured Procida speed or approval for a multi-day run.

As last checked at the verifier commit, hosted GitHub Actions could not
start because of account billing/spending status. Local and Procida checks
passed independently; no hosted green CI result is claimed. Do not change
account billing to perform mathematical work.

`.cache/`, raw HDF5, PDFs, environments and compiled artifacts are ignored.
Do not assume they transfer to another machine. Committed CSV/NPZ files and
receipts support many mathematical tasks without those caches. GitHub is
private: a receiving agent needs appropriate repository access or an archive.
The shared Drive locations are recorded in the overall research brief;
consult existing evidence before asking the user to supply it again.

## 10. Suggested first message and deliverable for the receiving agent

> I have read the handoff and will choose one bounded mathematical question.
> My proposed question is [...], under assumptions [...], on state space
> [...], with observable [...]. Existing results I will build on are [...].
> I will return a precise statement/derivation or counterexample, identify
> what the data can and cannot distinguish, and provide small independent
> checks and a source/units ledger. The work will not silently substitute
> RMS distance, force-clamp extension, an occupancy law or an auxiliary field
> for Harju's mean Euclidean observable. Any expensive run or major new model
> will first have a concrete brief and cost/validation checkpoint.

Keep the first output narrow and useful: a Markdown note with exact
definitions, the mathematical result or missing obligation, its physical
interpretation and limitations, and reproducible code only where it adds
evidence. Preserve failed routes. A proof of nonidentifiability or an honest
counterexample can be a successful contribution to this project.
