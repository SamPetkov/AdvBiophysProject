# Supercoiling — a mechanistic *hypothesis* with discriminating ablations

## Latest continuation: dimensioned mechanics and real author data

Start with **[MECHANICS.md](MECHANICS.md)** for the current GapR tests. The
new `two_phase.py` derives signed linking allocation, torque and force-clamp
extension from one free energy; `loop_gate.py` tests passive torque exchange
and separate catalytic clearance. It has no invented GapR contact spring.
The [primary evidence audit](evidence/README.md) corrects the earlier idea
that GapR must raise the buckling width: the reported width relative to its
shifted relaxed state is approximately constant. A concentration titration
is not a calibrated torsional recruitment law.

An **[actual deposited author trajectory](author_baseline/README.md)** is
now acquired/audited, and two unchanged pinned author 1D kernels have run.
The adapter is tested on real-data slices; a reusable slot is **not** a
proven continuously bound molecule. This supersedes the historical
"synthetic only / no HDF5 acquired" status below.

The following sections preserve the **earlier phenomenological pilot** and
its recorded outputs. Its arbitrary positive-only writhe allocation,
reservoir recruitment, buckling penalty, imposed SMC motion, and Gaussian
contact observation law are not the new dimensioned mechanics and have not
been promoted to empirical laws. The old runs remain reproducible.

**Status (8 November 2026):** executable, conservation-checked 1D
fork-comoving torsion transport, moving SMC loop-head hypothesis,
GapR-dependent topoisomerase stimulation, and a conditional exact
Gaussian-chain calculation of **mean Euclidean** 40-kb segment distance.
This is **not** an explicit twist/writhe-resolving 3D DNA simulation, a
rerun of the authors' Polychrom MD, or a fit to Harju's experimental data.

The scientific question is sharper than "can supercoiling make a loop?":

> Can fork-generated positive linking stress, SMC-dependent transport of
> that stress, and GapR-assisted relaxation jointly produce the *sign, spatial
> range and persistence* of the same local-distance observable as Harju,
> without assigning GapR an unsupported DNA-bridging function?

## Execute

From repository root (Python 3.11+):

```bash
python -m pip install -r Supercoiling/requirements.txt
OPENBLAS_NUM_THREADS=1 python -W error::RuntimeWarning -m unittest discover -s Supercoiling -p 'test*.py' -v
OPENBLAS_NUM_THREADS=1 python Supercoiling/run.py
OPENBLAS_NUM_THREADS=1 python Supercoiling/sensitivity.py
OPENBLAS_NUM_THREADS=1 python Supercoiling/refinement.py
OPENBLAS_NUM_THREADS=1 python Supercoiling/animate.py
```

- [`model.py`](model.py): conservative fluxes, hypothetical motor field, GapR
  relaxation/turn removal, convex local writhe-allocation energy.
- [`geometry.py`](geometry.py): 3D *phantom Gaussian* polymer network, harmonic
  SMC and optional plectoneme contacts, exact mean norm.
- [`run.py`](run.py): frozen five-arm ablation; input parameters and machine-readable
  results under [`results/`](results/).
- [`sensitivity.py`](sensitivity.py): 48-row no-fitting grid over retained-turn
  fraction, SMC push/open gate, catalytic enhancement and contact assumption.
- [`refinement.py`](refinement.py): 80/160/320-cell torsional field convergence,
  including the sharper moving SMC interface.
- [`animate.py`](animate.py): short [MP4 schematic](results/gapr_smc_supercoiling.mp4)
  using **calculated** stress and mean-distance curves; the arc is a cartoon,
  **not an MD trajectory**.
- [`test_model.py`](test_model.py): source units, zero-flux/positivity,
  conservation, kinetics, first-order temporal convergence, exact Gaussian
  resistance and no-contact null tests.
- [`author_adapter.py`](author_adapter.py) and
  [`run_author_head.py`](run_author_head.py): optional format-checked ingestion
  of one observed parental SMC slot path from the **authors' real**
  `l_sites/r_sites/forks/ts` HDF5. Authentic compact fixtures and source/data
  receipts now live in `author_baseline/`; hidden detach/rebind is unresolved.

![Video frame at 30 min — color-coded mechanistic controls](results/preview.png)

## 1. What is inherited, and what is new?

Harju et al. infer changes in average chromosome segment distance through
time-course Hi-C/4D-MaxEnt and explain Figure 5 phenomenologically by changing
local polymer spring properties ahead/behind moving forks. Their released
[simulation code](https://github.com/PLSysGitHub/loop-extrusion_with_replication/tree/dc4a0d00986ea15470a25f90b1d5ffd99da72902)
implements a bead-spring polymer and loop-extruder positions, but has no
explicit twist/writhe or GapR/topoisomerase state. Here we test a separate,
minimal coupling before attempting the costly full 3D implementation.

Two distinct ingredients must **not** be conflated:

1. GapR binds overtwisted DNA and stimulates gyrase/Topo IV under the
   studied assays (Guo et al., 2018). Wei et al. (2026) find GapR modifies
   DNA's relaxed twist, bending/twist stiffness, and plectoneme buckling.
   Neither result licenses a universal GapR crosslink spring.
2. Eukaryotic condensin can collect positive plectonemes while extruding
   a loop in single-molecule experiments (Kim et al., 2022). Whether
   *Caulobacter* SMC creates an analogous torsionally blocking/pushing head
   under replication is a **cross-system hypothesis** tested here, not
   an established cellular property.

## 2. Conservative 1D source/transport/removal law

We define a 320-kb fixed window *comoving with a single fork*, split into
80 cells of width 4 kb. Each carries **excess turn-equivalents per kb**
`q_i(t)`, with dimensionless excess density
`sigma_i = 10.5*q_i/1000`. The fork injects

\[
J_{\mathrm{fork}}=\eta\,\frac{1000 v_{\mathrm{fork}}}{10.5}
\quad\text{turn-equivalents/min}.
\]

Interior face flux combines signed diffusion and conservative upwind
advection. When enabled, the moving SMC head attenuates flux by a partial
permeability and **an imposed positive sweep speed** acts upstream of it:

\[
F_{i+1/2}=-D\,\frac{q_{i+1}-q_i}{\Delta x}
                  +u_{i+1/2}(t)q_{\rm upstream},\quad
F_{1/2}=F_{N+1/2}=0.
\]

We do **not** infer motor force, SMC torque, or an actual topological
boundary from this assumption. It is switched off in the controls.

GapR bound fraction `theta` relaxes towards an explicitly **illustrative**
positive-torsion Hill response (fixed, untracked protein reservoir); a
first-order topoisomerase sink then removes turn-equivalents:

\[
\theta_{\rm eq}(\sigma)=\theta_{\max}\frac{(\max(\sigma,0)/\sigma_{1/2})^{n}}
 {1+(\max(\sigma,0)/\sigma_{1/2})^{n}},\qquad
\dot\theta=(\theta_{\rm eq}-\theta)/\tau_{\rm bind},
\]

\[
\dot q_i=-\frac{F_{i+1/2}-F_{i-1/2}}{\Delta x}
 +\frac{J_{\rm fork}}{\Delta x}\delta_{i1}
 -k_0(1+\alpha\theta_i)q_i.
\]

The code uses an explicit, positivity/CFL-checked conservative flux update,
exact exponential sink substep, and exact exponential binding relaxation.
The inventory is checked at every output time:

\[
\underbrace{\sum_i q_i(t)\Delta x}_{\text{stored}}
 +\underbrace{R_{\rm topo}(t)}_{\text{enzymatic removal}}
 =\underbrace{\sum_i q_i(0)\Delta x}_{\text{initial}}
 +\underbrace{J_{\rm fork}t}_{\text{generated}}.
\]

This is turn-*equivalent* conservation in a hypothetical fixed parental
window. It is **not** a topological invariant of the branched, replicating
genome; daughters, fork rotation, precatenanes, sweep export and a moving
parental boundary are absent. See existing
[`analysis/shrinking_parent`](../analysis/shrinking_parent/README.md)
for a different moving-domain accounting model.

## 3. Writhe/plectoneme and distance **observation hypotheses**

To prevent an effective torsion variable from silently becoming "measured
writhe," we explicitly define a *local equilibrium proxy*. Given total
`sigma`, protein fraction `theta`, a preferred overtwist `sigma_0*theta`,
and `w>=0` representing positive plectonemic allocation, minimize

\[
  E(w)=\frac{C(\theta)}2(\sigma-w-\sigma_0\theta)^2
    +\varepsilon(\theta)w+\frac{K_w}2w^2.
\]

The exact solution is

\[
  w_*=\max\bigg\{0,\frac{C(\theta)(\sigma-\sigma_0\theta)
      -\varepsilon(\theta)}{C(\theta)+K_w}\bigg\},\quad
  \sigma_{\rm twist}=\sigma-w_*.
\]

We model GapR-induced stiffness by increasing both `C` and the buckling
penalty; their *relative* growth, and the preferred twist, decide whether
GapR suppresses or enhances this writhe proxy. Here it suppresses it,
inspired by the **qualitative** 2026 micromechanics paper, not a calibrated
cellular law. A negative-writhe branch is not represented.

The 3D readout is a *second*, deliberately separable assumption. A Gaussian
polymer has unit backbone springs; SMC adds one harmonic loop contact from
an origin-proximal anchor to the moving head. Disjoint 16-kb model intervals
may acquire **optional hypothetical plectoneme contacts** with strengths
that saturate as `w` increases. This contact rule is illustrative and does
**not** assert that GapR bridges DNA or that every positive turn makes a
contact. Setting all plectoneme springs to zero is a mandatory null control.

For isotropic phantom-Gaussian bead positions, the **mean Euclidean norm**
between beads `i,j` is *analytically* calculated:

\[
\mathbb E|r_i-r_j|=\sqrt{8/\pi}\sqrt{(e_i-e_j)^T L^+(e_i-e_j)},
\]

with `L` the grounded spring-graph Laplacian; this is not RMS displacement.
The normalized extension uses **the same genomic endpoints and each
scenario's own t=0 baseline**. We report a 40-kb span and near (30–100 kb)
minus far (200–300 kb) center-band average, in percentage points. It is
*not* presented as Harju's measured contrast; no target is fitted here.

## 4. Five frozen ablations, not five fits

All five use the same fork source, effective diffusion, basal removal and
conditional contact law; changes are surgical:

| ID | SMC loop | Head transfer | GapR binding | GapR stimulates topo |
| --- | --- | --- | --- | --- |
| `01_no_smc` | absent | none | off | off |
| `02_smc_open` | present | transparent/no push | off | off |
| `03_smc_push` | present | imposed push/partial barrier | off | off |
| `04_gapr_binding` | present | imposed push/partial barrier | on | off |
| `05_gapr_topo` | present | imposed push/partial barrier | on | on |

Illustrative output at 60 minutes, no fitted parameters:

| Arm | Stored turn-equivalents | Max sigma | Near−far 40-kb distance (pp) |
| --- | ---: | ---: | ---: |
| `01_no_smc` | 578.63 | 0.2104 | −12.69 |
| `02_smc_open` | 578.63 | 0.2104 | −28.28 |
| `03_smc_push` | 578.63 | 0.2081 | −30.11 |
| `04_gapr_binding` | 578.63 | 0.2081 | −23.24 |
| `05_gapr_topo` | 184.86 | 0.1005 | −19.88 |

The drop in stored turns in arm 05 is **caused by the stipulated catalytic
feedback**; the near/far magnitudes are strongly driven by the selected SMC
harmonic contact and plectoneme-to-spring rule. They should not be used to
claim an empirical match, especially since the observed source figure has
different geometry, two forks, confinement and genomic domains.

The [sensitivity grid](results/sensitivity.csv) independently varies retained
source fraction, presence of the imposed SMC transfer, catalytic strength and
plectoneme-contact stiffness. With the last set to **zero**, changing GapR
chemical clearance changes the torsional field but **cannot** alter polymer
mean distance; this null is asserted in a unit test. Thus a torsion-only
model cannot predict the Harju observable without an independent geometric
observation law.

The [spatial-refinement receipt](results/refinement.json) compares 80, 160 and
320 cells at 60 min. In the no-SMC control, common-grid RMS sigma differences
drop from approximately `1.19e-4` (80 vs 160) to `2.2e-5` (160 vs 320).
With the moving partial SMC barrier, they fall only from about `2.53e-4`
to `1.63e-4`. The nearest-face interface approximation converges **more
slowly**; that is a numerical limitation, not biological evidence for an
SMC torsional boundary. The separate Gaussian-spring readout is **not**
spatially renormalized and should not be treated as a continuum limit.

## 5. Provenance of parameters

| Parameter/default | Units | Provenance / caution |
| --- | --- | --- |
| `10.5 bp/turn` | bp/turn | Conventional B-DNA reference; not a measured in-cell fork invariant |
| `fork_speed=25` | kb/min | Literature-order scale used historically in this project, *not a simultaneous fit* |
| `window=320`, `cells=80`, `duration=60` | kb, cells, min | Analysis design; chosen to hold the diagnostic bands, not a measured topological domain |
| `retained_fraction=0.015` | fraction | **Illustrative** fork-source retention |
| `D=45`, `k_topo=0.06` | kb²/min, min⁻¹ | **Illustrative** effective diffusion/clearance, not inferred from GapR-seq |
| `smc_head: 24+1t`, push `5`, permeability `0.08` | kb, kb/min, fraction | **Illustrative** head and transport; Caulobacter SMC not shown to be a torsional gate |
| `GapR θmax=.8`, `σhalf=.02`, Hill `2`, `τ=.7` | mixed | **Illustrative**, NOT Wei's concentration Hill coefficient |
| `topo amplification=4` | dimensionless | **Illustrative** action beyond recognition; Guo supports only existence of stimulation under assay conditions |
| `preferred overtwist=.015` | dimensionless | Motivated in scale by Wei's up-to-1.5% shift under specific single-molecule conditions; applying it to cellular occupancy is **hypothetical** |
| `SMC spring=1.5`, plectoneme contact=.8 | relative to backbone | **Illustrative**, no in-vivo calibration or measured connection to GapR |

All remaining default values in `model.py` and `geometry.py` are similarly
illustrative; no best fit or uncertainty bar is implied. In particular, the
model's high local `sigma` is a warning to constrain retention/clearance
with experimental priors before interpreting structural amplitudes.

## 6. Next tests required for a biological result

1. **Authentication and source baseline:** acquire original Zenodo HDF5
   configurations and figure-specific 40-kb means, reconcile bioRxiv v1/v2,
   and rerun the authors' 1D/3D baseline at reduced resolution first.
2. **Domain physics:** two moving forks on a closed chromosome, parent/daughter
   stress, rotation/precatenanes, true linking/writhe constraints and
   topoisomerase strand-passage events. A 1D conservative load budget alone
   cannot be identified as 3D supercoiling.
3. **Real SMC trajectories:** reuse the authors' HDF5 `l_sites`, `r_sites`,
   `forks`, `ts` as moving loop constraints. Replace the imposed push and
   permeability law only if supported by a microscopic force/torque model.
   An initial strict **single-leg adapter** is included; when a pinned HDF5
   has been downloaded, test it with:

   ```bash
   python -m pip install -r Supercoiling/requirements-author.txt
   python Supercoiling/run_author_head.py --h5 /path/to/simulation_0.h5 \
     --smc-index 0 --leg left --fork-side left
   ```

   Selection of one surviving SMC identity and the left/right source indexing
   must be verified; the command deliberately rejects missing/daughter sites.
4. **Independent protein and torque measurements:** distinguish occupancy
   (GapR-seq/ChIP), topoisomerase function, in-vitro buckling/relaxed twist,
   and absolute 3D extension. Reuse the finite-pool
   [`kinetic_channels`](../analysis/kinetic_channels/README.md) rather than
   equating occupancy to extension.
5. **Predeclared out-of-sample structural test:** preserve 45/60-min source
   comparisons as retrospective. Select a genuinely new genomic scale,
   condition or time before inspecting it, and compare fixed-genome versus
   fork-comoving controls, no-SMC, no-contact, and alternative torque rules.

An honest failure here (wrong sign, wrong range, or require independent
contact gains for each snapshot) is a useful constraint on the mechanism.

## Primary literature used to motivate *separate* terms

- Harju et al. 2025, [bioRxiv DOI 10.1101/2025.04.03.647011](https://doi.org/10.1101/2025.04.03.647011)
  and pinned author [1D/3D code](https://github.com/PLSysGitHub/loop-extrusion_with_replication/tree/dc4a0d00986ea15470a25f90b1d5ffd99da72902).
- Guo et al. 2018, [Cell 10.1016/j.cell.2018.08.029](https://doi.org/10.1016/j.cell.2018.08.029):
  positive torsional recognition and type-II-topoisomerase stimulation by GapR.
- Wei et al. 2026, [Nucleic Acids Research 10.1093/nar/gkag729](https://doi.org/10.1093/nar/gkag729):
  single-molecule GapR overtwist, stiffness, force-dependent buckling and
  sequence-dependent binding. In-vitro conditions are not chromosome averages.
- Kim et al. 2022, [Nature Structural & Molecular Biology 10.1038/s41594-022-00802-x](https://doi.org/10.1038/s41594-022-00802-x):
  condensin-driven collection of plectonemes in a different biological system.
- Postow et al. 2001, [PNAS 10.1073/pnas.111006998](https://doi.org/10.1073/pnas.111006998):
  distinction between parental (+) supercoils and daughter precatenanes.
- [Nature Communications 2024, 10.1038/s41467-024-49039-w](https://doi.org/10.1038/s41467-024-49039-w):
  bacterial SMC loop-extrusion constraints and topology/segregation simulations;
  still not a GapR catalytic constitutive law.
