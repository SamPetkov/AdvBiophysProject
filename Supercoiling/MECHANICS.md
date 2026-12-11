# GapR: signed-linking mechanics and testable loop-domain controls

**Checkpoint: 8 November 2026.** This adds a dimensioned, internally
consistent mechanics module and authentic author-data checks. It does **not**
claim a new quantitative fit to Wei, a reproduction of Harju Figure 5, or a
topology-resolved 3D chromosome simulation. The older
[turn-field/Gaussian-spring pilot](README.md) remains reproducible but is not
the constitutive model used here.

## What changed scientifically

The [primary evidence audit](evidence/README.md) separates three mechanisms:
GapR changes DNA's preferred twist, changes elastic properties, and stimulates
topoisomerase activity under particular assays. None establishes a GapR
crosslink spring. In particular, the reported positive buckling width
**relative to the shifted relaxed state** is approximately constant, rather
than increasing strongly with GapR concentration.

We therefore compare preferred-twist-only, stiffness-only, combined fixed-P,
and combined width-constrained controls. The last one **infers P from an
eight-turn width at 0.25 pN**: matching that width is a calibration, not a
successful independent prediction. P is the effective plectonemic torsional
persistence length; it is not the bending persistence length A.

![Computed mechanism controls, not experimental data](results/mechanics/mechanics_controls.png)

The [6-second concentration-sweep video](results/mechanics/gapr_mechanics_sweep.mp4)
shows calculated curves as the preparation concentration changes. It is
**not binding kinetics, a time-resolved molecular trajectory, or 3D MD**.

## Model and exact solution

Let N be the imposed linking difference in turns relative to **bare DNA**,
N0(c) the concentration-conditioned preferred shift, L the current contour
length, and n=N-N0(c). The base-pair count is retained when L changes: contour
shortening does not remove base pairs or change the bare reference by itself.
Define the signed excess angular density Omega=2*pi*n/L.

At force f, with kBT=4.114 pN nm, the two bulk free energies per unit length are

\[
e_s(\Omega)=-g(f)+\frac{a(f)}2\Omega^2,
\qquad e_p(\Omega)=\frac b2\Omega^2,
\]

\[
g=f-\sqrt{\frac{k_BT f}{A}},\qquad
a=k_BT C\left[1-\frac{C}{4A}\sqrt{\frac{k_BT}{Af}}\right],
\qquad b=k_BT P.
\]

These are the first-order Moroz-Nelson stretched approximation and a
phenomenological plectoneme branch used in the Marko two-phase framework.
They require g>0 and a>b>0. The code also rejects a nonpositive predicted
buckling extension. P is held force-independent **within each specified
model**. An empirical P(f) would require its own force derivative.

At fixed n, minimize over the stretched fraction x and the two phase
densities. Eliminating those densities gives an independent scalar problem:

\[
\frac{F}{L}=\min_{0\le x\le1}
\left[-xg+\frac{\Omega^2}{2[x/a+(1-x)/b]}\right].
\]

The common tangent yields

\[
\tau_b=\sqrt{\frac{2gab}{a-b}},\quad
\Omega_s=\tau_b/a,\quad \Omega_p=\tau_b/b,\quad
x=\frac{\Omega_p-|\Omega|}{\Omega_p-\Omega_s}
\]

in coexistence, with x=1 below onset and x=0 above full plectonemic allocation.
The free energy is quadratic on the pure branches and linear in |Omega|
between them. Both torque and axial extension are computed from that same
free energy:

\[
\frac{\partial F}{\partial N}=2\pi\tau,\qquad
z=-\left.\frac{\partial F}{\partial f}\right|_{N,\mathrm{material}}
=Lx\left[g'(f)-\frac{a'(f)}2\Omega_{s,\mathrm{used}}^2\right].
\]

Here Omega_s,used is the actual density on the pure stretched branch and
the coexistence density otherwise. Negative and positive linking are treated
symmetrically **only where the duplex two-phase approximation is allowed**.
Negative mechanical stress at f>=0.5 pN raises an error unless a mathematical
extrapolation is explicitly requested: a melted phase is absent, and the
GapR experiments show strand separation in that regime.

The returned plectonemic quantity is **excess linking allocated to that
phase**, which contains twist as well as writhe. It is not a calculation of
geometrical Wr, not a reconstructed centerline, and not a proof of topological
conservation on a branched replicating chromosome.

## Data constraints versus assumptions

| Input | Used here | Status |
| --- | --- | --- |
| Concentration response | Kd=475 nM, Hill=3.25 | Reported central mechanical-titration fit; not a torsional Hill law or measured occupancy |
| A, C ranges | A=40 to70 nm; C=90 to120 nm | Approximate reported endpoints; interpolation by the response curve is an explicit assumption |
| Preferred linking shift | 0.015*(bp/10.5)*H(c) | Reported saturation scale, modeled interpolation |
| Contour length | 0.34 nm/bp, no baseline shortening | Nominal choice; true concentration-specific contours not acquired |
| Contour-loss sensitivity | 0%,5%,10% at saturation | Deliberately assumed range, not three measured contractions |
| DNA length | 11.1 and11.4 kb sensitivity | Unresolved Methods/Results nominal-length discrepancy |
| P | Fixed8/12/20 nm controls, or inferred width | Not recovered measured P values |
| Force | 0.25 pN primary comparison | Same nominal low-force experimental regime; asymptotic theory only approximate here |
| Gate/topo mobilities | Explicit illustrative values | Not measured bacterial SMC permeability or cellular relaxation rates |

The high-force expansion parameter sqrt(kBT/(Af)) is approximately
0.64 for the bare material and0.49 near saturation at0.25 pN. These are not
small enough to justify a high-precision experimental claim. The output
records this parameter. No thermodynamic-limit end-loop nucleation cost,
finite-length phase fluctuations, electrostatics beyond effective P,
preferential GapR partitioning between phases, or melting is represented.

Table S1 was located but **not acquired**; concentration-resolved A,C,P,L
and their uncertainties remain unavailable. The source ledger also records
an unresolved factor-of-pi issue in the printed P inversion. Our optional
inverse module is checked against our own derivative-consistent forward
model, not presented as a reconstruction of the authors' analysis code.

## Actual model results and what can be falsified

At 1400 nM preparation concentration, all **24** combinations of the declared
length/contour-loss/P controls give a shorter force-clamp extension at fixed
bare-reference N=0, but a longer extension at N=+25. At N=0 the preferred
positive shift produces **negative mechanical stress** without changing the
imposed total linking. At N=+25 it reduces pre-existing positive stress.
This sign dependence is a useful model discriminator, **not an observed
chromosome result**. There is no general rule that adding GapR compacts DNA.

For the zero-contour-loss, nominal11.1-kb fixed-P=12-nm control, the predicted
relative positive buckling width falls from8.4875 to5.9064 turns between
0 and1400 nM, while the preferred shift grows to15.3981 turns. Thus increasing
the absolute positive buckling position is not evidence that its width grew.
The width-constrained control instead requires P to rise from10.9151
to19.8970 nm. Those are **inferred values from the imposed eight-turn target**,
not recovered P measurements. An independently measured postbuckling slope
or a held-out force is needed to discriminate the P laws.

## Loop hypothesis: open/closed torsional domains, not imposed pushing

[`loop_gate.py`](loop_gate.py) tests two fixed-length domains with different
frozen GapR-conditioned materials. A proposed SMC-like gate permits or
prevents linking transfer. It is explicitly a **hypothesis about torsional
insulation**, not evidence that bacterial SMC has that property. No active
motor work, moving fork, moving boundary, or protein-mediated DNA bridge is
added in this control.

With mu=dF/dN=2*pi*tau, passive transfer obeys

\[
\dot N_L=-M(\mu_L-\mu_R),\qquad \dot N_R=-\dot N_L.
\]

The implementation uses an implicit convex step. It preserves N_L+N_R and
satisfies

\[
F_{old}-F_{new}\ge
\frac{(N_{L,new}-N_{L,old})^2}{M\Delta t}.
\]

An open gate equalizes **torque**, not bare-reference turns. In the
coexistence plateau, unequal allocations can remain in equilibrium. Optional
positive-torque clearance relaxes toward each material's shifted reference,
not automatically toward naked-DNA N=0. This is a continuous catalytic
control, not integer-two-turn strand passage or active gyrase negative
supercoiling. The illustrative4x multiplier is not calibrated from Guo's
gel-band slope ratio; absolute mobilities are unspecified biological inputs.

![Passive gate and catalytic controls](results/mechanics/loop_gate_controls.png)

Each frozen-material trajectory is energy-dissipating; the largest recorded
turn-ledger error is1.78e-14 turns. Compare energy changes **within** a run;
different-material mechanical energies omit protein chemical potentials and
are not binding free energies. The time grid is refined from0.2 to0.1 to0.05
min; a separate linear-regime test verifies first-order convergence.

## Genuine author code and data are now connected

[`author_baseline/`](author_baseline/README.md) contains ten byte-authenticated
author source files with their MIT license, compact receipts from two local
1D kernel runs, and an actual deposited trajectory audit. A bounded10-MiB
download extracted a complete6.26-MB HDF5 member from Zenodo15099820. The
whole archive was not downloaded or checksum-verified. Source2026 and
deposit2025 are not claimed to be identical revisions/conditions.

An exact60-frame slice from that member drives
[`run_deposited_head_control.py`](run_deposited_head_control.py), producing
a one-minute conditional old-pilot control with turn-ledger error1.56e-13.
This exercises real timestamp/index handling. The forcing is an observed
SMC **slot** path; hidden detachment/rebinding is unknown. It is not the
same as a proven single-molecule trajectory or the authors'3D polymer run.

## Reproduce and verify

```bash
python -m pip install -r Supercoiling/requirements.txt
OPENBLAS_NUM_THREADS=1 python -W error::RuntimeWarning -m unittest discover -s Supercoiling -p 'test*.py' -v
OPENBLAS_NUM_THREADS=1 python -W error::RuntimeWarning -m unittest discover -s Supercoiling/author_baseline -p 'test*.py' -v
OPENBLAS_NUM_THREADS=1 python -W error::RuntimeWarning Supercoiling/run_mechanics.py --movie
OPENBLAS_NUM_THREADS=1 python -W error::RuntimeWarning Supercoiling/run_deposited_head_control.py
```

The movie requires ffmpeg; omit `--movie` for numerical-only execution.
**75+5 local tests passed**. They include independent phase minimization,
force/turn derivatives and Maxwell reciprocity, sign/reference bookkeeping,
source-byte checks, real-data adapter regressions, and energy dissipation.
Tests verify implementation and specified mathematical models, not biology.
Hosted CI has not been verified green. The separate unchanged-source runner
uses an isolated NumPy1.x/Cython environment; see its README.

## Next scientific gate

1. Obtain authentic Wei Table S1 and perform a noncircular mechanical check:
   fit P with one observable and test a different slope/force, with errors.
2. Add binding-episode IDs and deterministic RNG as **labeled modifications**
   of the author kernel before using long single-motor trajectories.
3. Run the authors'3D baseline at matching conditions. Only then attach a
   torsion-aware model with controlled topology, rather than treating these
   axial extensions as Harju's40-kb mean Euclidean distances.
4. Test active loop motion separately from passive insulation, including
   mechanical work, fork rotation, parent/daughter linking and topo events.
   Frozen concentration is not finite-pool recruitment; that coupling remains
   an explicit later task.

Primary theoretical references: [Marko2007](https://doi.org/10.1103/PhysRevE.76.021926),
[Moroz-Nelson1997](https://doi.org/10.1073/pnas.94.26.14418), and the openly
accessible [Vanderlinden et al.2022](https://doi.org/10.1093/pnasnexus/pgac268)
supplement, Eqs.7-8. GapR evidence: [Wei2026](https://doi.org/10.1093/nar/gkag729)
and [Guo2018](https://doi.org/10.1016/j.cell.2018.08.029). Details and limitations
are recorded in the [primary ledger](evidence/gapr_primary_ledger.json).
