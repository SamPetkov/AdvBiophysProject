# Mechanisms worth testing after the first Procida run

This is a ranked research assessment, not a claim to have identified the
cause of Harju's inferred distance changes. The [editable experiment brief](PROCIDA_HYPOTHESES_BRIEF_20261109.md)
defines the proposed next experiment and its confirmation gate.

## What actually ran on Procida

SSH alias `procida` is available through the configured bastion. Slurm's
Short partition exposes eight 32-CPU nodes; the inspected node has no GPU
resource advertised. We used an isolated Python 3.12.13 / NumPy 1.26.4
environment and submitted **job 68149**, requesting one CPU, 2 GB and ten
minutes. It completed in **50 seconds** on node03 without touching other jobs.

All 14 existing geometry/energy tests passed. Four 96-vertex seeded controls
completed. Deterministic geometry differs from the local results by at most
`1.08e-13`; accepted move counts agree and final-writhe differences are below
`1.4e-14`. This validates portability of these bounded checks, not equilibrium,
a GPU speed-up or a biological mechanism. [Source pins, logs, outputs and comparison](../compute/procida/results/20261109/existing_checks).

## A new, unfitted baseline comparison

The new comparison uses the source mean Euclidean endpoint distance at
20/40/80-kb separation, normalized to each system's own locus-specific
zero-time mean. It compares fresh Full MaxEnt summaries with the authenticated
released 200-trajectory origin-only and origin+SMC summaries. No new MD
ensemble or parameter fit is claimed. Each system is registered to its own
ensemble-mean forks; this does not recover per-realization fork registration.

Near centres are **30–150 kb** and far centres **200–300 kb**. Endpoints must
remain fully on the assigned arm and side; ahead/behind contrasts use common
eligible centres. These near bounds differ from the earlier reduced-pilot
comparison's 30–100-kb window. Do not mix their numerical contrasts.

At 60 minutes and 40-kb endpoint separation:

| Contrast (percentage points) | Harju right | Origin+SMC right | Harju left | Origin+SMC left |
|---|---:|---:|---:|---:|
| Ahead near minus far | -5.55 | -2.86 | -2.70 | -0.10 |
| Wake near minus far ahead | +2.40 | -5.17 | +6.82 | +3.00 |

The source baseline contributes to compression but does not reproduce the
joint pattern. In particular, its right-arm wake contrast has the opposite
sign. These are comparisons of correlated model/inference means, not
significance tests. Interpolation and mean-fork registration are limitations.
Source-specific replication speeds and cell-size histories also mean that
fork registration does not exactly match replication age or DNA density.
These checks challenge the released conditions, not every possible member
of the mechanism class.

![Unfitted baseline contrasts](../Supercoiling/results/baseline_hypotheses_20261109/baseline_contrasts.png)

## H0: density and SMC loop-age effects are a necessary null

The source supplement attributes global compaction to increasing DNA density
and shifts toward smaller SMC head separations during replication. Under its
constant-radius, exponential-growth approximation,

`rho/rho0=(1+t/85)*exp(-log(2)*t/125)` and `d/d0 ~ (rho/rho0)^(-1/3)`.

This uniform scaling has identically zero spatial near-minus-far and
wake-minus-far contrasts. It therefore cannot explain the observed spatial
contrasts alone, whatever its global offset. The released SMC baseline does
better in part of the ahead region but still misses the wake above.

**Next discriminator:** use the unchanged source kernel and exact inheritance
rule to compare first-generation and post-20-generation initial head/occupancy
distributions before attributing a fresh replay's residual to GapR. That tests
an initial-condition confound, not a new torsional law. It cannot by itself
rescue the already-warmed released ensemble's failed joint distance pattern.

## H1: replication drives torsion; GapR buffers or redistributes it

[Guo 2018](https://doi.org/10.1016/j.cell.2018.08.029) supports overtwist
recognition and stimulation of positive-supercoil relaxation in vitro.
[Guo 2021](https://elifesciences.org/articles/67236) reports increased tether
extension under positive supercoiling after GapR addition.
[Wei 2026](https://doi.org/10.1093/nar/gkag729) supports altered twist/stiffness
and discusses relocation of plectonemes away from a stiff template.
These tether results constrain duplex mechanics; axial tether extension is
not Harju's chromosome-distance observable.

**Hypothesis:** fork-generated positive load causes compression in available
DNA, while GapR stabilizes or clears stressed regions and shifts where writhe
accumulates. GapR enrichment need not mark the most compacted region.
This is more defensible than assuming a local GapR occupancy-to-spring law.

**Discriminators:** separate preferred-twist, bending-stiffness and catalytic
routes. More GapR could lessen compression near a bound region or displace
its trough; the sign must be computed, not prescribed. Compare GapR and
topoisomerase perturbations at matched fork progression, since replication
failure would otherwise confound the distance comparison. WT inferred
profiles alone cannot establish this causal mechanism.

For a closed homogeneous or heterogeneous rod at fast twist equilibrium,

`E_tw/kBT=2*pi^2*(DeltaLk-Wr-DeltaLk_natural)^2 / integral(ds/C(s))`.

The denominator is torsional compliance; uniform C gives C/L. This follows
by minimizing one twist energy under a fixed integral twist constraint.
GapR-bound natural twist changes the reference, not total linking. For fixed
linking, increasing natural overtwist reduces free excess; increasing bending
stiffness penalizes local bending, while changed C can favor transfer into
writhe. Catalytic linking changes are a separate process. Their combined
geometrical sign is not determined by binding enrichment alone.

The next model needs finite protein accounting, sequence/stress-dependent
binding derived from elastic free energy, and calibrated constituent
mechanics. Missing Wei Table S1 still limits numerical calibration. The
current Gaussian proxy's fit failure is not evidence against H1 itself.

## H2: fork eviction explains the wake only with the right mechanical sign

[Arias-Cartin 2017](https://doi.org/10.15252/embj.201695513) supports a
replication-eviction/redistribution mechanism for GapR occupancy. It does not
measure a constitutive relation from occupancy to chromosome distance.

**Hypothesis class:** eviction of a compaction-maintaining NAP produces an
extended wake; recovery follows redistribution and mechanical relaxation.
The protein's identity and compaction mechanism must be supplied. A passive
GapR stiffening law is an adversarial control: losing a stiffener does not
automatically expand a chain. GapR-specific and generic compacting-NAP
mechanisms must therefore remain separate.

An analytical sign control makes the distinction precise. For an open,
torsion-relaxed wormlike chain of contour length ell and bending persistence
length A, without confinement or excluded volume,
`E[R^2]=integral integral exp(-abs(s-s')/A) ds ds'`.
Its derivative with respect to A is positive. Reducing stiffness therefore
reduces mean-square separation in this limit. This is a model deduction
about a limiting-case second moment, not a substitution of RMS distance for
Harju's mean Euclidean distance or a proof about a confined chromosome.

**Discriminators:** compare the time and position of occupancy recovery with
distance recovery; test the zero-mechanical-coupling control; reserve another
genomic scale and both arms. A geometric 10–20-minute decay does not identify
a binding off-rate, especially when occupancy and mechanics provide two
possible clocks. No free per-time geometry gain is allowed.

## A new 3D comparator, with important limits

[Sathe and Chatterji, October 2026 preprint](https://arxiv.org/html/2610.03118v1)
models transient ParABS contacts and effective polymer loops. Its method and
appendix explicitly allow chain crossings through a soft potential and limit
quantitative time mapping. Those 'topological modifications' are polymer
connectivity changes, not a validated conserved DNA-linking model. It is
worth retaining as a geometry-only comparator, but it has not confronted
Harju's local 20/40/80-kb fork-relative profiles here. Origin-only controls
do not automatically test all such transient-contact mechanisms.

## Priority and acceptance

First: fix/check initial conditions and baseline contributions. Second:
obtain converged closed-domain sampling before testing spatially heterogeneous
GapR mechanics. Third: test the joint ahead/wake and scale pattern with one
physical parameter set. Reserve perturbation or occupancy data for causal
claims. More compute cannot replace those missing constraints.

```bash
python Supercoiling/check_baseline_hypotheses.py
python Supercoiling/plot_baseline_hypotheses.py
```

The user confirmed the warm-up experiment. [All 104 generations completed
on Procida](PROCIDA_INHERITANCE_RESULTS_20261109.md), with retained native
arrays and matching cross-platform analysis. Initial mean head separation is
487.6 kb at generation 1 versus 433.5 kb at generations 21–26. Residual
variation prevents a convergence claim; this statistic does not measure
Harju's Euclidean distances. Eight native 3D inputs are prepared.
No multi-day original 3D ensemble or new calibrated GapR chromosome simulation
has been launched.
