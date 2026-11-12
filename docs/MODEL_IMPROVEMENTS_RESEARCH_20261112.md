# What the new reading changes in the research plan

12 November 2026. This continues the user's instruction to read more papers
and improve the project, together with the confirmed
[endpoint-correlation brief](ENDPOINT_CORRELATION_BRIEF_20261112.md).
The deliverable is a bounded reading/design update plus the completed
saved-data study. No new production sampler or chromosome rewrite was run.

The [reading ledger](../literature/model_improvements_20261112/README.md)
contains **seven papers newly added to this project's reading collection,
two revisited sources, and a checked correction**. Abstract-only entries
are explicitly separated from selected-method readings. The search was
focused, not systematic. Older methodological papers are included because
they address the specific failures, rather than being presented as recent news.

## 1. Validate composition of domain responses before chromosome coupling

The [new saved-data test](ENDPOINT_CORRELATION_RESULTS_20261112.md) uses all
13,200 saved polygons. Randomizing adjacent chord directions while preserving
their joint lengths overpredicts the half-contour distance by 23.64% in the
coarse baseline, about 21% in the stiffness controls, and 5.84–6.83% in the
preferred-twist controls. Seven groups pass every original and new scalar
gate. The fine baseline remains descriptive; the fine combined effect is
not resolved from zero by its conditional two-MCSE interval.

Our inference is that a proposed domain response must **retain or regenerate
the relevant correlations and pass a two-domain composition check**.
It is not enough to match a one-domain radial marginal and then assign
independent directions. This does not invalidate scalar potentials coupled
through appropriate connectivity or constraints.

Spakowitz and Wang explicitly treat endpoint positions and orientations in
the WLC model; the primary abstract reports orientation effects persisting
beyond the stiff limit. Their model is an appropriate boundary-statistics
reference, not an excluded-volume fixed-link ring solution.
([Primary abstract](https://pubmed.ncbi.nlm.nih.gov/16383410/))

The next candidate state is a conditional distribution such as
`p(R1,R2,u_left,u_joint,u_right | N,b,boundaries)` or a justified reduced
subset, with all retained variables defined. Establish the common bare
baseline before adding a protein-conditioned free-energy difference. Test
two adjacent domains and at least two block sizes. Check the Cartesian
versus radial measure, force/torque derivatives and interblock dependence.
Ring closure must remain explicit; a toy ring is not automatically the
boundary ensemble of a chromosome segment.

The revisited Skoruppa–Schiessel preprint derives coupled rotation/translation
coarse-graining and explicitly discusses restrictions introduced by external
forces. That strengthens the need for matched boundary conditions and
resolution checks, not a direct transfer of bare-DNA stiffness to a chromosome
bead. This reading is of v1, not a fresh line-by-line audit of the published
version. ([Sections II.3.3 and III.3.4](https://arxiv.org/html/2409.05510v1))

## 2. Target the slow structural coordinate in a new sampler test

The completed natural-shift exchange comparison failed to improve descriptive
ESS/second at matched work. A useful exact identity explains what that
particular ladder can and cannot bias directly. With fixed contour/material,
`K=2*pi^2*C/L`, actual linking `N`, signed writhe `W` and natural shift `h`,

```text
U_h(X) = B(X) + K*(N-h-W(X))^2
U_h-U_0 = K*(h^2-2*h*N) + 2*K*h*W(X).
```

Thus the ladder applies a linear writhe tilt. At a fixed writhe its
conditional shape distribution is unchanged in exact arithmetic. This is
an algebraic consequence of our model, not a theorem that exchange cannot
improve mixing: indirect paths through other writhe values may still help.
It does show why swap acceptance by itself is not a size-mixing test.

Krajina and Spakowitz demonstrate exchange-based supercoiled-DNA sampling,
but their method permits chain-crossing local proposals and rejects knot
types using an Alexander-polynomial filter. It also uses a different
coarse-grained representation and much longer trajectories. Its speedup
is not directly comparable to our continuous-path screened benchmark.
([Primary simulation procedure](https://pmc.ncbi.nlm.nih.gov/articles/PMC5052444/))

Two distinct candidates deserve a future predeclared comparison:

- **Bias both structure and writhe:** fixed umbrella windows in, for example,
  `(Rg/L,W)`, using the same hard support and actual linking. Establish the
  joint target and exchange ratio; measure transitions and overlap in both
  coordinates. Pilot tuning must be separated from frozen production.
- **Scale the whole elastic energy:** temperature-like Hamiltonian tempering
  can lower bending as well as torsional barriers, while retaining the common
  hard support. It is a numerical device, not a calibrated temperature change
  in DNA. Hot-slot steric rejection and target return traffic need measurement.

At equal aggregate work count every auxiliary proposal and warmup, include
overhead in wall time, use four independent target histories and retain all
existing scalar gates. A short pilot must set the fixed count under a
concrete cap before production. Neither candidate has been implemented here.

Liu and Chan report useful alternatives to crankshaft sampling, including
length-changing moves. Their primary abstract motivates a fuller methods
audit; such moves are not a drop-in update of our fixed-bond, fixed-n state
space. Proposal measure/Jacobian, inverse moves and topology screens remain
obligations before using them. ([Primary abstract](https://pubmed.ncbi.nlm.nih.gov/18412482/))

Shirts and Chodera provide MBAR for combining equilibrium states and discuss
correlated-data uncertainty in Appendix A. A future biased-window study may
use that framework after overlap, stationarity and slow-observable checks.
Reweighting the current failed chains does not turn them into equilibrated
data; different meshes also require an explicit state-space mapping.
([Primary methods/preprint](https://arxiv.org/pdf/0801.1426))

## 3. Separate effective stiffness from microscopic coefficients

Nomidis et al. show that twist–bend coupling changes the long-wavelength
elastic response and can be screened into effective coefficients in the
low-force long-DNA regime. Consequently, the coefficient fitted in a tether
experiment must be identified before it is treated as a microscopic rod
parameter. Adding explicit coupling on top of already effective coefficients
may count the same effect twice.
([Accepted manuscript, introduction and elastic model](https://link.aps.org/accepted/10.1103/PhysRevE.99.032414))

For a future framed-DNA variant, declare whether `A,C` are bare or effective,
the microscopic frame convention and the matched experimental boundary/force
conditions. A quadratic block
`(A2*Omega2^2 + C*Omega3^2 + 2*G*Omega2*Omega3)/2` needs
`A2>0`, `C>0`, `A2*C-G^2>0`. All three coefficients have length units.
The zero-coupling limit must recover the existing model. This is a proposed
calibration/control route; no GapR-specific `G` or new biological fit follows.
The [subsequent source reconciliation](SUPERCOILING_TEST_DIRECTION_20261112.md)
found that selected Table S1 Fig.3c/d and BLI measurements had already been
archived in October. The blanket missing-data statement was too broad.
Those [numeric excerpts](../analysis/source_grounded_revision/source_values.json)
support limited bending/contour arithmetic, with two summary discrepancies
and unknown pairing preserved. The complete original workbook, matched
torsional/natural-twist data and joint calibration remain unavailable here;
these measurements do not by themselves calibrate the chromosome rod.

Starr, Bryant and Spakowitz motivate a separate contour/loop-scale check:
their model's response to supercoiling depends on loop length. The primary
abstract and indexed result passages were inspected, not the full kinetic
derivation. No looping rate, friction or biological clock is imported into
our equilibrium sampler. ([Primary abstract](https://pubmed.ncbi.nlm.nih.gov/35421389/))

## 4. Keep a moving-domain/catalytic route separate from mechanics

The 2026 TORCphysics paper provides a one-dimensional circuit-model comparator
with mobile domain boundaries and modular topoisomerase/protein rules.
Its assumption that bound proteins act as supercoiling barriers is a model
choice, not a measured law for Caulobacter SMC or GapR. It does not explicitly
resolve DNA bending or supply the Harju distance readout.
([Primary indexed methods](https://academic.oup.com/nar/article/54/4/gkag126/8489334))

Its correction was retrieved from the public Europe PMC API, identified by
DOI and read: it changes an author affiliation, not the equations.
([Correction](https://doi.org/10.1093/nar/gkag604))

A useful implementation contract would separate the signed topology ledger,
domain boundary motion/permeability, protein inventory and catalytic events.
Only then attach a validated mechanical response. Test closed/leaky/transparent
boundaries and zero-catalysis controls; distinguish passive detailed balance
from ATP-driven enzyme work. Relative support for an in-vitro catalytic
mechanism does not establish its cellular rate law or direct recruitment.

The revisited Bignaud et al. experiments provide an additional null: engineered
transcription changes short-range chromosome contact structure in E. coli.
This motivates checking transcription/genomic context alongside replication
registration, with no transfer of their numerical scale or inferred 3D
structure as Caulobacter ground truth.
([Primary results and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10948358/))

## Ranked next work and acceptance evidence

| Priority | Concrete deliverable | Required evidence before acceptance |
|---|---|---|
| 1 | Conditional two-domain response with relative directions | Matched bare ensemble, two block sizes, composed mean Euclidean distance, uncertainty and Jacobian/measure checks |
| 2 | New sampler design targeting structure as well as writhe | Exact extended target/ratio, frozen pilot/production split, overlap/return traffic, equal total work, all original gates |
| 3 | Resolution/assay-aware mechanical calibration | Bare/effective coefficient ledger, matched force/topology, zero-coupling limit, independent mesh checks; no invented S1 data |
| 4 | Modular moving-domain/catalytic control | Signed conservation/chemical-work ledger, leaky-boundary comparator, finite protein accounting and validated geometry readout |

The first priority now has a completed diagnostic benchmark, not a completed
chromosome potential. The next substantive implementation or production run
must turn one row into a concrete research brief with an explicit compute
budget. The present review and saved-data experiment are complete; no change
to paid compute, original source kernels or frozen historical data was made.
