# Review of Raphaël's stiffness, scale and feedback interpretation

15 November 2026. Bounded explanation/source check, based on the three supplied
group messages and the completed project record at `8366ea7`. No new sampling
or parameter fit was performed for this review. The next investigation is a
separate [proposed brief](CYCLIC_PILOT_AND_INVERSE_BRIEF_20261115.md).

## Overall assessment

The fork–torsional-load–GapR–topoisomerase feedback is a credible hypothesis.
The implications "supercoiling always stiffens the rod", "a stiffer region
must shrink", and "negative behind means extension" do not follow generally.
The proposed spatial localization and torque inference remain testable goals,
not consequences established by our present simulations.

## Material stiffness and geometric compaction are separate

In the DNA-rod model A is bending persistence length, in nm or model length
units, and the bending modulus is kBT*A. An effective bending stiffness of a
plectonemic structure is a different coarse-grained quantity. Geometry,
loading, internal rearrangement and measurement scale can affect that effective
response. They do not supply a universal relation A=A(supercoiling).

A direct counterexample to compulsory shrinking is an unconstrained,
inextensible, isotropic wormlike chain of fixed contour L and free end tangents:

    E[R^2] = 2 integral_0^L (L-s)*exp(-s/A) ds
           = 2*A*L - 2*A^2*(1-exp(-L/A)).

Differentiating the integral gives a strictly positive derivative with respect
to A for every finite L,A>0. In the long-chain Gaussian limit the mean
Euclidean distance is 4*sqrt(A*L/(3*pi)), and also increases with A at fixed L.
The exact second moment is not a formula for the finite-chain mean distance;
the latter expression explicitly invokes the Gaussian limit.

For a material patch on a constrained closed ring, the existing exact response
identity is partial_f E[d]=-Cov(d,V), where f multiplies patch stiffness and
V is its bending-energy score. Its sign is not prescribed. The original
localized study therefore tested, rather than imposed, the sign of the chord
response. Fixed contour also means that changing A alone does not change DNA
contour length, even when its spatial distances change.

Wei et al. distinguish GapR-induced stiffening, preferred-link shifts and
contour shortening. Their single-molecule results/discussion associate binding
with reduced local bendability and less favorable plectoneme formation. Thus
increased A is not interchangeable with increased plectonemic compaction.
These are assay-dependent observations, not a calibrated cellular constitutive
law. [Primary paper, Results/Discussion](https://doi.org/10.1093/nar/gkag729).

## What 48 or 96 segments means

The segment count is a discretization, not a genomic assignment. Keeping the
current toy ratio A/L=0.1 and matching bare A=40 nm gives L=400 nm:

| Mesh | Edge length | Nominal duplex bp per edge |
|---:|---:|---:|
| 48 | 8.333 nm | 24.51 bp |
| 96 | 4.167 nm | 12.25 bp |

This uses the declared 0.34 nm/bp contour conversion. The toy quarter contour
is then approximately 294 bp. Calling that quarter contour 40 kb instead
implies A=5,440 nm, and 3.33/1.67 kb per edge, which is a different effective
material interpretation. The existing [scale audit](NUMERICAL_MATH_RESULTS_20261115.md)
documents this incompatibility with a simultaneous bare-duplex mapping.

Raphaël is right that unresolved sub-edge physics would need finer resolution
or a justified effective law. The claim that the actual fork effect must fit
inside one current edge has not been established. A plectoneme tip, a torsional
domain and a smoothed genomic-distance footprint are different scales. For
example, a primary sequence/plectoneme study estimates a roughly 73-bp tip at
3 pN under its stated assumptions; this does not estimate a cellular fork
domain. [Kim et al., plectoneme-tip energetics](https://pmc.ncbi.nlm.nih.gov/articles/PMC6301789/).

Harju's measured/inferred target is an ensemble mean Euclidean distance across
genomic endpoints, commonly separated by 40 kb in our comparison. A perturbation
below that span can still change the endpoint distance. The observation window
need not equal the physical supercoiling-domain size. The supplied paper
discusses localization by diffusion and barriers, but its geometric inference
does not directly measure local torque or superhelical density.
[Supplied primary paper](https://drive.google.com/file/d/1_DNCOnc_1CzNQjnRFGhWQZkFO1G-379v/view).

## Correcting the causal arrows

A source-consistent candidate is:

    Fork unwinding + limited rotational relaxation
      -> positive torsional load ahead
      -> topology-dependent GapR occupancy/enrichment
      -> changed local mechanics and stimulation of gyrase/topo IV
      -> torsional relaxation feeding back on occupancy and fork progression.

Guo et al. provide biochemical evidence for GapR stimulation of existing
type-II topoisomerase activity. This does not establish that GapR induces
production of those enzymes, or that a direct recruitment interaction has been
measured. Local binding enrichment also differs from an increased total
cellular GapR concentration. Sequence-dependent binding is an additional
influence. [Primary GapR/topoisomerase experiments](https://pmc.ncbi.nlm.nih.gov/articles/PMC6173638/).

Both signs of supercoiling can generate plectonemic shortening. Therefore
"positive ahead, negative behind" alone does not explain opposite distance
changes. Relaxing an initially negative baseline is a separate proposed route;
the completed conditional cancellation calculation gives its threshold. Fork
rotation can additionally generate precatenanes between daughter duplexes;
these are distinct from supercoiling inside either duplex.
[Primary precatenane experiments](https://pmc.ncbi.nlm.nih.gov/articles/PMC4447951/).

## Torque as an inverse problem

Torque has units pN nm. Inferring it from compaction requires a forward map
with specified force, initial excess, contour/domain lengths, material
coefficients, boundary conditions and the correct observation operator.
One geometry change can be compatible with different combinations of these
inputs. An axial-extension inverse in the existing force-clamped model can
illustrate that ambiguity; it cannot estimate a unique in-vivo fork torque
from Harju's local-distance profile.

A mismatch would reject a specified model/parameter regime at its stated
precision. It would not reject every possible supercoiling mechanism. A match
would remain numerical support conditional on calibration and adequate sampling.

## Access/provenance of this review

Rechecked the primary Guo 2018 indexed full text, the Wei 2026 indexed publisher
Discussion and mechanical-result passages, the primary plectoneme-tip method
passage, the retained Harju main-paper text and our code/source audits. Direct
opening of the Wei publisher page failed during this pass; indexed primary
passages were accessible. This is not a new systematic review or a fresh audit
of all supplementary material. Existing raw data and prior diagnostics remain
unchanged.
