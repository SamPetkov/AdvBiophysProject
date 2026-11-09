# Source-method and calibration audit

The supplied main PDF has 14 pages and does not list Maria Billini. The
34-page supplement recovered from the shared Drive does list her. The
supplement's DOI/version is not authenticated by its filename `media-1.pdf`.
Its acquisition record pins SHA256
`3681be785a0d61b82d7dc84026e45a80d0a304ac6abb7439d3a8532d38e5f685`.
Do not silently assign it to the April 2025 main-paper version.

[Supplied supplement](https://drive.google.com/file/d/1OJFY-Pi0QiWKb0IgPD27_EdPMpMsKWcN/view) ·
[Acquisition and reading record](../Reproduction/results/20261109/harju_supplement_acquisition.json).

## What the supplement supports

Pages 8–11 describe fork-triggered SMC release, 1,200-kb processivity,
18-kb/min leg speed, enhanced terminus offloading, 50% origin loading and
40 SMCs per initial chromosome. Positions are inherited across generations;
the first 20 generations are excluded. Each 3D parameter condition uses at
least 200 trajectories. Occasional strand passing is explicitly allowed;
the polymer topology is not conserved. These statements support the
execution/reproduction boundaries already recorded for our one-generation,
one-trajectory controls.

Page 8 supports the 0.32-µm resolution correction and projection into the
cell-length/width plane used in the new microscopy-table reconstruction.
The input Hi-C normalization and replication inference are described on
pages 3–4; those upstream procedures have not been rerun here.

All 58 Table S2 triples on PDF page 32 were independently extracted and
compared against both the retained paper values and freshly recomputed
deposited-ensemble values. The former match exactly; the latter satisfy
the existing numerical tolerance. The PDF calls n a region-width parameter;
the pinned implementation uses it as a half-width in genomic averaging.
The check matches the numerical n values and preserves code endpoints.

## Length-scale and time-scale issues still needing reconciliation

1. Equation S9's surrounding text on page 9 gives spring length b=0.03 µm.
   The pinned driver defaults are monomer size 50 nm and bond-wiggle length
   30 nm. The current replay uses those explicit code defaults (with spring
   modification factors set to one), so its 50-nm conversion is a declared
   run input, not proof of a matched published calibration. A wiggle length
   and a rest length are distinct. The per-panel conditions must be recovered.
2. Page 10's coarse-graining prescription writes m -> m*N'/N and
   zeta -> zeta*N'/N while stating that total mass and friction are held
   fixed. Under the usual per-bead interpretation, Nm=N'm' instead gives
   m'=m*N/N'; the same reasoning applies to additive drag. In an OpenMM
   Langevin integrator the collision rate gamma has inverse-time units and
   drag is m*gamma, so gamma is not interchangeable with drag zeta.
   The paper's variable convention and actual parameter commands need checking.
3. The printed text below S10 gives tau0=b^2*kBT/zeta, whereas S11 uses
   MSD proportional to b*sqrt(t*kBT/zeta). For drag zeta in pN s/nm,
   b^2*kBT/zeta has units nm^4/s. The diffusion time with those conventions
   is tau0=zeta*b^2/kBT, which gives S11. This apparent inconsistency was
   checked visually on PDF page 10; it is not just reversed text extraction.
   We have not modified the source dynamics or asserted how the authors'
   simulation code resolves the notation.

The source calibrates model clocks using short-time locus MSD (Figure S14),
rather than merely naming a numerical integration step a biological second.
Our 3500-step source schedule retains the driver's convention, but its MSD
calibration has not been independently repeated. These are specific
reproduction gaps, not evidence that all source numerical results are wrong.

## A useful physical null retained

Pages 12–13 describe global soft-spring compaction as DNA amount increases
faster than volume. With fork speed v=N/(2*Trep), exponential volume growth
rate r, and no division during the interval,

`rho(t)/rho(0) = (1+t/Trep)*exp(-r*t)`.

The proposed density-only distance scaling is `d(t)/d(0) ~ rho(t)^(-1/3)`.
It is a uniform baseline comparator, not a local GapR law. Its spatial
near-minus-far contrast is identically zero; localized fork-relative changes
require an additional mechanism. It must be compared with the correct
ensemble/active-DNA averaging and calibrated zero-time reference before
being assessed quantitatively. The current single replay has no zero-time
polymer ensemble, so no such source reproduction is claimed.

The current evidence therefore supports a source-code execution control,
fresh postprocessing of deposited inference outputs, and a separately checked
closed-domain geometry/energy model. It does not yet support a fully
matched mechanistic reproduction or a molecular GapR explanation.
