# Procida continuation: evidence-led hypotheses and bounded tests

The user requested Procida runs and credible hypotheses from the papers/data.
Existing closed-domain checks remain within the previously approved brief.
This addendum makes the proposed next biological experiment reviewable before
a new mechanism implementation or an expensive campaign.

## Questions and deliverables

1. Does the existing closed-domain code pass the same geometry/energy tests
   on Procida, and what is its measured CPU cost? Deliver source/package pins,
   Slurm resource limits, logs and numerical comparisons with the local run.
2. Which mechanisms can explain both a compacted ahead-fork region and an
   extended, recovering wake, without an arbitrary contact-gain parameter?
   Deliver ranked hypotheses, contrary evidence and distinct predictions.
3. Proposed next bounded source experiment: does the published 20-generation
   SMC inheritance warm-up change the initial spatial/head-separation
   distribution enough to invalidate a first-generation baseline comparison?
   Use the unchanged authenticated Cython core and exact source inheritance
   function; no DNA torsion or GapR law is introduced in that control.

## Definitions and evidence levels

- Chromosome target: ensemble mean Euclidean endpoint distance at genomic
  separations 20/40/80 kb; normalization uses the same zero-time reference.
  Fork-relative near centres are 30–150 kb and far centres 200–300 kb. Respect
  interval eligibility and keep both arms. Inferred ensembles are not direct
  DNA twist/writhe measurements or independent biological replicates.
- SMC control: 4050 kb, 1620 sites, initial M=40, original loading/unloading,
  leg speed 18 kb/min and nominal replication time 85 min. Source events use
  minutes; retain irregular timestamps and the source lookup convention.
  Head separation is a statistic of two observed sites, not a verified loop
  interior or a molecular binding-episode identity.
- Closed rod: L=1 arbitrary length unit, A/L=0.1, C/L=0.2, fixed integer
  linking reference Lk0=0, hard nonadjacent clearance radius/L=0.0015.
  Monte Carlo moves have no biological time. No bare-DNA/GAP-R calibration
  follows from these dimensionless controls.

## Competing hypotheses

**H0: density and SMC loop-age effects.** DNA increases faster than cell
volume; fork-triggered release and new SMC loading reshape head separations.
The source supplement already identifies these baseline contributions.
Uniform density scaling alone has zero near-minus-far contrast. Test the
baseline before assigning its global offset to a new protein mechanism.

**H1: GapR senses/redistributes torsional stress and assists relaxation.**
Guo 2018/2021 and Wei 2026 support overtwist recognition, altered mechanics
and topoisomerase effects, not a universal local compaction spring. GapR
preferred-twist shifts, increased bending stiffness and catalytic relaxation
can have different or opposing consequences at fixed linking. Compare them
separately; test whether writhe moves away from a stiff bound region.

**H2: fork eviction of a compaction-maintaining NAP creates the wake.**
Arias-Cartin supports replication-driven redistribution, but occupancy loss
does not itself imply expansion. Require a supported mechanical sign.
GapR stiffening alone is an adversarial control, rather than assuming that
every NAP compacts DNA. A generic compacting-NAP route must be identified
separately from a GapR-specific explanation.

A newly found October 2026 ParABS/transient-contact preprint supplies another
geometrical comparator, not evidence that it explains Harju's local-distance
profiles. Its polymer 'topological modifications' must not be confused with
conserved duplex linking number.

## Candidate methods and acceptance

- First replay existing 14 geometry/energy tests and four seeded 96-vertex
  short controls on Procida. Compare deterministic geometry within 1e-9;
  report cross-platform stochastic differences without demanding bitwise
  trajectory agreement or calling test success equilibrium validation.
- Perform cheap existing-data null comparisons: uniform density, released
  author MD baselines, and the actual spatial near/far/wake targets. Do not
  fit a different gain at every time. These are retrospective diagnostics.
- Proposed source warm-up test: four independent lineages, 26 generations
  each; compare generations 1, 11 and 21–26. Check bound counts, invalid legs,
  fork progress, head-separation distributions and initial ChIP-like profiles.
  Do not claim biological confidence intervals from four simulated lineages.
- Any new heterogeneous rod must use one energy and preserve total linking.
  For variable C(s), fast-equilibrated twist has energy
  E_tw/kBT=2*pi^2*(DeltaLk-Wr-DeltaLk_natural)^2 / integral(ds/C(s)).
  A finite protein pool and assay-supported occupancy are required before
  interpreting a GapR-specific spatial effect. This model is not implemented
  by this addendum.

## Compute, provenance and gates

Procida SSH access and Slurm are verified. Its Short partition exposes CPU
nodes; no GPU resource is currently advertised in the inspected node.
The existing-code replay requests **one CPU, 2 GB and ten minutes**. Use an
isolated project environment, single-thread BLAS and a unique output folder;
leave the user's other jobs untouched. No paid compute or production ensemble.

The proposed four-lineage source test would request at most four CPUs,
4 GB and ten minutes, after a short cost measurement. The user confirmed this
new biological comparison on 9 November 2026 ("Cofnirm"). A major GapR/rod
extension or multi-day 3D production needs its own concrete cost/validation
checkpoint. Failure to support any hypothesis is an acceptable result.

## Confirmed execution details

Record all 104 generations, including the first lineage's cost measurement;
the pilot is not discarded. Each lineage starts in a fresh Python process.
Use source burn-in of 340 min initially and 1 min after exact inheritance,
4800 recorded samples per generation, and all original rate parameters.
The kernel's unused C-random helper does not supply event draws; NumPy
auto-seeding prevents a promised bitwise stochastic rerun. Retain raw arrays,
the random inheritance selections, parameter encodings and byte hashes.

Compare first saved frames at generations 1, 11 and 21–26; also compare
21–23 with 24–26 for residual drift. Histograms use fixed 50-kb head-separation
bins (last edge 2025 kb) and 10-kb projected head-position bins. Summaries use
equal generation weight within each lineage; four lineages remain four
simulated paths. Exploratory short-separation and origin-head fractions use
100-kb thresholds. Preserve source strict-predecessor timing with first-frame
fallback at zero, and distinguish inherited input from the saved frame after
1-min burn-in. Validation accepts complete, valid, hash-verified data and
replayable summaries; it does not require a desired effect or convergence.

**Execution complete:** [104 native generations and cross-platform replay](PROCIDA_INHERITANCE_RESULTS_20261109.md).
This closes the confirmed bounded inheritance experiment, not the open
equilibrium, 3D production or calibrated GapR questions.
