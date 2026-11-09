# Chromosome project: discussion brief

**Current checkpoint — 9 November 2026:** start with
[verified progress](docs/PROGRESS_20261109.md) and the completed
[Procida inheritance study](docs/PROCIDA_INHERITANCE_RESULTS_20261109.md).
All 104 generations and eight lossless inputs for future 3D controls are
retained. Verify the saved results with
`python compute/procida/verify_inheritance.py --output .cache/verify_inheritance_new`.
Use a new output directory. The discussion guides below are historical
context; full mechanistic production and a validated GapR explanation remain open.

## Illustrated discussion guide — 7 November 2026

**[Research directions, strengths, limitations and next tests](docs/discussion_guide_20261107.md)** · **[13-page PDF with seven graphs](https://drive.google.com/file/d/1ksDPn_AzieD25kJg7LDG9--0Y553J4De/view)** · **[Editable document](https://docs.google.com/document/d/1Jwk1VcLaU-ZrQLHb0Z4Z07J8IkTFQ9ad/edit?rtpof=true)** · **[Complete reproducible package](https://drive.google.com/file/d/1gT-RPoOzp_4JiUaXYwh9niWu8NRJinFR/view)**

Read this synthesis before the chronological records. A new exact error decomposition shows that arm asymmetry accounts for only 13.9% of the flat-model squared error at 60 min under the declared comparison; 83.8% of the retained explicit-contact model's squared error is still mismatch with the common profile. This is descriptive algebra on inferred means, not biological uncertainty or a forecast. The new code, both input CSVs and 13 tests are in [discussion_synthesis_20261107](analysis/discussion_synthesis_20261107/README.md). Twenty-six contact and eight figure-reproduction tests were also rerun: 47 scoped checks, not full CI. Existing production simulations and the slide deck were not rerun or replaced.

Recommendation: retain the source reproduction and conservative NAP solver; choose one controlled topology-to-geometry comparison. Authenticate source data and endpoint scales in parallel. The guide covers every retained research branch, why it is useful, why it is insufficient, and a specific criterion for continuing or revising it. The source-version and original-HDF5 caveats remain open.

---

5 November 2026. Working proposal for group discussion, not a newly validated mechanism.

[Editable Google Doc](https://docs.google.com/document/d/1WhX-XMfEfu4oqWMP2BmO91m2r2gvfSZab1Bm7W1Tinw/edit) · [Detailed task plan](docs/NEXT_STEPS.md) · [Full scientific assessment](docs/research_priorities_20261105.md)

## Latest executed extension: explicit DNA contacts

[New derivation and result](docs/explicit_loop_readout_20261105.md) · [Code and 26 new tests](analysis/explicit_loop_readout/README.md).

The previous collective action was an effective mean-count law, not an actual loop size. An explicit Gaussian DNA-contact comparator now includes integer counts, loop overlap and the mean Euclidean norm. At the same numerical 6.77-kb action/span scale, the 60-minute local contrast is -0.304 pp rather than the old -1.513 pp; the retained source contrasts are -5.546 and -2.702 pp. No new parameter was fitted. This is a conditional architectural comparison, NOT a GapR mechanism or a general no-go result. Fifty scoped checks passed (26 new,24 retained). The original binding and torsional modules are unchanged.

## The decision

Can a physically specified NAP–topology mechanism explain chromosome deformation without hiding missing physics in a freely fitted amplification coefficient?

Recommended direction: retain the replication–eviction baseline, choose **one** collective or catalytic action, and calculate Harju's geometric statistic. Do not add another unrelated load ODE before specifying its observation law. A GapR-specific catalytic mechanism and an architectural model for another NAP are different hypotheses.

## Results that can already support the presentation

**Reproduction.** The recorded Figure 4C reconstruction gives 15.963 minutes, consistent with the published rounded 16 minutes. This is a reconstruction from plotted inferred statistics, not raw Hi-C processing or MaxEnt inference. Reproductions from retained model-summary exports have a separate provenance. See [presentation record](docs/presentation_science_20261031.md).

**Conservative recruitment.** Existing models include a finite free pool, synthesis, DNA-copy number, fork eviction and inherited occupancy. Recognition can generate enrichment under the tested assumptions. Occupancy is not extension, and the numerical rate laws are not experimental calibrations. See [kinetic implementation](analysis/kinetic_channels/README.md).

**Physical amplitude.** The Gaussian effective-contour audit fits an illustrative action of 6.77 kb per expected complex at 45 minutes, reaching up to 79% training sequestration, yet still misses the later contrast. This is a requirement of that assumed readout, **not measured GapR loops**, a proof that compaction is impossible, or a no-go result for all NAP mechanisms. See [earlier complete results](analysis/collective_capture/RESULTS.md) and the new explicit-contact comparison above.

**Protocol logic.** Identical recruitment can conceal different kinetics. In the stipulated finite-pool model, affinity reset and protein washout are distinct interventions. Keep this as a controlled discriminator, not a measured biological protocol. See [derivation](docs/release_protocols_20261030.md).

These statements distinguish historical results from the new explicit-contact calculation; earlier execution counts are not claims of fresh reruns.

## How to respond to the original proposal

Raphaël's sequence is appropriate: understand and reproduce the binding baseline, then add topology coupling and consult experiments. The correction is that an occupancy pattern cannot by itself explain chromosome deformation 'qualitatively but not quantitatively'. A justified mechanical readout is needed before that comparison can be made.

The next simulation should answer a specific question: does the chosen physical action supply the sign, amplitude and spatial extent of the same mean segment-distance response? A simulation with the desired compaction built into its interaction law does not independently establish its molecular cause.

## The next comparison

Freeze the source version, provenance, strand convention and baseline. The default distance spans 40 kb; averaging-window size is a different choice. Baseline and later configurations must refer to the same genomic endpoints.

Compare protein-free DNA with one specified action in a controlled domain, using common geometry, boundaries and signed initial torsional state. Constrain the protein budget and initial organisation, not just the relative deformation. Calculate mean Euclidean distance rather than RMS or projected distance.

Evaluate the model against uniform-background, fixed-genomic and mean-contrast persistence controls. The 45/60-minute snapshots have already been inspected: call transfer between them retrospective. Select a genuinely unused scale or condition before inspection for a stronger test.

## Decisions for the group

1. **Mechanism:** GapR-assisted topology regulation first, or a separately justified architectural NAP model? Do not combine every action in the initial comparison.
2. **Data:** which original statistics/configurations and absolute baseline-distance measurements can be obtained? What is the fallback when they remain unavailable?
3. **Ownership:** agree source/parameter review, solver/reproduction, structural comparison and presentation responsibilities. No owner or deadline is assigned here.

## Eight-minute route

One minute on the source/question; one on reproduction; ninety seconds on conservative recruitment; two minutes on the amplitude check; ninety seconds on the discriminating comparison; one minute on conclusions. This totals eight minutes but is not a rehearsal guarantee. Domain balances, detailed protocols and alternative mechanics remain backups.

Do not claim biological identification, completed explicit topology, a fit of all source profiles, guaranteed novelty or equivalence between the 110-minute FRAP estimate and a fork-rebinding time.

## Source basis

Harju et al., DOI 10.1101/2025.04.03.647011, supplied April 2025 main text Eqs.3–4, Fig.4C and SI section7. The originally linked revised version remains unreconciled. Arias-Cartin et al., DOI10.15252/embj.201695513, model Methods, motivates replication–eviction; Guo et al., DOI10.1016/j.cell.2018.08.029, Figs.7/S7, motivates recognition/topoisomerase coupling. These sources do not calibrate our numerical functions or the Gaussian capture law. Gaussian-contact mathematics in the new module follows established methods (Solf & Vilgis, arXiv:cond-mat/9608001).
