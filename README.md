# AdvBiophysProject

Advanced biophysics project on the dynamic organisation of a replicating bacterial chromosome, based on Harju et al. and its supplementary material.

## Current update — 26 October 2026

**[Reproduction, bridge mechanics and conservative localisation](docs/sync_and_localisation_20261026.md)** · **[New code and derivation](analysis/conservative_localisation/README.md)**

The earlier local figure-reproduction and history-driven multi-bridge modules are now versioned alongside the already committed recovered-data reproduction and single-bridge/force comparison. No earlier scientific modules or presentation files were replaced.

A new quasi-static control shifts a declared fraction of the existing bound-protein pool towards the fork while conserving copy-number-weighted protein. For one illustrative setting, the ahead-minus-far compression contrast changes from +2.079 to -1.181 percentage points; the complete 45-case scan and refinements are reproducible. This is an assumed-preference sensitivity test, NOT a derived supercoiling mechanism or a fit to the whole narrow wake. Broad background compression remains.

16 new tests and 30 retained tests passed locally. Source files have been read back after commit. This is not a complete repository or hosted CI run.

**[Drive release folder](https://drive.google.com/drive/folders/1U1sLobzYpQ2zij317rJi1K4bRUpa2M3T)** · **[Current Google Docs results](https://docs.google.com/document/d/1LNOUIqiOGy5YaHzvDvolrYv2Q8FcbrZSsT0eOIjE5Y4/edit)**

```sh
python -m pip install -r analysis/conservative_localisation/requirements.txt
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s analysis/conservative_localisation -p 'test*.py' -v
OPENBLAS_NUM_THREADS=1 python analysis/conservative_localisation/run.py
python analysis/conservative_localisation/make_figures.py
```

## Source reproduction and finite 3D bridge tests — 25 October 2026

**[Source reproduction and finite 3D bridge-eviction tests](docs/reproduction_and_bridge_results_20261025.md)**

An earlier project notebook containing exported Harju model means has been recovered and independently re-executed. All 58 supplementary Table S2 estimates reproduce within 1.72e-12 minutes. The recovered 100-kb ahead-window profiles give mean relative compression of 5.3844% over both arms at 30–75 min. These are derived inferred-model exports, not newly acquired raw data; the original HDF5 has not been re-downloaded or rehashed.

A finite 3D Gaussian-chain calculation tests single-bridge eviction using mean Euclidean segment distance. Under tension, bridge removal can produce local extension and neighbouring compression without prescribing either deformation. At an illustrative setting: +10.0068% in the released span, -1.5507% outside. The compression disappears without prestretch and is broad on both flanks: this model does NOT yet explain the localised fork-front profile. This is distinct from the history-driven multi-bridge calculation in `analysis/bridge_mechanics/`.

A balanced force calibrated to the same mean distance has unchanged covariance, whereas bridge removal increases centred vector variance by 12.8% at that scale. This distinguishes the two stipulated harmonic models under fixed noise, not arbitrary biological mechanisms. Other-scale mean differences are less than one percentage point.

**[Code and run commands](analysis/reproduction_bridge_tests/README.md)** · **[Source provenance](analysis/reproduction_bridge_tests/inputs/provenance.json)** · **[Numerical summaries](analysis/reproduction_bridge_tests/results/)**

The previous execution record reports 35 new tests and 27 checks rerun from supplied archives. These were not relabelled as newly executed in the 26 October update. Large figures and profile tables regenerate from the commands below.

```sh
python -m pip install -r analysis/reproduction_bridge_tests/requirements.txt
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s analysis/reproduction_bridge_tests -p 'test*.py' -v
OPENBLAS_NUM_THREADS=1 python analysis/reproduction_bridge_tests/reproduce.py
OPENBLAS_NUM_THREADS=1 python analysis/reproduction_bridge_tests/run_bridge.py
python analysis/reproduction_bridge_tests/plot_results.py
```

The figures use dark backgrounds, the Okabe–Ito palette, no decorative images and no chart gridlines. Computation is in reduced units; no biological time calibration is claimed.

## Research question

Can replication-induced changes in binding generate the observed structural response through a specified mechanical action, and which observations distinguish that action from transmitted forcing or topological remodelling?

The research programme remains broader than the eight-minute talk. The immediate story is: reproduce a source result, derive a deformation rather than prescribe it, test a competing explanation, and state the failed prediction. NAPs can generate mechanics; they are not a mutually exclusive alternative to mechanical explanations.

## Earlier work and reading

- [Adversarial review and prior-art assessment](docs/adversarial_review_20261025.md), with [force-conditioned WLC and observable controls](analysis/presentation_adversarial_controls/).
- [Uploaded-source revision](docs/uploaded_sources_revision_20261025.md), with [history-aware replication–eviction and measured-mechanics controls](analysis/source_grounded_revision/).
- [Methods/supplement review](docs/deep_literature_supplement_audit_20261025.md), with [force/preferred-strain equivalence](analysis/linear_source_equivalence/).
- [23-work literature synthesis](docs/literature_review_wake_20261025.md), [annotated reading ledger](literature/replication_wake_20261025/READING_LEDGER.md) and [additional access ledger](literature/deep_reading_20261025/READING_AND_ACCESS.md).
- [Moving-deformation null](analysis/wake_null_model/), [single-field and background controls](analysis/mechanism_discrimination/), [conservative NAP audit](analysis/nap_binding_checked/), [coupled NAP–load pilot](analysis/coupled_front/) and [earlier explorations](analysis/steering/).
- [Earlier mathematical execution audit](docs/math_audit_and_status.md).

Earlier statements that no structural profiles were accessible are superseded by recovery of the old notebook exports. Full HDF5 verification, additional genomic spans and orientation/configuration diagnostics still require the original summary and sampled configurations. Source-version reconciliation beyond the supplied April 2025 main paper remains open.

## Presentation artifacts

[Dark presentation and report release — 24 October](releases/2026-10-24-dark/README.md). The visual deck predates the scientific revisions and has NOT been silently replaced. See the results reports for the revised 480-second narrative; the older claim that opposite speed trends uniquely distinguish mechanisms is superseded.

## Licensing and evidence boundaries

Code and workflows: Apache-2.0. Original documentation and figures: CC BY 4.0. Third-party papers and data are not relicensed; see `THIRD_PARTY_NOTICES.md`. Source numbers are attributed and are not new experimental measurements.

The completed results are source-statistic reproductions and conditional mechanism tests, not a rerun of the full MaxEnt inference, a whole-chromosome MD experiment, an explicit twist–writhe simulation, an experimental validation or a novelty certification.
