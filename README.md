# AdvBiophysProject

Research on the replicating *Caulobacter crescentus* chromosome, based on Harju et al. and its supplementary material. This is the chromosome-biophysics project, not the separate structural-arch/FEM project.

## Start here — 5 November 2026

**[Research brief](START_HERE.md)** · **[Concrete next steps](docs/NEXT_STEPS.md)** · **[Editable discussion brief on Drive](https://docs.google.com/document/d/1WhX-XMfEfu4oqWMP2BmO91m2r2gvfSZab1Bm7W1Tinw/edit)**

The central question is whether a physically specified NAP–topology mechanism can explain chromosome deformation without hiding missing physics in a freely fitted amplification coefficient. Distinguish protein occupancy, an effective torsional-load variable and the mean Euclidean segment-distance observable.

## Evidence and current work

| Material | Status / purpose |
|---|---|
| [Source reproduction](docs/presentation_science_20261031.md) | Recorded Figure 4C reconstruction; not a raw Hi-C/MaxEnt rerun. |
| [Structural benchmark](docs/structural_benchmark_20261031.md) | Same-observable comparisons; retrospective transfer and simple baselines. |
| [Conservative recruitment](analysis/kinetic_channels/README.md) | Source-motivated protein accounting; numerical rates are hypotheses. |
| [Collective-amplitude audit](analysis/collective_capture/README.md) | Conditional Gaussian readout, not an identified loop or plectoneme mechanism. |
| [Ranked research assessment](docs/research_priorities_20261105.md) | Completed results versus proposed work; evidence and novelty boundaries. |
| [Scope and historical corrections](PROJECT_SCOPE.md) | Prevents overinterpreting mechanical controls. |

## Reproduce the latest audit

Download the [5 November input/results archive](https://drive.google.com/file/d/1d7nf1IKeqsBYeibdBWDwzEghFCXz53g7/view), then from the repository root:

```sh
python -m pip install -r analysis/collective_capture/requirements.txt
python analysis/collective_capture/prepare_inputs.py /path/to/Harju_Research_Priorities_2026-11-05.zip
python -W error::RuntimeWarning -m unittest discover -s analysis/collective_capture -p 'test*.py' -v
python analysis/collective_capture/audit.py --figures
```

The setup helper verifies the exact input checksum, extracts only the named CSV and refuses to overwrite different local data. This verifies retained project bytes, not the authors' original HDF5. The handoff reran 16 audit tests and added eight setup tests: 24 passed locally. No new biological calculation or full-repository/hosted-CI verification is claimed.

## Collaboration and presentation

[Shared scientific record](https://docs.google.com/document/d/1LNOUIqiOGy5YaHzvDvolrYv2Q8FcbrZSsT0eOIjE5Y4/edit) · [Results folder](https://drive.google.com/drive/folders/1U1sLobzYpQ2zij317rJi1K4bRUpa2M3T) · [Existing presentation](https://docs.google.com/presentation/d/1g_b5EhHpnRHVTFhJcXIcbZ6FzvvFp6UPpYzgFHfrehk/edit).

The brief is for selecting the next mechanism, inputs and division of work; owners and dates remain to be agreed. The visual presentation is unchanged. Its detailed historical analyses remain accessible in [the preserved previous README](README_history_20261105.md), which retains the earlier links and dated execution records.

## Licensing and limits

Code: Apache-2.0. Original writing and figures: CC BY 4.0. Third-party content is not relicensed; see `THIRD_PARTY_NOTICES.md`.

The intended revised paper version and original HDF5/configurations remain unresolved. Neither conserved protein nor a good fit identifies a biological mechanism. No complete chromosome MD, explicit twist–writhe simulation or novelty certification is claimed.
