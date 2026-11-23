# Verification scripts for the round-4 review of Gemini's work

Supports `docs/CARBON_REVIEW_ROUND4_20261123.md`. Written and run on 23 Nov 2026 by our review (not by Gemini). The scripts were run from a scratch folder; outputs (`.out`, `.json`, `.log`) are the ones they produced.

- `gdna_check/`: independent re-fit of the asynchronous copy-number model to the GSE45966 gDNA RPKPM files and comparison with the Hi-C column sums.
  - Reads the gDNA files cached by Gemini in `analysis/external_validation_20261121/geo_cache/`; SHA-256 checked against its manifest.
  - Reads the authors' raw Hi-C maps through `analysis/fork_dispersion_20261117/fork_dispersion.py` conventions.
  - Scripts: `a_inspect.py` (format, spikes, coordinates), `b_fit.py` (fits and profile over a), `c_profile_dip.py` (Hi-C/gDNA ratio), `d_forks.py` (implied fork positions), `e_extra.py` (window dependence, model-light ori/ter bound), `f_symaxis.py` (ori position).
- `covt_check/check_covt.py`: reproduction of Gemini's Phase-1 numbers and the leakage tests (marginal-only predictor, oracle-marginal normalisation, decomposition).
  - It imports a scratch copy of Gemini's `analysis/scale_mechanisms_20261121/run_phase1b_tournament.py` and `scale_mechanisms_model.py` with `ROOT` patched; those copies are Gemini's code and are not included here.
