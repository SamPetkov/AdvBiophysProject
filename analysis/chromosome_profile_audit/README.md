# Data-first fork-local compression check

This module compares recovered Harju inferred-model means; it does not fit any polymer or molecular model. It provides a chromosome-specific target for subsequent hypotheses.

```sh
python -m pip install numpy
python -m unittest discover -s analysis/chromosome_profile_audit -p 'test*.py' -v
python analysis/chromosome_profile_audit/compare.py
```

The committed input was extracted from the retained `Harju_Explorations.ipynb` (10 October project notebook). To regenerate it from that notebook:

```sh
python analysis/chromosome_profile_audit/compare.py --extract-notebook /path/to/Harju_Explorations.ipynb
```

Only a literal dictionary is parsed; no notebook code is executed. The source `relative_extension` and `fork_positions` CSV strings must match their recorded SHA256 values. The archive/document hashes do not authenticate the authors' HDF5, which was not freshly downloaded.

At 30, 45 and 60 minutes, both arms have more negative mean relative extension 30-100 kb ahead than 200-300 kb ahead. Full 40-kb local segments must fit in the appropriate half of the unreplicated region. At 75 minutes there is insufficient space; those comparisons are excluded. The 10-minute profiles are retained as an early-time control.

`results/comparison.csv` contains the nominal analysis and fork-registration offsets of -20, -10, 0, +10 and +20 kb. Offsets and bands are exploratory diagnostics, not a measured uncertainty distribution. These are correlated inferred-model means, not independent biological samples; no statistical confidence interval is produced. There is no physical calibration between these genomic windows and the older dimensionless DNA-crosslink networks.

See the root `PROJECT_SCOPE.md` for the corrected research hierarchy and biological evidence boundaries. Source: Harju et al., DOI 10.1101/2025.04.03.647011, supplied main paper Eq. (3)-(4), Fig. 4; SI sections 7.1-7.3. Source analysis commit is recorded in `PROVENANCE.json`.
