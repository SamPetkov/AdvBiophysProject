# History-driven multi-bridge Gaussian network

Retained from the local 25 October reproduction/bridge ZIP, integrated without replacing the distinct `../reproduction_bridge_tests` fixed-endpoint single-bridge model.

The source-style periodic replication-eviction density drives bridge strengths on a fixed one-arm harmonic backbone with soft anchors and confinement. The readout is mean Euclidean segment distance, not RMS. This is an illustrative reduced-unit model, not GapR-specific bridge calibration, whole-chromosome MD or explicit supercoiling.

Run `python -m unittest discover -s analysis/bridge_mechanics -p 'test*.py' -v`, then `OPENBLAS_NUM_THREADS=1 python analysis/bridge_mechanics/run.py` from the repository root. The runner regenerates the full scan, profiles, refinements and instantaneous-rebinding control into `results/`. 22 retained tests passed locally on 26 October 2026. Large tables and figures from the prior execution are also preserved in the untouched ZIP on Drive.

The original 36-case grid produces the two signs but broad compression rather than a preferentially compressed immediately-ahead band. The follow-up is `../conservative_localisation/`: a protein-conserving allocation sensitivity, not a biochemical fit.

Source: Arias-Cartin et al., DOI 10.15252/embj.201695513, Fig.8/Methods. Structural observable: Harju et al., DOI 10.1101/2025.04.03.647011, supplied April 2025 text, Eqs.3-4. Density-to-bridge mapping is our added hypothesis.
