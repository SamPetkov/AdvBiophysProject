# Contributing

1. Keep **input data**, **model assumptions**, **derived quantities**, and **biological interpretations** separate.
2. Every model parameter must carry units and a provenance field: measured, literature-derived, fitted, or illustrative.
3. Numerical scripts must expose a deterministic seed where randomness is used.
4. A result is not called a prediction unless the observable was not used to calibrate the relevant parameters.
5. Do not commit third-party PDFs or large raw datasets unless their licenses and storage terms explicitly permit it.
6. New scientific claims should include a minimal reproduction command and a machine-readable result file.
