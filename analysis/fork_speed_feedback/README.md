# Fork-speed feedback and parent-load export

Conditional one-fork effective-load model. This tests a previously imposed-speed assumption; it does not modify the existing NAP model, supply a chromosome geometry law or fit biological data.

```bash
python -m pip install -r analysis/fork_speed_feedback/requirements.txt
python -W error::RuntimeWarning -m unittest discover -s analysis/fork_speed_feedback -p 'test*.py' -v
python analysis/fork_speed_feedback/run.py
python analysis/fork_speed_feedback/make_figures.py
```

`model.py` contains independent analytical and finite-volume solutions, evolving-speed transport, and explicit production/removal/export ledgers. `run.py` executes the complete grid and checks. `make_figures.py` produces dark, grid-free Okabe–Ito PNG/PDF/SVG figures.

Thirty-two new tests passed locally. The module is self-contained. The project-wide suites and hosted CI were not rerun. All physical numbers and motor laws are illustrative; load is normalised by an unknown motor-sensitivity scale. The transfer fraction is not a measured precatenation fraction. A hard finite stall is absent from the chosen smooth motor laws.

The main conclusions are: allowing slowdown reduces the peak and broadens the inhibited profile relative to a matched fixed-speed control; an ahead-load plateau can coexist with cumulative export; transport, removal and export can be exactly confounded even with the entire steady profile and speed known.

See [derivation and source boundaries](../../docs/fork_speed_feedback_20261031.md) and `results/summary.json`. Source reading: Harju DOI 10.1101/2025.04.03.647011; Guo DOI 10.1016/j.cell.2018.08.029; Jia DOI 10.1038/s41467-025-65567-5; Retzer DOI 10.1126/sciadv.adx4089. No source dataset is bundled or relicensed.
