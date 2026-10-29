# Chromosome project papers and reports

## Current extension: 29 October 2026

`kinetic_channels.tex` is a self-contained scientific note on equal-affinity kinetic channels, with the finite-pool proof, a finite-pulse result, moving-fork controls and independent refinements. Read [the accompanying source-grounded report](../docs/kinetic_channels_20261029.md).

```bash
python -m pip install -r analysis/kinetic_channels/requirements.txt
python analysis/kinetic_channels/run.py
python analysis/kinetic_channels/expand.py
python analysis/kinetic_channels/make_figures.py
cd paper
pdflatex kinetic_channels.tex
pdflatex kinetic_channels.tex
```

The compiled note and all figures are also provided in the dated Drive ZIP. This extension tests occupancy kinetics; it is not a fitted chromosome-geometry paper. The earlier reports below are preserved as historical model records, not silently presented as the latest implementation.

## Retained 24 October pilot report

`main.tex` reports the coupled-model pilot, not the earlier prospective scaffold.
It is not a fitted biological paper. The compiled five-page report is in the dated
Drive folder and distribution ZIP. Generate figures before compiling:

```bash
python -m pip install -r analysis/coupled_front/requirements.txt
python analysis/coupled_front/run_experiments.py
cd paper
pdflatex main.tex
biber main
pdflatex main.tex
pdflatex main.tex
```

`report.tex` retains the earlier broader exploration report. Its claims should be read with the subsequent scope and adversarial corrections in `docs/` and `PROJECT_SCOPE.md`.

Collaborator authorship remains to be agreed. New measurements, quantitative biological fitting,
full MD and source-version reconciliation are not claimed.
