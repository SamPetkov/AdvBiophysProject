# Implemented pilot report

`main.tex` now reports the coupled-model pilot, not the earlier prospective scaffold.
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

Collaborator authorship remains to be agreed. New measurements, quantitative fitting,
full MD and latest-version reconciliation are not claimed.
