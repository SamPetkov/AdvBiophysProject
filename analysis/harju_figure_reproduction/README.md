# Figure-level reproduction retained as an independent check

This module reconstructs the rounded 16-minute Fig.4C fit from six vector markers in the supplied April 2025 PDF. It is not the stronger recovered-export Table S2 reproduction in `../reproduction_bridge_tests`, and it does not replace that work.

Run `python -m unittest discover -s analysis/harju_figure_reproduction -p 'test*.py' -v` and `python analysis/harju_figure_reproduction/reproduce.py`. Use `--pdf /path/to/exam_paper.pdf` only to repeat the version-specific vector extraction. The source PDF is not redistributed. The default uses the retained six-point CSV.

The independent CurveFit v0.6.1 n=1,m=1,withconst equivalent gives 15.963191 minutes, rounding to the source's 16 minutes. Direct nonlinear least squares has a different objective. Four post-replication points cannot assign a molecular rate.

8 retained tests passed locally on 26 October 2026. The source manifest pins the PDF, upstream code and dependency version. See `docs/sync_and_localisation_20261026.md` for the current provenance hierarchy.
