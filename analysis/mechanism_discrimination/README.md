# Mechanism-discrimination checks

This module contains synthetic null models, not fitted Harju data. See [the selection note](../../docs/mechanism_selection_20261025.md) for derivations, source boundaries and the recommendation.

```sh
python -m pip install numpy scipy
python -m unittest discover -s analysis/mechanism_discrimination -p 'test_*.py' -v
python analysis/mechanism_discrimination/run_examples.py
```

Twelve tests passed locally on 25 October 2026 with Python 3.13.5, NumPy 2.3.5 and SciPy 1.17.0. They include an independently implemented finite-difference boundary-value solver and independent quadrature for the causal filter. They are numerical implementation checks, not formal proof certificates or biological validation. Hosted CI status is not asserted.

The full-line field is a mathematical rival, not a complete chromosome-replication model. Its two-sided lengths were already in the earlier steering code; this pass makes the non-identifiability implication explicit. The new functions add the mechanical-filter solution, background counterexample, double-ratio normalization and spatial-window diagnostics. Existing model source and presentation files are unchanged.
