# Source-grounded mathematics review and presentation repair

Read [the mathematical audit and honest execution ledger](../../docs/math_audit_and_status.md).

The current native presentation was edited in place: the generated title illustration and overlays were deleted, tight headings reduced, short text boxes repaired, dense statements shortened, and the Gaussian-chain statistic relabelled as separation of mean axial positions.

[Corrected native Google Slides](https://docs.google.com/presentation/d/1O0YC5qvx2BrSvyhxBRMSrtWRh3TsNrbsRve7XUD7agk/edit)

The original dark-release bundles remain historical snapshots; they are not silently presented as containing this repair. No new biological fit is claimed. In particular the source HDF5 has not been acquired.

## Tests rerun

- 8 retained analytical/release tests.
- 6 coupled-model unit tests.
- 8 new tests in `analysis/steering/test_math_audit.py`.
- 16,000 paired free-chain samples and analytical calculations, reproducing stored tables byte-for-byte.
- Six matched-progress speed/control runs and three refinement runs.
- Four Part 6 scenarios, its 88-point scan, and 160/320/640 refinement.

```sh
python -m unittest discover -s analysis/steering -p 'test_math_audit.py' -v
python -m unittest discover -s analysis/coupled_front -p 'test_model.py' -v
```

These validate specified calculations, not the biology or full Harju inference pipeline. The audit separates executed toys/reduced models from unperformed raw-data fits, actual-ensemble bounds, genomic association tests and topology-resolving MD.

Printed source issues are documented with exact sections and mathematical corrections, without claiming that the authors' implementation has the same errors. Source analysis is pinned to the supplied 8 April 2025 main PDF and supplement.
