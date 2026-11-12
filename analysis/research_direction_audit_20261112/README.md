# Audit of the original GitHub supercoiling direction

This is a bounded evidence/design check, not a new mechanical production run.
Read [the synthesis](../../docs/SUPERCOILING_TEST_DIRECTION_20261112.md) and
[proposed next implementation/pilot brief](../../docs/LOCALIZED_SUPERCOILING_BRIEF_20261112.md).

Using the existing pinned sampling environment, choose a new output directory:

```bash
python analysis/research_direction_audit_20261112/run.py --output .cache/research_direction_audit_new
```

The script independently runs three old scoped suites in separate processes
to avoid their common module-name collisions. Each subprocess has a
120-second cap and BLAS/OpenMP threads limited to one. The retained run passes
14 source-grounded, 6 coupled-front and 12 discrimination checks (32 total).
It then rechecks 16 existing mechanical excerpt rows and 48 small constrained
quadratic twist fixtures. No new stochastic production or biological fit is
performed. Output includes exact commands, code/input/log hashes and limits.

The original Table S1 workbook is not redistributed or freshly authenticated.
Only existing numeric excerpts are reused, preserving two summary discrepancies
and unknown pairing. The new fixture checks are separate from analytical
proof, geometry sampling, convergence and a molecular mechanism claim.
