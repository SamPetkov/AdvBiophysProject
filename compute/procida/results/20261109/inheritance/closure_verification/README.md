# Verified close-out after the interrupted chat

The confirmed inheritance experiment is complete and its saved-data workflow
works from a clean source snapshot. [Closure receipt](closure.json) pins
commit `4ca357b` and the exact Git archive SHA256 (876 tracked files).
No `.git`, local cache, compiled extension or previously generated HDF5 file
was included in that snapshot. The documented Python environment was reused.

`verify_inheritance.py` passed from that snapshot:

- 25 tests: 14 closed-domain geometry/energy, 5 author-source provenance and
  6 inheritance/readout checks.
- All 104 native generations, 832 arrays, 100 inheritance links and the
  recorded source parameters validate; scientific CSV/JSON outputs and
  distribution array bytes reproduce exactly.
- All eight 3D input files regenerate with 32 exact logical datasets. HDF5
  container bytes are not required to match across regenerations.

A deliberate negative control flipped only the last byte of
`lineage_02/generation_10.npz` **in the isolated snapshot**. Verification
returned code 1 and `ValueError('Native NPZ byte hash differs')`, as required.
[The failure receipt](expected_corruption_failure.json) records this expected
rejection; it is not an unexplained failure of the scientific dataset. The
snapshot's original bytes were restored and checked. Working project inputs
were never modified.

`audit_script.py.txt` archives the executed harness for inspection. It was
run from the repository's `.cache` directory and uses fresh, fixed output
paths; it is not a directly runnable entry point at its archival location.
The supported repeatable command is:

```bash
python compute/procida/verify_inheritance.py --output .cache/verify_inheritance_new
```

Choose an unused output path. The verifier writes its test logs, analysis,
eight HDF5 inputs and final pass/fail receipt. No new stochastic trajectory,
GPU or cluster is needed. `slurm_final_status.txt` independently confirms
that jobs 68155–68158 all completed with exit `0:0` and none remains running.

GitHub Actions now includes this command and triggers on `compute/procida/`
changes. [Fresh hosted status](hosted_ci_status.json) for commit `4ca357b`
confirms all three jobs were stopped before execution by the account's
billing/spending gate. No hosted green result is claimed; billing settings
were not changed. The local clean-snapshot and Procida checks passed.
The bounded inheritance control is closed; equilibrium, new 3D production
and molecular GapR identification remain open scientific work.
