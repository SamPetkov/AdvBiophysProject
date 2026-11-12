# Follow-up: resolve the failed fine-baseline size gate

12 November 2026. Starting checkpoint `7998433`; this is a limited follow-up
under the confirmed closed-domain work and
[existing sampling brief](SAMPLING_BRIEF_20261110.md), whose compute section
permits a bounded continuation to resolve an exposed mixing failure. The
user has requested continued experimentation. No new Hamiltonian is added.

## Exact question and deliverables

Does one fixed extension of the four 96-vertex **baseline** chains resolve
the failed radius-of-gyration/chord diagnostics? On the 400,000-proposal
history, the worst Rhat was 1.01390 and minimum bulk ESS 375.0. Writhe and
energy passing did not establish mixing of the geometric observable.

Deliver a source-pinned end-chunk replay/cost receipt, preserved native
prefixes, the extended arrays, unchanged diagnostics and a report of whether
the original failure persists. Compare the new baseline with the frozen
material-control groups without pretending their simulation budgets match.
Keep every original dataset and failed gate unchanged.

## Fixed definitions, inputs and scope

- Four existing chains from
  `Supercoiling/results/sampling_recovered_n96_baseline_20261110`.
- Product bond-direction sphere measure conditioned on polygon closure and
  the noncrossing component reached from a circle; contour `L=1`, 96 equal
  bonds, clearance radius `0.0015 L`, `A/L=0.1`, `C/L=0.2`, actual linking
  `N=2`, natural shift zero. All are the existing dimensionless control.
- Use the exact archived Hamiltonian, proposal mixture, seeds, 1000-proposal
  chunks and 50-proposal recording grid. Include rejected states. Restore
  proposal RNG state and continue from each authenticated endpoint.
- Targets: signed writhe (turns), total/bending energies (`kBT`), radius of
  gyration and mean `L/4` Euclidean chord (units `L`). No biological clock,
  GapR concentration calibration or Harju 40-kb interpretation.
- This addresses mixing at one mesh. It cannot erase the separately measured
  mesh dependence, prove ergodicity or justify chromosome-scale coupling.

## Methods and acceptance

1. Authenticate parent source/arrays and the recorded NumPy 2.3.5 / Numba
   0.68.1 environment. Replay each chain's last 1000 proposals from its saved
   starting frame. Cross-platform tolerances are declared in
   `probe_sampling_resume.py`; future trajectories are not promised bitwise
   identical across compiler/platforms.
2. Measure replay cost after JIT startup. Choose exactly one additional count
   from 400,000, 200,000 or 100,000 proposals per chain before production:
   `30 seconds + 2.5 * worst measured seconds/proposal * count <= 520 seconds`.
   Record the selected count. If no count fits, stop before production.
3. Run at most four CPU workers under the existing 600-second wall cap.
   Preserve a partial receipt if interrupted; do not label it complete.
4. Verify every retained prefix bytewise, final invariants and saved-frame
   observables with the independent archived NumPy code. Diagnose all five
   scalar observables with the original rank/folded `Rhat <= 1.01`, bulk/tail
   ESS >=400, four chains and no stuck halves. Do not change thresholds.
5. Report means and Monte Carlo errors with their assumptions. A targeted
   fixed-block extension is diagnostic-driven; no exact confidence-coverage
   or biological significance claim follows. Withhold interpretable contrast
   intervals unless every tracked scalar passes in both groups.

The extended baseline has more proposals than the frozen control groups.
Any combined analysis must state per-group counts, authenticate each source
and retain identical within-group save grids. Do not trim histories, copy a
baseline twice or silently bypass the existing merger's equal-budget rule.

## Cost, stopping point and future checkpoint

Setup and cheap replay precede the cost gate; production has one 600-second,
four-worker cap. No cluster job, GPU campaign, altered bending calibration,
replica exchange, new protein law or whole-chromosome production is included.
If this one extension still fails, report failure and propose a new concrete
algorithm/compute brief before a broader campaign. A new Hamiltonian or
substantial multiscale model requires its own confirmation checkpoint.

## Measured gate and fixed execution choice

The four archived end-chunk replays passed on the current Windows runtime;
maximum coordinate disagreement was `4.29e-14 L` and energy disagreement
`2.40e-11 kBT`. The cost rule selects **100,000 additional proposals per
chain**, making **500,000 total** per chain. Its conservative projected
wall time is 304.03 s. This count is fixed before production; there will be
no second extension triggered by the resulting diagnostics in this study.
The extension driver's JSON writer now explicitly uses LF so Git cannot
silently change receipt bytes at check-in. The sampler/Hamiltonian files
and transition rule are unchanged.

**Executed outcome:** all four extensions completed in 129.81 s. Size ESS
improves but size Rhat still fails. No second extension was started.
[Results and exact validation](PROGRESS_20261112.md).
