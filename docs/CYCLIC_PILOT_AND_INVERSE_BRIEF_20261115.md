# Next tests: local sampling and the torque solution space

15 November 2026. **Proposed; awaiting confirmation.** Base `8366ea7`.
This follows the user's request to assess Raphaël's interpretation and continue
testing. The [interpretation review](RAPHAEL_MECHANISM_REVIEW_20261115.md)
and [completed mathematics](SIGNED_SUPERCOILING_DERIVATIONS_20261115.md)
are prerequisites. The old production and the completed deterministic study
are closed records; their budgets are not silently extended.

## Question, outputs and scientific acceptance

1. Does adding correctly accepted cyclic material-registration moves improve
   material-local distance sampling per wall time at matched crankshaft work,
   while preserving the declared target? What global failures remain?
2. Across the existing force-clamped parameter cases, how many torque/linking
   solutions can produce the same prescribed extension change, and which
   assumptions remove or preserve that ambiguity?

Deliver source/measure arguments, a validated separate pilot implementation,
fixed-count native trajectories and diagnostics, a torque-solution table and
up to three figures. Preserve failures and return an incomplete outcome when
caps or correctness gates fail. No favorable sign, speedup, convergence or
unique biological torque is assumed to exist.

## A. Target/support and correctness gate before physical proposals

Declare the theoretical target on the continuous hard-clearance component
containing the planar unknotted circle, using a specified symmetric
closure-conditioned product bond-direction measure. Both tested algorithms
are intended to preserve this same measure/target. This does not assume their
discrete reachable classes exhaust that component; equality with the older
campaign's actually reachable class remains unproved.

Complete the local crankshaft measure argument by conditioning on the moved
arc's endpoint displacement: rotation about that fixed displacement is a
stabilizer rotation of its conditional bond-direction measure. Audit the
existing screened-path reversal condition, including wrapped arcs, symmetric
angle probabilities and floating-point failure modes. Distinguish this
stationarity argument from irreducibility and mixing claims. If an invariance
obligation cannot be discharged, stop the stochastic pilot and report the
exact missing step; the deterministic inverse work may proceed separately.

Reuse the proved cyclic rule T_k(x)_i=x_(i+k mod n), with all material arrays
held fixed and uniform k including zero. Accept with min(1,exp[U(x)-U(T_k x)]).
Do not rotate the material patch, impose unit patch acceptance, or identify a
cyclic proposal with physical DNA dynamics. Rg and writhe are unchanged by a
cyclic move; the fine global problem is a deliberate negative control.

Add separate code without modifying frozen production kernels/recording.
Before the pilot, require finite-orbit detailed balance and weighted-estimator
fixtures, inverse/support tests, exact or <=1e-10 parity with the old kernel
when cyclic moves are disabled, accepted/rejected-state recording, independent
energy checks (<=1e-9 kBT; writhe <=1e-10 turns), restart/seed/accounting checks,
and worker-cap termination checks. Failed preparation fixtures are retained;
only a corrected and completely passing version may be frozen for sampling.

At most three numerical validation commands, each <=120 s and one worker.
At most 2,000 newly executed validation proposals total; they are fixture
trajectories and are not used as equilibrium evidence.

## B. Fixed pilot comparison

Governing mechanics: unchanged closed equilateral rod, L=1, A0=0.1L,
C=0.2L, H=0, actual model linking N=2, nonadjacent clearance >0.003L,
same arithmetic interface convention and existing symmetric local/global
crankshaft mixture with max sweep depth 6. Energies in kBT; N and writhe
in turns; no force clamp, physical clock, moving fork, enzymes or confinement.

Two preselected cases:

- n=48, `patch_fixed`: quarter patch multiplies A by 1.6626188030963334;
  this targets the material-local bottleneck and retains its Rg warning.
- n=96, `bare_fixed`: homogeneous material; this checks the known global
  mixing problem that cyclic relabeling does not directly alter.

Each case has four fixed initial states from the corresponding original
production chains' step-450,000 endpoints. Authenticate database hashes,
chunk records and coordinates before use. The two methods receive matched
initial coordinates; no initial-state replacement or favorable selection.

Methods:

- Plain: 100,000 crankshaft attempts per chain.
- Hybrid: the same 100,000 crankshaft attempts, plus one cyclic attempt
  after each four crankshaft attempts: 25,000 cyclic attempts per chain.

There are 16 pilot chains: 2 cases x 2 methods x 4 streams. This is matched
**crankshaft work**, not equal total proposal counts. Count every cyclic
attempt, warmup attempt, rejection, recording cost and wall-time overhead.
Report both ESS per crankshaft attempt and ESS per wall second.

Each chain discards the first 20,000 crankshaft attempts (and the corresponding
5,000 hybrid cyclic attempts). Record at every 100 completed crankshaft
attempts, after any due cyclic move: 800 retained observations per chain.
Save actual geometry every 1,000 crankshaft attempts, including warmup.
Keep eight existing tracked observables and the full quarter/half chord
profiles; origins are correlated readout coordinates, not extra replicas.
RNG states and counters are restartable, with canonical 100-crankshaft chunks.

Fix case index 0/1 in the order above, method index plain=0/hybrid=1, chain
index 0..3. SeedSequence root = 202611150000+10000*case+100*method+chain;
spawn separate local-proposal and cyclic-proposal streams. Fix seed streams
and source hashes before the first pilot block. Do not reseed or retune.

Pilot totals: 1,600,000 crankshaft attempts plus 200,000 cyclic attempts,
of which 320,000 crankshaft and 40,000 cyclic attempts are warmup. Execute
four batches of four independent CPU workers, one batch per case/method,
each capped at 600 s. A cap/invariant failure stops this pilot, retains all
receipts/partial native outputs and is not automatically retried or extended.

Use rank/folded split Rhat<=1.01, bulk/tail ESS>=400, four streams and no
constant chain/half-chain. Report all eight tracked diagnostics and all local
profiles for each case/method. Gates remain prerequisites to any equilibrium
mean/interval; descriptive efficiency numbers do not override them. The small
pilot is not powered to prove a universal sampler speedup. Failure to improve
is a valid result. Do not infer a GapR compaction mechanism from this sampler
comparison or replace the original production estimates/gates.

Analysis: one <=120-s command, <=1 CPU worker. No additional proposal count,
ladder, patch factor or threshold may be selected after looking at outcomes.

## C. Deterministic inverse solution space

Reuse all 72 archived `two_phase.py` cases and their existing force, A, C, P,
H and 11.1-kb contour/reference assumptions. Keep the distinction between
bare-reference N and mechanical excess n=N-H, and retain all low-force,
melting/end-loop and force-clamp validity caveats from the completed study.

For each initial sigma in {-0.02,-0.03,-0.04,-0.06}, seek roots for prescribed
relative axial-extension changes e in {-0.10,-0.05,+0.05,+0.10}. These targets
are illustrative tether perturbations, not fits to Harju's distance signal.
Use the analytical quadratic/linear branches to invert z=(1+e)*z_initial.
Retain both mechanical signs where admissible and impose only the declared
nonnegative applied increment N>=N_initial and the prior sigma grid range
[-0.060,+0.080]. Report no-root, zero-baseline, flat/nonunique and out-of-range
cases explicitly. Zero baseline makes this relative readout undefined.

Cross-check each retained root with the unchanged forward law at rtol=1e-5,
atol=1e-7 nm, including branch limits and step/roundoff sensitivity. At most
2,500 new forward-equilibrium evaluations, one <=120-s numerical command,
one CPU worker. Archive every candidate, exclusion and failure. Report ranges
as solution sets conditional on a chosen grid, not statistical uncertainty.

Ask whether the same normalized extension change can arise at different
torques or turn increments under the declared unknown materials/forces.
This characterizes identifiability; it does not infer in-vivo fork torque.
Do not equate this axial observable to the closed-ring chord or Harju's
mean Euclidean genomic endpoint distance.

## Cost, provenance, non-goals and checkpoint

Expected sampling roughly 5–15 minutes based on archived local timings;
new overhead is uncertain. Hard numerical wall caps sum to 3*120+4*600+
120+120 = 3,000 s (50 minutes); at most four sampling CPU workers and one
worker for deterministic/validation analysis. Source preparation/writing and
Git publication are outside those numerical timings. No GPU, cluster job,
credit purchase or automatic continuation beyond a cap is included.

Use a fresh `analysis/cyclic_inverse_pilot_20261115/` code/results location,
separate source snapshots, immutable input hashes and approval/run receipts.
Keep earlier native databases, manifests, diagnostics and result files intact.
Publication of progress/results on GitHub is included after confirmation.

Non-goals: an exhaustive mechanical parameter campaign, negative-link duplicate
production under the achiral symmetry, a unique cellular torque estimate,
explicit binding/replication/precatenane dynamics, a changed physical clock,
or a full Purohit boundary-value solver. A larger response grid or chromosome
coupling requires a new evidence-based brief after this pilot.

**Confirm or amend this brief before implementation and stochastic execution.**
The user's supplied AGENTS.md requires this checkpoint for the new sampling
algorithm and investigation. No new pilot or inverse run was launched during
preparation of this document.
