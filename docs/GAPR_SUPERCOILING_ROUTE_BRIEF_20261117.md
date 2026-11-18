# Making the GapR / supercoiling explanation testable: research brief

Draft for confirmation, 17 November 2026. Base inspected: `f188a79` (= `origin/main`).
Nothing was rerun for this brief. Numbers marked *(hand estimate)* are arithmetic
from stated inputs, not model outputs. Literature marked *(to verify)* has not
been checked in this pass.

## 1. Where the supercoiling branch stands

Read from the repo and the shared Drive:

- **Reproductions are solid** (Fig. 4C/4D, Table S2, deposited 1D/3D source runs).
- **Force-clamp mechanics** (`Supercoiling/two_phase.py`): tether extension, not
  Harju's observable.
- **Closed-ring rod Monte Carlo** (48/96 segments, 14.4 M + 1.8 M proposals):
  fixed-link interactions inconclusive; most groups fail mixing gates. At bare
  A = 40 nm the ring is ~1.2 kb and its quarter chord ~294 bp. Mapping that
  chord to 40 kb needs A ≈ 5,440 nm (`NUMERICAL_MATH_RESULTS_20261115.md`).
  This route cannot reach the 40-kb statistic without a coarse-graining step
  that has not been built.
- **Coupled front** (`analysis/coupled_front`): effective load `s` with no units
  and imposed geometry gains A, B. It is not a superhelical density.
- **Drive (new, 15 Nov):** `Literature_Values.docx` (teammate) collects σ0,
  stall torque, topological-domain size, GapR mechanics and topo-stimulation
  values. The `Supercoiling` folder holds one review PDF on bacterial DNA
  compaction.

**Diagnosis.** The project lacks a physical chain from the fork to the
observable: fork unwinding → σ(x,t) in genomic units → effective 2.5-kb spring
change → mean 40-kb distance. Harju et al. state that their 2.5-kb beads
cannot represent supercoiling. Instead they impose an ahead compression
Δℓ = −0.1 ℓ0 with decay length s_d = 100 kb, starting 5 min after replication
initiation (v1 Methods, Eq. 5). That imposed profile is the most direct target
for a supercoiling model to *derive*.

## 2. Exact question

Can fork-generated positive supercoiling produce Harju's ahead-of-fork
compaction? The model may use only literature-range values for fork speed,
torsional transport, topological barriers, topoisomerase removal and replisome
stall torque. The target pattern is:

- about −5 % in the 40-kb mean distance near the fork;
- a footprint of about 100 kb;
- a roughly constant level for t ≥ 10 min.

How does each GapR action change that prediction?

**Deliverables:**
1. A signed σ(x,t) model with a closed turn ledger.
2. A σ → spring-parameter map.
3. A comparison with Harju's imposed profile and the 40-kb near/far contrasts.
4. A table of GapR-perturbation predictions.

A clean no-go result is an acceptable outcome.

## 3. Three hand estimates that make this worth doing

Inputs: C. crescentus half-genome 2.02 Mb replicated in 80–85 min, so
v ≈ 0.40–0.42 kb/s; helical repeat 10.5 bp/turn.

1. **Injection is large.** Unwinding needs 38–40 turns/s per fork. A Δσ = +0.1
   over 100 kb is 952 turns, about 25 s of fork progress with nothing removed.
   In steady state, removal plus diversion behind the fork (fork rotation,
   precatenanes) must therefore cover essentially all of it. *(hand estimate)*
2. **The footprint falls within Harju's own diffusion range.** Take a
   stationary profile in the fork frame with no removal ahead. Then
   D σ'' + v σ' = 0, so the footprint is ℓ = D/v. Harju SI gives
   D ≈ 0.9–90 kb²/s, which yields ℓ ≈ 2–227 kb. Their 100-kb decay length
   corresponds to D ≈ 40 kb²/s. The time to reach steady state is
   D/v² ≈ 4 min, comparable to their 5-min onset and the near-constant level
   after 10 min. *(hand estimate; barriers and removal shorten ℓ)*
3. **The sign problem is the crux.** The baseline is negatively supercoiled
   (free σ0 ≈ −0.02 to −0.04; plasmids ≈ −0.06, Yan 2018 via teammate table).
   Positive turns first *relax* existing negative supercoiling, which should
   *decompact* DNA. If compaction is roughly even in σ about the relaxed state,
   net compaction ahead needs Δσ > 2|σ0| ≈ 0.04–0.12. This is the same
   cancellation threshold already derived in `SIGNED_SUPERCOILING_DERIVATIONS`.
   Whether that Δσ is reachable below replisome stall torque is the decisive
   question. Torque–σ depends on the twist/plectoneme partition: σ at
   22 pN·nm is roughly 0.03 for pure twist and roughly 0.1 for plectonemic DNA
   *(rough)*. The 22 pN·nm is the T7 value; no bacterial stall torque is known.
   Harju's Discussion appeals to "both signs compact" but does not address
   this threshold.

## 4. GapR's roles and a discriminating prediction

GapR binds overtwisted DNA, so occupancy θ rises where σ > 0. Its documented
actions:

| GapR action | Source | Effect on supercoiling-driven ahead compaction *(sign reasoning)* |
|---|---|---|
| Stimulates gyrase (~2×) and topo IV (~4×) in vitro | Guo 2018 | Higher removal → smaller Δσ and shorter footprint → **less** compaction |
| Preferred-twist shift ≈ +14 turns / 11.1 kb (Δσ ≈ +0.013 at saturation) | Wei 2026 Fig. 2B | Absorbs positive linking as twist → **less** plectonemic compaction |
| Stiffening A 40→70 nm, C 90→120 nm; disfavours plectonemes | Wei 2026 | **Less** compaction |
| DNA bridging (assay-dependent; Guo EMSA saw none) | Lourenco 2020 vs Guo 2018 | Enrichment ahead + bridging → **more** compaction |

The supercoiling route (rows 1–3) predicts that GapR depletion *enlarges* the
ahead compaction, unless forks stall first. The bridging route (row 4)
predicts that depletion *removes* it. The two routes give opposite answers
for the same perturbation. That makes them a testable discriminator and a
clear talk story. **To check:** does any published ΔgapR or GapR-depletion
Hi-C dataset exist (Guo 2018, Arias-Cartin 2017, Lourenco 2020)? *(to verify)*

## 5. Proposed work, staged

**Stage A: signed 1D torsion model.** CPU seconds per solve.

- **Variable:** n(x,t), excess linking in turns/kb on the unreplicated parent
  of each arm. σ = σ0 + n·(10.5/1000).
- **Equation:** ∂t n = ∂x(D ∂x n) − R(n, θ), with a moving fork boundary.
- **Fork boundary flux:** (1−φ)·v/h. The fork-rotation fraction φ is set by a
  declared rule: φ = 0, a constant, or torque-balance with a rotation
  threshold. A torque cap τ(σ) ≤ τ_stall applies, with fork slowing as an
  option.
- **Removal R:** gyrase relaxes toward σ0 (not toward 0); topo IV removes only
  positive σ. GapR multiplies each rate through θ(σ). The θ(σ) law is a
  declared sensitivity, not a measured binding law.
- **Barriers, three options:**
  - (i) none;
  - (ii) leaky barriers on a fixed ~10-kb lattice (Postow 2004);
  - (iii) barriers at the SMC loop anchors in the deposited Harju 1D trajectory
    (`simulation_346.h5`), with transparent, leaky and closed variants.
- **Checks:**
  - turn ledger: injected = ahead excess + removed + diverted;
  - the analytic stationary profile;
  - limits D→0, k→0, φ = 1;
  - grid and time-step refinement.
- **Scan:** a parameter grid declared before running, inside literature ranges.
- **Report:** the fraction of the grid where Δσ > 2|σ0| over ≥ 30 kb below
  stall, not a single favourable example.
- **Reuse:** extend `analysis/coupled_front` (its transport/ledger code) into a
  new, separately named module. The old one stays unchanged.

**Stage B: σ → 2.5-kb spring map.**

- **B1 (hours):** a scaling bound. Use Harju's own rule (rest length ∝ Rg,
  stiffness ∝ Rg⁻²) with an interwound/branched contour reduction as a
  function of σ. This gives a first estimate of Δℓ/ℓ0 per Δσ and its V-shape
  about σ = 0.
- **B2 (≈ 1 day of code, CPU hours on ≤ 4 cores):** Monte Carlo of a closed
  2.5–10-kb domain at physical scale, repurposing the existing closed-domain
  sampler:
  - A = 50 nm, segments ≈ 10–20 nm;
  - salt-dependent effective diameter;
  - fixed linking on a σ grid from −0.08 to +0.12;
  - bare and GapR-modified (A, C, H).
  - Output: Rg and end-to-end of 2.5-kb sub-segments, giving a Δℓ/ℓ0(σ) table.
  - Validation: reproduce the plasmid writhe fraction Wr/ΔLk ≈ 0.7 near
    σ ≈ −0.06 *(Boles et al. 1990, to verify)* before using the table.
  - This puts the existing rod work at the right scale, instead of the toy
    ring.

**Stage C0: comparison without 3D (minutes).** Combine A and B into a
predicted Δℓ(s)/ℓ0 ahead of the fork. Compare it with Harju's imposed
−0.1·exp(−s/100 kb) and 5-min onset. Then compare the linear-response
40-kb contrasts with the retained near/far table:

- Calibration: 40 kb, 45 min, right arm.
- Held out: left arm, 20/80 kb, 30 and 60 min.

No per-time gain is allowed.

**Stage C: Harju 3D model with the derived springs.** Needs GPU days at the
earlier estimate of 7.3 GPU-days per 200-trajectory setting on the laptop, or
Procida. Separate approval; not part of this request.

## 6. Acceptance and falsification

- **Supports the route:** a non-negligible region of the pre-declared grid
  gives all of the following at once, with the ledger closed and torque below
  stall:
  - Δℓ/ℓ0 ahead in the range −5 to −15 %;
  - a footprint of 50–200 kb;
  - a steady level for t ≥ 10 min;
  - the held-out contrasts matching in sign.
- **No-go for the specified model:** Δσ cannot exceed 2|σ0| below stall over a
  footprint ≥ 30 kb, or the footprint/onset cannot be matched jointly. The
  next candidate is then GapR bridging (row 4) or NAP redistribution.
- **Not claimed either way:** biological causation; a unique D or torque
  (identifiability is reported explicitly); behind-fork extension. Harju's
  RED/NAP rebinding model already covers the latter and stays as a comparator.

## 7. Non-goals and what to pause

- No 3D production, author-code modification, or change to existing results.
- Further toy-ring mixing diagnostics (cyclic/crankshaft gates on 48/96-
  segment rings) can pause unless Stage B2 needs them. Nothing is deleted.
- No new Zotero or GitHub writes without confirmation.

## 8. Cost

- Stage A: about half a day of code; ≤ 10⁴ deterministic solves, minutes of
  CPU in total.
- B1: about an hour.
- B2: about one day of code plus CPU hours (≤ 4 cores).
- C0: minutes.
- Stage C: GPU-days, separate gate.

## 9. Inputs to pin before running (to verify)

- Fork speed and timing for Harju's growth conditions.
- σ0 for Caulobacter, free versus constrained.
- In-vivo gyrase and topo IV copy numbers and turnover.
- Bacterial replisome stall torque: only T7 has been measured (Jia 2025).
- Le et al. 2013 Caulobacter Hi-C: CID boundaries and the plectoneme polymer
  model; whether novobiocin data exist.
- Harju v2 Methods: has Eq. 5 or its parameters changed since v1?
