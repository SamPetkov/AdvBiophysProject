# Brief (for confirmation): what GapR, supercoiling and other fork-region mechanics can still explain

20 November 2026. **Status:** approved and run, see [results](FORK_MECHANISMS_RESULTS_20261120.md). (Original note: "Draft, nothing is run yet.") This follows C1 and C2 ([C1](HARJU_CODE_C1_RESULTS_20261118.md), [C2](HARJU_CODE_C2_RESULTS_20261119.md)).

## Where the idea stands after C1/C2

| Feature (Harju, 40 kb) | Explained without mechanics? | Room left for GapR / supercoiling / NAPs |
|---|---|---|
| **Compaction ahead** (25–105 kb) | Yes. Fork-spread artefact ≈ all of it at 30–45 min (C2) | **Little.** Also, with the sourced plectoneme diffusion (~60 kb²/min), the (+) supercoil wave ahead decays within D/v ≈ 2 kb of the fork. It is not visible at 10-kb resolution unless twist equilibrates across a whole topological domain (tens of kb at most; Le & Laub 2016). **GapR acts mainly here**: it binds the (+) supercoils ahead and is evicted at the fork (Arias-Cartin 2017). So its Hi-C footprint in these data is probably undetectable |
| **Extension behind** (40–300 kb) | Partly: about 20–70 % is the artefact | **Main target.** Residual = real minus artefact, about **+4 to +7 pp at 30 min** and **+1 to +4 pp at 45 min** |
| **10-min extension behind** (+27–33 %) | Comes mostly from the imposed ori-separation constraint (audit 7g) | None needed |
| 10-min left/right ahead asymmetry | Not explained | Open. A coverage dip at ~270 kb on the left arm is a candidate. Not mechanics-specific |

## Question

Which fork-region mechanism, added to the measured fork spread, reproduces the **residual extension behind the fork** at held-out times, when analysed by the authors' own inference? And does it do better than no mechanics?

## Candidates (all act behind the fork; at most 2 free parameters each)

| ID | Mechanism | Free parameters | Distinguishing prediction |
|---|---|---|---|
| M1 | Daughter DNA born relaxed (σ ≈ 0), gyrase restores σ0 = −0.035. Compaction map from Joyeux 2020 | τ_g | Extension decays with **time since replication**, the same on both arms |
| M2 | NAP eviction at the fork with slow re-loading (HU / GapR; FRAP τ ≥ 110 min), pool conserved | κ (gain) | Slow decay; weak dependence on arm position; grows with DNA dilution |
| M3 | Sister cohesion / precatenanes, resolved from ori (~2 min) to ter (~25 min) (Jensen 2006) | timescale factor | Extension depends on **arm position** (ori → ter gradient), not only on age |
| N1 | Harju Eq. 5 (phenomenological springs) | 0 | Reference |
| T1 | No mechanics (fork spread only) | 0 | Baseline |

GapR (M2 with GapR parameters) and supercoiling (M1) are tested as mechanisms behind the fork. The ahead side is kept at baseline because no signal remains there.

## Method

1. **Stage 1 (local, cheap: hours of CPU).**
   - Gaussian population layer with fork spread and cohesion, plus the candidate's per-cell λ (`physics.py`, adapted to behind-only).
   - Synthetic Hi-C, then the contact-space anomaly against the real maps (as in option A).
   - Calibrate each candidate on 30 min; hold out 45 min and the 20/80-kb scales.
2. **Stage 2 (Procida: about 2 h per run, run in parallel).**
   - The best 1–2 candidates plus T1: synthetic Hi-C, then **the authors' inference** (the validated C2-B pipeline).
   - Compare with the same-protocol real-map runs (`inf_real_30/45`) at 30 and 45 min (60 min needs a validation run first).

## Acceptance

- **Pass:**
  - the candidate reproduces the real-minus-null extension behind within the 2–3 pp window-to-window noise, at held-out times;
  - the near band stays at the artefact level;
  - it uses at most 2 free parameters;
  - it beats T1 on held-out data by more than that noise.
- **Otherwise:** report "not distinguishable from no mechanics with these data".

## Not in scope

- 10-min features (ori constraint);
- supercoiling ahead of the fork (below resolution, see above);
- refitting the authors' energies with new physics.

## Independent data (optional; download needs a yes)

- **GapR ChIP-seq** in *Caulobacter* (Guo 2018, GEO GSE100657, noted in our ledger) could test where GapR sits relative to forks.
- **No GapR-perturbation Hi-C** for *Caulobacter* was found in the literature ledger. A ΔgapR or novobiocin time course would be the decisive experiment. It is a proposal for experimentalists, not something we can run.

## Cost

- Stage 1: about half a day of work, local CPU.
- Stage 2: about 6–10 cluster runs, about 2 h each, in parallel on idle nodes.
- Confirmation needed before Stage 2.
