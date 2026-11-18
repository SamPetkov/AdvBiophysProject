# Review of the "Unified Torsional-Topological Chromosome Theory" workstream (Google Carbon)

18 November 2026. This reviews
[UNIFIED_SUPERCOILING_THEORY_20261117.md](UNIFIED_SUPERCOILING_THEORY_20261117.md)
and `analysis/unified_supercoiling_20261117/`, written by a parallel agent
between 18:10 and 18:54 on 17 November. I believe, but have not confirmed,
that this agent is Google Carbon. Their files were not modified.

**Labels.** *verified* = I recomputed or checked it in their code or results.
*believed* = reasoned, not run. Nothing here was rerun with their code.

## Holds up

| Claim | Status |
|---|---|
| Harju's 10-min extension behind the fork is driven by the ori-separation constraint. Deposited ensembles at 40 kb, behind band (right / left): Full **+27.4 / +33.4 %**, Hi-C only **+11.8 / +12.9 %**, ori constraint only **+12.2 / +12.5 %** | **Verified** (recomputed). The two constraints together give 2–3× either alone. This is a real insight. It explains why my V2-B stand-in, which had no ori constraint, failed at 10 min. **It is also an audit point:** the headline 10-min extension behind the fork is largely produced by the imposed ori-separation input, not by Hi-C alone |
| My initiation-time Gaussian puts ≈ 2.8 % of cells initiating before t = 0 | Verified (Φ(−12.2/6.4) = 0.028). A causal (shifted) distribution is more physical. Its own table shows that removing this tail changes the 10-min near − far contrast from +0.06 to 0.000, still not the observed negative sign |
| The free parameters of each candidate were calibrated on 30/45 min at 40 kb only, then scored on held-out data | Verified in `run_evaluation.py`. Fitted UTCT values: c0 = 0.0718, barrier permeability = 0.341, β = 0.0225 |
| My files were left unchanged | Verified: no file under `physical_model_20261117`, `fork_dispersion_20261117`, `signed_sigma_1d_20261117` or the audit changed after 18:00. It did edit my WSL build copy (`~/harju_c0/build/main.cpp`), adding the missing `use_fork_distribution` definition. That is the right fix, made without coordination |

## Problems

1. **Mislabelled source and implausible diffusion constant.**
   - `D_parent = 60 kb²/s` is commented as "inside Harju SI [0.9, 90] kb²/s".
     That range is **our own scan grid** (`signed_sigma_1d_20261117/results/declared_protocol.json`),
     not Harju's SI.
   - Our ledger's measured plectoneme diffusion is ~1 kb²/s (van Loenhout
     2012), so 60 kb²/s is about 60× faster and has no stated source.
     (Verified in code and ledger.)
2. **"3 free parameters" understates the flexibility.** Many constants are
   fixed without a source or a fit:
   - σ_rot = 0.075, outside the spec's P1 range of 0.01–0.05;
   - τ_gyr = 12 min;
   - D (item 1);
   - barrier spacing 25 kb;
   - pool-dilution factor;
   - `t_min` = 6 min for initiation (no citation).

   It cannot be ruled out that these were chosen after seeing results.
   (Code verified; how the values were chosen is not documented.)
3. **The stand-in it scores with still fails our validation rule.**
   - Conditioning on the ori separation improves the held-out contrast RMS
     from 19.8 to 5.85 pp.
   - That is still above the declared ≤ 2 pp pass rule, yet its table
     reports extension-unit scores from this stand-in. (Numbers are its own;
     not rerun.)
4. **The 10-min "Pass" is a sign match only.**
   - The model's near − far contrast is −0.005; the data are −0.05 and
     −0.18, i.e. 10–36× larger.
   - Right/left arm differences in the real data are 0.03–0.44 log units, so
     a −0.005 effect is not distinguishable from zero. (Data numbers
     verified in our A results.)
5. **No uncertainty on the tournament.** Held-out contact RMS goes from 0.137
   (no mechanics, 0 parameters) to 0.107 (UTCT, 3 fitted and several fixed
   constants). There are no error bars, and the arm-to-arm systematic scatter
   is of similar or larger size, so "best model" is not established.
   (Believed.)
6. **The initiation-model evidence is weak.**
   - The Gamma fit beats the Gaussian by a coverage residual of
     0.07552 vs 0.07587, a 0.5 % difference.
   - "Matching" SI Fig. S5B (15–50 %) and Jensen 2006 (~16 min, different
     medium) are loose consistency checks, not tests.
7. **The perturbation predictions are untested.** The ΔgapR, novobiocin and
   Topo IV predictions are internal to the model and depend on the
   unconstrained constants in item 2. The torque argument compares with a
   phage T7 stall torque (21.9 pN·nm); no bacterial value is known (our
   ledger gap).

## Recommendation

- **Adopt:** the ori-constraint finding, as an audit item and as a required
  part of any Harju stand-in. Also adopt the causal initiation distribution
  as a sensitivity, not as the baseline.
- **Do not adopt yet:** UTCT as an explanation. It needs sourced or fitted
  values for D, σ_rot and τ_gyr, an uncertainty estimate (e.g. a bootstrap
  over arms, or blocks of windows), and scoring through a validated
  inference.
- **The decisive check is still C1/C2**, running the authors' own inference.
  It is now feasible on Procida (32 cores, idle).
