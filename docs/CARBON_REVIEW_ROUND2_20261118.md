# Review, round 2: Carbon's hypothesis screen, UTCT-2 and UTCT-3/4 (17–18 November)

18 November 2026. Follows [round 1](CARBON_UTCT_REVIEW_20261118.md). Reviewed:
- [HYPOTHESIS_EXPLORATION_RESULTS_20261117.md](HYPOTHESIS_EXPLORATION_RESULTS_20261117.md) (`analysis/hypothesis_exploration_20261117/`);
- [NEXTGEN_UTCT2_SOLUTIONS_20261117.md](NEXTGEN_UTCT2_SOLUTIONS_20261117.md) (`analysis/nextgen_utct2_20261117/`);
- [PROCIDA_UTCT4_AUDIT_AND_PHYSICS_20261118.md](PROCIDA_UTCT4_AUDIT_AND_PHYSICS_20261118.md) (`analysis/procida_utct3_20261118/`, run on the Procida cluster).

Their files were not modified.

**Labels:** *verified* = I recomputed or checked it; *believed* = reasoned, not run.

## Holds up

| Point | Status |
|---|---|
| **Harju's deposited 30-min ensemble does not meet its own ori-separation target.** Mean sister-ori separation along the cell axis, as a fraction of cell length (cell length = `sim_params` length + 2 × 3.2): **0.562** at 30 min (15.96 lattice units) against the microscopy input **0.791** (`Experimental_validation_data/12oclock_mean_distances.txt`), 29 % short. 10 min: 0.705 vs 0.732. 45 min: 0.852 vs 0.852 (exact) | **Verified** (recomputed from the deposited ensembles). Carbon flagged the offset (UTCT-4 caveat 5). It fits the 30-min run's `sim_params.txt` listing no separation energy, and my C0 run with the −1.042 energy giving a larger separation (3D distance 21.1 vs 16.2). **New audit item 7h** |
| UTCT-4 states its own limits plainly: non-blind design history, hand-set constants refined after viewing held-out runs, fork torque as an input rather than a prediction | Verified in their document. Credit for transparency |
| UTCT-4 removed the calibration leaks its own audit found in UTCT-2/3 (60-min data in the fits, deposited `dz_ori` used at held-out times, AIC on all contrasts) | Believed from their description; I did not audit `utct4_clean.py` line by line |

## Problems

1. **UTCT-2's headline is superseded and not marked as such.** UTCT-2 claims the 10-min left/right ahead pattern to an arm RMS of 0.0052 (a "12-fold" improvement). Carbon's own later audit attributes such matches to "hand-crafted 10-min asymmetry knobs". The leakage-free UTCT-4 gives L − R = −0.011 against the data's −0.128. `NEXTGEN_UTCT2_SOLUTIONS_20261117.md` should carry a superseded note. (Verified from both documents.)
2. **parS position is inconsistent.** It is ~15 kb left of *Cori* in UTCT-2 ("CCNA_03868") but ~8 kb left in UTCT-4 (Tran 2017). Neither has been checked by me.
3. **The central 10-min mechanism rests on an untested assumption.**
   - The SMC "twin-supercoil wave" explanation needs SMC fronts that start at parS at t = 0 in the synchronized swarmers and reach ~190 kb by 10 min.
   - But the t = 0 Hi-C already shows the inter-arm secondary diagonal: UTCT-4 reports an X-diagonal correlation of 0.981 at t = 0. That means the arms are already aligned, so SMC has already travelled them before release.
   - A front released in synchrony at t = 0 therefore needs separate evidence, such as SMC unloading and reloading at the swarmer-to-stalked transition.
   - The 16–19 kb/min speeds (Tran et al. 2017) may come from a re-induction or perturbation experiment rather than unperturbed cell-cycle progression. **Believed; Tran 2017 methods not checked.**
4. **The size of the 10-min effect is an extrapolation.**
   - Δσ per SMC step = +0.042 comes from the −0.6 ΔLk per step measured for *eukaryotic* SMC complexes (Janissen et al. 2024), mapped at an *assumed* 150-bp step onto bacterial Smc–ScpAB.
   - The 10-min amplitude scales with this and with `v_smc` (Table 2: −0.05 to −0.14 over 15–23 kb/min).
   - The right/left story (16 vs 19 kb/min) is read off a scan, not run as a model.
5. **The diffusion constant is still unsupported.** `D = 3600 kb²/min` (60 kb²/s) is now attributed to van Loenhout et al. 2012. Our ledger's value from that paper is ~0.1 µm²/s, about 1 kb²/s. Round-1 point 1 stands. (Verified in the ledger; the paper was not re-read.)
6. **The gains are small next to the noise, and there is no uncertainty estimate.**
   - Held-out contact RMS goes from 0.147 (T1, no mechanics) to 0.124 (UTCT-4 1p). Held-out extension-contrast RMS goes from 2.54 to 2.13 pp.
   - That model has 1 fitted parameter plus 12 pipeline parameters and 29 frozen constants, several tuned after viewing held-out data.
   - The real right/left arm differences are 0.03–0.44 log contacts, so the ranking is not established.
   - The mirror-swap and ablation "falsification controls" test the model's internal behaviour, not agreement with data. (Believed.)
7. **Every Carbon score goes through a stand-in, never the authors' inference.** These are SurrogateV2C or contact-space scores. SurrogateV2C's held-out error (5.85 pp in round 1) still fails our 2-pp rule.
   - The authors' own inference is now available (C1).
   - At 45 min, where fork centres agree, it shows that spreading the forks as measured removes the published fork-local pattern (near − far −7.0 / −3.9 pp → −0.9 / +0.8 pp). See the C1 results note.
   - So most of what UTCT-type mechanics are fitted to at 30–45 min is not mechanics in the authors' own inference.
   - **The 10-min features remain open**, and Carbon's SMC idea is one candidate (point 3).
8. **Procida use.** Carbon ran Slurm jobs 68784 and 68792 on the same account. That is not a problem in itself, but our runs share the cluster, so concurrent jobs should be coordinated.

## Recommendation

- **Adopt:** audit item 7h (verified).
- **Keep as hypotheses:**
  - the empirical t = 0 CID boundaries as a data-derived input (sensible);
  - the SMC-wave idea for 10 min. Before using it, check Tran et al. 2017 (methods: native cell cycle vs re-induction; arm-specific speeds) and the parS position.
- **Mark UTCT-2 as superseded.**
- **Do not adopt the UTCT-x tournament rankings** as evidence for mechanics at 30–45 min: C1 shows that the authors' inference attributes that pattern mainly to fork-position modelling.
