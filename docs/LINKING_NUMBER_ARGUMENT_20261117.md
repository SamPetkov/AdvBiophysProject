# One sign, two sides: a linking-number argument for Harju's fork pattern

> **Update, same day:** the 1D model built from this argument does **not** reproduce
> the 10-min extension together with the 30–60 min pattern. Closed ~200-kb domains at
> near-stall torque do reproduce the 30–60 min near-fork compaction. See
> [SIGNED_SIGMA_1D_RESULTS_20261117.md](SIGNED_SIGMA_1D_RESULTS_20261117.md).

17 November 2026. A physical argument checked against the retained inferred
40-kb profiles using closed-form algebra. No simulation or fitting was run,
and no Hi-C or MaxEnt data were reprocessed.

- Script: [`analysis/linking_budget_20261117/linking_budget.py`](../analysis/linking_budget_20261117/linking_budget.py)
- Output: [`results/summary.json`](../analysis/linking_budget_20261117/results/summary.json)

Status labels used below:

- **computed**: produced by the script from the retained means.
- **premise**: a physical assumption, with its support stated.
- **to verify**: literature not checked in this pass.

## The argument

1. Native bacterial DNA is held negatively supercoiled (σ0 < 0) by gyrase.
2. Replication must remove all parental linking, Lk0(1 + σ0).
3. The parental deficit therefore pays for a fraction |σ0| of the unwinding.
   Every remaining unwinding turn is pushed ahead as positive linking.
4. Nascent strands are laid down in relaxed B-form. A non-rotating replisome
   transmits no torsion to the daughters, so the **daughters are born
   relaxed** (σ ≈ 0).
5. Plectonemes, and hence compaction, form for **both** signs of supercoiling.

Points 1–5 give one variable, σ, that produces three effects.

- **Behind the fork:** newborn DNA has lost its native supercoiling, so it
  **extends**. The amplitude equals the native supercoil compaction.
- **Ahead, early:** the first positive turns cancel the native negative
  supercoils. The DNA relaxes, so it **extends**.
- **Ahead, later:** further turns overshoot to positive supercoiling, so the
  DNA **compacts**. The plateau is set by the torque the replisome can work
  against, and by GapR-stimulated topoisomerase removal.

Harju et al. explain the two sides with two mechanisms: NAP eviction behind
and supercoiling ahead. Their Fig. 5 imposes ahead compression with a 5-min
delay. It cannot produce the early ahead extension in their own inferred data.

## Premises

| | Premise | Support / status |
|---|---|---|
| P1 | Homeostatic σ0 ≈ −0.02 to −0.06 | Teammate table (Yan 2018, p. 4). Caulobacter-specific value and free/constrained split: *to verify* |
| P2 | Compaction depends on \|σ − σ_H\|: increasing, c(0) = 0 | Both signs make plectonemes at low force (teammate table, Yan 2018 p. 2). Evenness is proved only for the achiral rod ([reflection result](SIGNED_SUPERCOILING_DERIVATIONS_20261115.md)). GapR moves the centre to σ_H > 0 |
| P3 | Daughters are born relaxed; the excess goes ahead or, if the fork swivels, into precatenanes | **premise**: linking bookkeeping of a non-rotating replisome. Postow et al. 2001 (DOI 10.1073/pnas.111006998, already cited in the repo) discuss positive supercoils ahead and precatenanes behind. A primary statement of "relaxed daughters": *to verify* |
| P4 | Topoisomerases remove most fork turns; a fraction α is retained ahead | **premise** |
| P5 | Replisome torque is bounded by stall | T7 coupled replisome 21.9 ± 4.4 pN·nm (Jia 2025, teammate table). The bacterial value is unknown |

## Derivation

Let g(σ) = d(σ)/d(0) = 1 − c(|σ|) be the mean 40-kb distance relative to
relaxed DNA, and write c0 = c(|σ0|). Harju's E is the change relative to the
same locus before replication, so:

- **Behind, newborn (σ = 0):** E_b = c0 / (1 − c0).
- **Ahead, with excess Δ:** E_a(Δ) = [c0 − c(|σ0 + Δ|)] / (1 − c0). This has
  two regimes:
  - for 0 < Δ < 2|σ0|, E_a > 0, with a maximum at Δ = |σ0| equal to **E_b**.
    This is a parameter-free bound: early ahead extension can never exceed
    newborn behind extension;
  - for Δ > 2|σ0|, E_a < 0. This is the cancellation threshold already
    derived in the repo for axial extension.
- **Set-point:** for c ∝ |σ|, σ*/|σ0| = 1 + |E_a|(1 − c0)/c0. For c ∝ σ², take
  the square root of that expression.
- **Timing:** before removal saturates, Δ(t) ≈ α v t / ℓ for a domain of
  length ℓ ahead of the fork. The crossing time is t_c = 2|σ0| ℓ / (α v).
- **Torque:**
  - plectonemic DNA: τ = kBT · P · ω0 · σ, with ω0 = 1.76 rad/nm;
  - pure twist: P is replaced by C ≈ 95 nm.

## Comparison with the inferred profiles (computed)

The script estimates fork speed **27.6 kb/min** and initiation at **3.2 min**.
That is **43.8 unwinding turns/s per fork**.

| Feature | Argument predicts | Inferred means | Verdict |
|---|---|---|---|
| Newborn behind (40–100 kb behind, 30 min) | +c0/(1−c0), set by native compaction. Harju's anchors: −8 % segment Rg from native supercoiling (simulation, ref. 74); +5 % nucleoid volume on gyrase inhibition (ref. 73) | **+8.1 % / +8.5 %** (R/L) → c0 = 0.077 | Same sign and order as the anchors; c0 taken from here |
| Ahead at 10 min | Extension, bounded by **8.3 %** | Near−far contrast **+3.2 to +5.8 pp** in both arms at every ±20-kb fork registration. Max near bin **+6.5 %** | Sign as predicted; bound satisfied |
| Ahead at 30/45/60 min | Compaction once Δ > 2\|σ0\| | Near (30–100 kb): **−5.0 / −7.6 / −5.3 %** | Sign as predicted |
| Set-point σ*/\|σ0\| | From the amplitudes | **1.6–1.9** (linear c); **1.3–1.4** (quadratic). Fig. 4D plateau −5.38 % → 1.65 | Positive supercoiling ahead about 1.3–1.9× the native magnitude |
| Torque at σ* | Must be below stall | Plectonemic: **4–16 pN·nm** (\|σ0\| = 0.03–0.05, P = 12–24 nm). Pure twist: **34–65 pN·nm** | Feasible only if plectonemes absorb the turns, which is also what compacts the DNA. Self-consistent |
| Crossing between 10 and 30 min | Requires α | For \|σ0\| = 0.04 and ℓ = 100 kb: **α ≈ 1–4 %** | Prediction: topoisomerases remove ~96–99 % of ~44 turns/s per fork |
| Unreplicated ter region at 75 min | Two forks feed one shrinking domain, giving the strongest σ | **−6 to −10 %** across the remaining ~100 kb | Qualitatively consistent (cf. the [shrinking-parent](shrinking_parent_domains_20261101.md) concentration) |

## Tensions and threats (not hidden)

1. **Newborn behind extension is not constant.** It is ~8.3 % at 30 min,
   ~3.6 % at 45–60 min and ~6 % at 75 min. The minimal argument predicts a
   constant c0.
   - Candidate explanation: once σ ahead turns positive, torque makes the
     fork swivel. That routes positive intertwining (precatenanes) behind and
     partly compacts newborn daughters.
   - This would anticorrelate behind amplitude with ahead compaction. That
     holds from 30 to 45 min only, not from 45 to 75 min. Not tested further.
2. **Behind bands barely differ within 300 kb.** The 40–100-kb and
   200–300-kb behind bands are similar at each time. This band comparison
   does not resolve the τ ≈ 11–17 min decay of Fig. 4C/Table S2, and the
   argument does not use it.
3. **The 10-min ahead extension may be partly an asynchrony artefact.** At
   10 min the ori-proximal replicated DNA is extended by +27–40 %. If ~10 % of
   cells had forks further along, that alone would add ~3 % ahead. A ±20-kb
   registration shift cannot exclude this; the fork-position distribution at
   10 min is needed. **This is the main threat to the most distinctive
   prediction.**
4. **Far-ahead bands also move:** −4 % at 30 min; ±2 % later. That points to
   global density effects, so contrasts were reported alongside raw values.
5. All values are correlated inferred-model means, with no biological
   confidence intervals.

## GapR in this picture: discriminating predictions

- **Where GapR should be.** GapR binds overtwisted DNA (Guo 2018), so it
  should be enriched ahead of the fork **only after the crossing** (≥ 30 min),
  not at 10 min, over the compaction footprint. GapR ChIP or GapR-seq against
  fork position in synchronised cells tests this. Whether such data exist
  (Arias-Cartin 2017, Guo 2018, GapR-seq) is *to verify*.
- **What GapR depletion should do.**
  - GapR's topo IV (~4×) and gyrase (~2×) stimulation lowers α and σ*.
  - Its overtwisting moves the symmetry centre by σ_H ≈ +0.013 (Wei 2026),
    which raises the threshold to 2(|σ0| + σ_H).
  - So depletion should give an **earlier crossing, stronger ahead compaction
    and slower forks**.
  - A GapR-bridging mechanism predicts the **opposite**: less ahead
    compaction without GapR.
- **What mild gyrase inhibition should do.** Smaller |σ0| means smaller c0.
  Newborn behind extension and the early ahead extension should then **shrink
  together**, and the crossing should come earlier. The NAP-eviction (RED)
  explanation does not tie the two sides to one number.

## Relation to earlier project work

- Applies the existing [cancellation threshold](NUMERICAL_MATH_RESULTS_20261115.md)
  and the group's "relax the negative baseline" idea
  ([review](RAPHAEL_MECHANISM_REVIEW_20261115.md)) to the data. They account
  for the 10→30 min sign change.
- The coupled-front model could not do this because its load is non-negative
  with no baseline σ0 < 0. Replacing it with signed σ is the missing
  ingredient.
- The rod Monte Carlo is not needed for this argument.

## Next step if the group adopts this

A 1D signed σ(x,t) model with:

- turns ledger, baseline σ0 and torque cap;
- removal α and footprint ℓ.

It should be scored only on the features above, without per-time gains:

- calibration: c0 from 30-min behind;
- held out: all ahead times, both arms, 20/80 kb.

In parallel, obtain the fork-position spread at 10 min to settle threat 3.

## Reproduce

```bash
python analysis/linking_budget_20261117/linking_budget.py
```
