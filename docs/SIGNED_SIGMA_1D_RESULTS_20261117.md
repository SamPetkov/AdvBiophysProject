# Signed-σ 1D model: what it reproduces and what it cannot

17 November 2026. This builds the model proposed in
[LINKING_NUMBER_ARGUMENT_20261117.md](LINKING_NUMBER_ARGUMENT_20261117.md).

- Code: [`analysis/signed_sigma_1d_20261117/`](../analysis/signed_sigma_1d_20261117/)
- Data: retained inferred-model means from the deposited MaxEnt ensemble, at 20, 40 and 80 kb. No new Hi-C or MaxEnt inference was run.

## Status, first

| Item | Outcome |
|---|---|
| Model built | **yes.** Signed σ(x,t) on each arm; moving fork; fork-local removal; distributed homeostatic removal; GapR terms; torque cap; topological barriers; daughters |
| Tests | **9/9 pass.** Exact turn ledger (relative error ≤ 2e-11 over all runs); analytic fork-frame steady state with first-order convergence in dx; φ = 1 limit; daughter exponential and pool limits; barrier limits; observation symmetry |
| Declared calibration protocol | **failed.** Worse than both comparators on calibration and far worse on held-out 10 min (§2) |
| Can the model give both the 10-min ahead extension and absolute near-fork compaction at 30–60 min? | **no.** No admissible configuration in any scan does both (§3) |
| What it can reproduce | Either the near/far **contrast** sign sequence (by relaxing the whole parent, which the raw far band contradicts), **or** absolute localised compaction at 30–60 min with the far band at baseline. The latter needs closed domains of about 200 kb with σ held at the torque cap (§4) |
| Bugs found and fixed during the work | (1) an integer volume array broke the ledger; (2) clipping σ after each step under the torque cap was not converged in dt and flipped signs. The cap is now enforced inside the implicit step. **All scans were rerun.** Superseded outputs are kept in `results_SUPERSEDED_explicit_cap_bug/` |

## 1. Model

**State.** σ(x,t) on the unreplicated parent of each arm, with x in kb from ori. σ is excess linking over relaxed linking. The fork x_f(t) follows Harju's inferred fork bins: 27.6 kb/min, initiation at 3.4 min.

**Parent equation:**

    ∂t σ = ∂x(D ∂x σ) − k (1 + (s_G − 1) θ(σ)) (σ − σ0)₊

**Fork boundary.** The flux condition is −D ∂x σ = (1 − φ) v (1 + σ_f). It is discretised conservatively: a fork-tracking front cell receives the consumed linking minus the fraction φ removed at the fork.

**Torque cap.** σ_f ≤ σ_cap is enforced as an obstacle inside the implicit solve. The excess is diverted behind the fork (fork swivelling into precatenanes) and counted in the ledger.

**Barriers.** Optional lattice interfaces with conductance multiplied by the permeability. Results are averaged over 4 lattice phases.

**Daughters.** Born relaxed (σ = 0) and relaxed toward σ0 at rate k_d, either locally (D_d = 0) or as a well-mixed pool.

**GapR.** Occupancy θ(σ) rises for σ > 0. It multiplies removal by s_G = 3 (between the in-vitro gyrase ×2 and topo IV ×4) and shifts the symmetry centre of compaction by 0.013·θ (Wei 2026 preferred-link shift).

**Observable.** Per-kb compaction factor g = 1 − c0 (|σ − σ_H| / |σ0|)^m. The model value is E = √(mean over a window of g²) / g(σ0) − 1, evaluated on exactly the data's window positions.

- Contrast: E minus the far-band mean (window centres 195–305 kb ahead). Near band: 25–105 kb ahead.

## 2. Declared protocol (run_scan.py): failed

**Stage 1, behind fork.** Calibrated on 30/45 min. The well-mixed daughter pool fits the drop in behind-fork extension over time best (2.6 vs 3.7 pp for local daughters). That forced c0 = 0.31.

**Stage 2, ahead.** With c0 = 0.31, any positive σ saturates compaction.

| Model | Calibration: ahead, 30/45 min (pp RMS of contrast) | Held out: 10 min | Held out: 60 min |
|---|---:|---:|---:|
| Signed-σ, declared best | 3.30 | **65.1** | 4.11 |
| N0 no change | 3.45 | 3.43 | 4.11 |
| N1 Harju Eq. 5 imposed profile | 2.57 | 6.40 | 1.90 |
| N2 fitted exponential (A = 0.07, λ = 150 kb) | **2.36** | 5.53 | 2.18 |

The declared best also has no torque cap and reaches about 300 pN·nm at the fork, which is physically inadmissible. The declared grid had no torque filter.

## 3. Post-hoc diagnostics (labelled; not the declared protocol)

Common settings:

- c0 ∈ {0.08, 0.10, 0.12}, from the local-daughter behind calibration (matches the 0.077 hand estimate);
- admissible means fork torque ≤ 22 pN·nm (T7 stall; P = 24 nm).

Raw criteria:

- **joint:** near ≥ −1 % at 10 min, near ≤ −3 % at 30/45/60 min, far band in [−5, +2] %;
- **late-only:** the same without the 10-min condition.

| Scan | Admissible rows | Raw joint | Raw late-only | Contrast sign sequence (+, −, −, −) |
|---|---:|---:|---:|---:|
| Homogeneous transport (1,620 configurations × c0 × m) | 6,835 | **0** | **0** | best contrast at 10 min ≈ 0 (data +3.2) |
| Leaky barrier lattice, permeability 0.003–0.3, 50–200 kb (2,304 × 2 c0, 4 phases) | 4,608 | **0** | **0** | 268, with 23 within 2.5 pp; all extend the far band by +5–7 % raw |
| Closed barriers, spot check (48 configurations) | 48 | **0** | 10 | — |

The leaky lattice is not closed at D = 90 kb²/s: with permeability 0.003, a 200-kb domain still fills in about 12 min. Only permeability 0 isolates domains.

## 4. The two regimes the model can produce

Settings shared by both: c0 = 0.08, m = 1, σ0 = −0.03, D = 90 kb²/s, k = 0.

- **Regime A, relaxing parent:** φ = 0.8, cap 0.06, no barriers.
- **Regime B, closed domains at cap:** φ = 0, cap 0.12, closed barriers every 200 kb.

![Two regimes vs data](../analysis/signed_sigma_1d_20261117/results/signed_sigma_regimes.png)

Raw percentages:

| | 10 | 30 | 45 | 60 min |
|---|---:|---:|---:|---:|
| **Data, near band** (right / left) | +0.5 / +2.1 | −4.9 / −5.0 | −7.3 / −7.7 | −4.8 / −5.8 |
| **Data, far band** (right / left) | −3.2 / −0.6 | −4.0 / −1.9 | −0.3 / −3.8 | +1.3 / −2.3 |
| A, near band | +3.8 | +2.4 | +2.3 | +2.1 |
| A, far band | +3.7 | +5.8 | +6.0 | +6.6 |
| B, near band | −6.4 | −6.5 | −6.8 | −5.9 |
| B, far band | 0.0 | 0.0 | 0.0 | 0.0 |

**Regime A.** It reproduces the contrast sign sequence: +0.1, −3.4, −3.8, −4.4 against the data's +3.2, −2.0, −5.4, −4.8. It does so only because the whole unreplicated parent loses its native negative supercoiling and the far band extends more than the near band. The raw values contradict this: the data near band is compacted, not extended.

**Regime B.** It matches the absolute near-band compaction at 30–60 min to within about 1.5 pp, with the far band at baseline. Its raw calibration RMS is 4.67 pp, against 5.26 pp for no change; it is the only class that beats no change on raw values. It misses 10 min.

- **Turn budget:** 100 % of the fork's linking is diverted by swivelling into precatenanes (fork torque ≈ 21 pN·nm, essentially at the T7 stall).
- **Regime A turn budget:** 89 % removed at the fork, 11 % swivelled.

## 5. Why no constant-rate fork mechanism gives both features

A near-band locus (25–105 kb ahead) is replicated 1–4 min later. Any mechanism tied to the fork, with constant rates, reaches its fork-frame steady state within minutes:

- its relaxation time is about 1/(k + v²/4D) plus a domain transit time λ/v;
- initiation is at 3.4 min, so the near band is already in steady state at 10 min.

A sign change of the near band between 10 and 30 min therefore needs one of three things:

1. **A slow global variable.** The whole-parent σ: regime A. It extends the far band, which the raw data contradict.
2. **Rates that change with time.** For example topoisomerase recruitment to the fork building up over ~10–20 min, which is Harju's own suggestion, or a change in fork speed or torque.
3. **An artefact in the 10-min ahead extension.** Fork-position asynchrony leaking the +27–40 % extended ori region, as already flagged in the argument note.

This is a statement about this model class: constant coefficients, a single fork frame and the declared observable. It is not a general theorem about all supercoiling mechanisms.

## 6. GapR and gyrase predictions

These are conditional on regime B, the one consistent with 30–60 min.

| | Near band, 10 / 30 / 45 / 60 min |
|---|---|
| B, WT | −6.4 / −6.5 / −6.8 / −5.9 |
| B, GapR off | −8.8 / −8.9 / −9.0 / −8.3 |

- **GapR off makes ahead compaction stronger** by about 2.4 pp. In regime B, k = 0, so this comes only from GapR's twist absorption; its catalytic stimulation is not exercised. The sign agrees with the argument note: GapR limits positive-supercoil compaction. GapR bridging would predict the opposite.
- **Regime B makes three testable claims:**
  - closed topological domains of about 200 kb ahead of the fork;
  - a replisome working near ~20 pN·nm;
  - essentially all fork linking passing into precatenanes behind, a decatenation load on topo IV.

  Domain sizes (Le et al. 2013 CIDs) and a bacterial stall torque are *to verify*.

## 7. What this changes in the argument

- **Not reproduced.** The "cancel the native supercoiling, then overshoot" explanation of the 10-min extension. No constant-rate version produces it together with the 30–60 min pattern. It needs a slow, time-dependent fork-proximal process, or the 10-min signal is an artefact.
- **What survives, quantitatively.** Positive supercoiling confined to closed domains of about 200 kb, held near stall torque, gives Harju's 30–60 min near-fork compaction (−6 to −7 %) with the far band unchanged. This is a supercoiling route that works for the main feature.
- **Behind the fork: not explained.**
  - Local daughters give a constant newborn extension (6.7 %), whereas the data fall from about 8 % to about 4 % between 30 and 45–60 min.
  - The pool variant fits that fall only by forcing c0 = 0.31, which is incompatible with the ahead side.
  - Harju's NAP-rebinding (RED) explanation remains the comparator.

## Limits

- The compaction law c ∝ |σ|^m (m = 1, 2) and its Gaussian window operator are assumptions, with c0 constrained only by the behind data.
- The data far band carries global offsets (−2 to −4 %, density-mediated compaction per Harju SI 7.4) that the model does not include.
- All values are inferred-model means with no biological confidence intervals.
- Barriers sit on a regular lattice with phase averaging, not at measured CID positions.
- dt and dx convergence was checked on three representative configurations, not on every grid point.
- Several best values sit at grid edges: D = 90 kb²/s (the top of Harju's estimated range), σ0 = −0.03, cap 0.06 / 0.12.
- `predict.py` produced numbers only with the superseded cap scheme. Final numbers come from `final_figure.py`.

## Decisive next steps

1. **Obtain the fork-position spread at 10 min** (Harju microscopy or marker-frequency data). It decides whether the 10-min ahead extension is real.
2. **If it is real:** add one time-dependent rate (fork-proximal topoisomerase recruitment) to regime B and test whether a single recruitment time fits 10–60 min.
3. **If it is an artefact:** test regime B against locus-level profiles. It predicts compaction ending in steps at domain boundaries (CID positions).

## Reproduce

```bash
python -m unittest discover -s analysis/signed_sigma_1d_20261117 -p "test_*.py"
python analysis/signed_sigma_1d_20261117/run_scan.py --workers 4
python analysis/signed_sigma_1d_20261117/diagnose_c0.py
python analysis/signed_sigma_1d_20261117/diagnose_raw.py
python analysis/signed_sigma_1d_20261117/run_barrier_scan.py
python analysis/signed_sigma_1d_20261117/final_figure.py
```

Run times on this laptop (4 workers):

| Step | Time |
|---|---|
| Declared scan | 6.5 min |
| Each diagnostic | about 6 min |
| Barrier scan | 48 min |
| Final figure | 2 min |
