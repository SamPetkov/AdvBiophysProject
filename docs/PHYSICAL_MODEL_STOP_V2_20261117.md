# Physical model: stopped at validation 2 (17 November 2026)

**Update.** Options A and B were run afterwards; see
[PHYSICAL_MODEL_RESULTS_AB_20261117.md](PHYSICAL_MODEL_RESULTS_AB_20261117.md).

This note follows the approved
[specification](PHYSICAL_MODEL_SPEC_20261117.md), §2 and §8. The spec says
that if the surrogate fails validation 2, I report it and stop. **It failed,
so the zero-mechanics test T1 and the physics candidates (N1, P1–P4) were
not run.**

Code and results are in
[analysis/physical_model_20261117](../analysis/physical_model_20261117/), and
the figure is `results/validation_V2.png`.

## What was built and checked

| Item | Status |
|---|---|
| Gaussian network for a replicating ring | Built and tested against closed-form resistances. Covers the theta graph of sisters and parent, two separate sister rings, and the contact function |
| Contacts per Harju Eq. S1, with sister cohesion | Built. The stand-in's contacts match the single-cell contact map to 1e-10 |
| Harju's SI §2.1 normalisation | Built and tested on column fractions. It masks 18 low-coverage bins; this is declared, since the SI does not say how such bins are handled |
| Exact population over initiation times | Built and tested. State probabilities sum to 1, and replicated fractions match the error-function profile |
| Gaussian stand-in for 4D-MaxEnt (Layer C) | Built. The Jacobian was checked against finite differences |
| Band definitions | Reproduce our earlier, independent loader exactly |
| Unit tests | 10/10 pass |

## Contact radius

The contact radius r_c was fitted to the authors' t = 0 map after their
normalisation: **r_c = 2.21 bins**, with a residual of 0.23 in log contacts.

## V1, recovery: the stand-in passes; Harju's normalisation does not

- **On raw synthetic maps** (no normalisation), the stand-in recovers
  imposed profiles exactly: **0.000 pp** error at 10/30/60 min and
  20/40/80 kb.
- **With Harju's normalisation applied first:**
  - A fork-local profile alone is still recovered exactly.
  - A **time-independent** ±5 % variation in compaction along the genome is
    not. Normalisation forces equal contacts per region at t = 0, which
    erases this real variation. It then reappears as **spurious extension
    changes over time**: up to **1.07 pp at 10 min** and 0.3–0.6 pp at
    30–60 min.
- **This is a candidate audit item about the authors' pipeline.** It is
  shown only in the Gaussian stand-in, not in their lattice model.
- Details: `results/diag_v1.json`.

## V2, agreement with Harju's inference on the real maps: fail

The stand-in was run on the authors' real input maps with their model fork
positions, and its bands were compared with their deposited 4D-MaxEnt
values (114 band values; 72 for contrasts):

| Stand-in variant | RMS difference | Max difference | Within 2 pp | Sign agrees |
|---|---|---|---|---|
| Cohesion rule (spec), absolute | 33.9 pp | 69.4 pp | 2 % | 96 % |
| Cohesion rule, contrast vs far band | 47.8 pp | 75.3 pp | 7 % | 99 % |
| Topology only, absolute | 21.2 pp | 49.1 pp | 4 % | 96 % |
| Topology only, contrast | 28.7 pp | 54.4 pp | 6 % | 99 % |

**Pass rule:** within ~2 pp in sign and size. The stand-in gets the sign
right almost everywhere and tracks the authors' profiles: per-time
correlation at 40 kb is 0.66–0.87. But its values are **2–6 times too
large**: the fitted slope is 2.4–5.9 depending on time.

**Cause.**
- A Gaussian chain gives contact probability ∝ s^(−1.5) at large
  separation s. The data fall much more slowly over 10–80 kb, roughly
  s^(−0.5).
- Matching this forces a large r_c, so contacts at 10–20 kb are near
  saturation (p = 0.94–0.998).
- In that regime contacts barely respond to distance: the response
  d log p / d log R is only 0.03–0.4.
- Any measured contact change is therefore converted into a very large
  distance change. Any Gaussian contact kernel with r_c fitted at t = 0 has
  this problem; it is structural, not a coding error. Right panel of the
  figure.

**Also not converged.** Three of the 12 real-data fits (10, 60 and 75 min)
stopped at the 200-evaluation limit. This does not cause the failure: the
converged 30- and 45-min fits are inflated in the same way.

## What still holds

- Using the authors' own normalised maps, a different polymer model gives
  the **same sign pattern** as their inference. This includes:
  - compaction ahead;
  - extension behind;
  - the 10-min pattern.

  So the signs follow directly from the near-diagonal contact changes in
  the normalised maps. This is believed, not proven, to hold for any
  locally monotone inference.
- The fork-dispersion result (spread ≈ 230 kb) and the fork-finder bias are
  unaffected.

## Not done

- **Zero-mechanics test (T1) and the headline "fraction explained by the
  artefact":** not run. The code (`run_T1.py`) is written but has not been
  run.
- **Physics candidates (N1, P1, P1+G, P2, P3, T1+P1+P3), scoring and
  ablations:** not run. The code (`physics.py`, `run_candidates.py`) is
  written; only a single-cell smoke test was run.
- **Not used:** Harju's own MaxEnt code, and any downloads.

## Options (each changes the approved method, so each needs a yes)

- **A. Zero-mechanics test in contact space, with no inference step.** Use
  only the parts that passed: the population layer and the authors'
  normalisation.
  - Compare the synthetic maps (fork spread only, no mechanics) with the
    real normalised maps directly.
  - Measure the near-diagonal contact excess ahead of, and deficit behind,
    the authors' model forks.
  - This gives the fraction of the contact signal that the authors read as
    compaction or extension and that fork spread alone produces. It is in
    contact units, not their extension units.
  - Cost: about 1 h.
- **B. Recalibrate the stand-in against the authors' own model.**
  - Their deposited ensembles (83,000 conformations) contain both contacts
    and distances, so the contact–distance relation of their lattice model
    can be measured.
  - Replace the Gaussian contact kernel with that measured relation, then
    re-run V2 with times held out.
  - This is a change to the stand-in's form. Cost: about 2 h.
- **C. Run the authors' own MaxEnt inference on synthetic dispersed-fork
  Hi-C.** This is the decisive test. Their inference code was not found in
  the checked-out analysis repository; it would have to be located. It is
  costly.
