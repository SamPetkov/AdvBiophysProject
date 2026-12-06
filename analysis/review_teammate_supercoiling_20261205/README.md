# Review of the teammates' supercoiling-compaction model (our work, 5 Dec 2026)

- **Brief and approval:** `BRIEF.md` (§6). Approved: T1, T2, V1, V2 and the team summary. Deferred: T3.
- **`check_model.py`:** reproduces Biophysics.pdf Eqs. 1–20 with the PDF's parameter table. It checks:
  - the ρ dependence;
  - the E₁ vs exponential remaining-domain distribution, with a Monte Carlo check;
  - the self-consistent baseline.
- **`band_check.py`:** the model's prediction in the bands our earlier Hi-C reruns used: near (25–105 kb ahead) and far (195–305 kb).
- **`audit_t1_t2.py`:** produces the figure and `results/teammate_model_audit.json`:
  - the ρ scan;
  - profiles vs distance;
  - fits to the measured 40-kb profile (from `Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv`);
  - a linear proxy for fork-spread dilution.
- **`check_global_compression.py`** (6 Dec): tests the teammates' claim that the unexplained part of Fig. 4D is the global compression of Fig. 4A. Writes `results/global_compression_check.json`; see `BRIEF.md` §8.
- **`tm2_behind_fork.py`, `tm2b_behind_global.py`** (6 Dec): the measured profile behind the fork and simple models of it (`BRIEF.md` §9.1).
- **`tm3_range_variants.py`** (6 Dec): the supercoiling model with other domain-size distributions (§9.2).
- **`tm4/`** (6 Dec): ten candidate mechanisms through the authors' single-fork inference on Procida (§9.3–9.4).
  - `tm4_prepare.py`: builds the synthetic Hi-C inputs; `procida_scripts/`: submission and readout jobs.
  - `tm4_compare.py`: comparison with the real-map inference; needs `results/tm4_readout/` and the C2 readout.
  - `tm4_scorecard.py`: the scorecard figure `results/tm4_scorecard.png`.
- **`TEAM_NOTE_supercoiling_model.md` / `.pdf`:** the note for the team.
- **Outputs:** `*_output.txt` hold the printed results of the three scripts.

Run the scripts from this folder in this order: `check_model.py`, `band_check.py`, `audit_t1_t2.py`. They need numpy, scipy and matplotlib; the audit also reads the two project CSVs named above.
The teammates' PDF and slides are not stored in the repository.

- `tm4b/` — TM4b (BRIEF §10): the TM4 targets through the authors' inference with the measured fork spread, 3 replicates. `procida_scripts/tm4b_submit.sh` (30 jobs), `tm4b_readout.sh` / `tm4b_readout_p1.sh` (readout; p1 = the 18 runs finished by 14:30 on 6 Dec), `tm4b_manifest.json`, `tm4b_compare.py` (declared rules; tolerates a partial set), `tm4b_compare_partial_output.txt`, `results/tm4b_readout/`, `results/tm4b_partial_figure.*`. `procida_scripts/coh_submit.sh` queues the sister-cohesion follow-up (BRIEF §10.1). `tm4b_compare_output.txt` is the final comparison (all 30 runs, BRIEF §10.2); `tm4b_compare_partial_output.txt` and `tm4b_compare_28runs_output.txt` are the earlier states. `procida_scripts/coh_readout.sh` and `results/coh_readout/` hold the cohesion follow-up.
