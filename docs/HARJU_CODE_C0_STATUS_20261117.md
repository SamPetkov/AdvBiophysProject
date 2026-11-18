# C0 status: the authors' inference code (interrupted, 17 November 2026)

**Superseded (18 Nov):** C0 was completed on Procida; see [HARJU_CODE_C0_RESULTS_20261118.md](HARJU_CODE_C0_RESULTS_20261118.md).

Stopped part-way through because the usage limit was reached.

## Done

- **Cloned** in WSL at `~/harju_c0/`:
  - `ChromMaxEnt4D/` at HEAD `13183a8`;
  - `pre_removal/` at `8112ae1`.
- **Sources read in full:** `main.cpp`, `energy_changes.h`, and the relevant
  parts of `files.h`, `moves.h`, `initialization.h` and `RandomGenerator.h`.
- **Identified the deposited 30-min sampling run** (`Raw_ME_configs/Full_MaxEnt_correct_oridist/2022-02-10_140214_30`):
  - 300 threads × 2e7 moves, cell length 22, `lin_length` = 292 monomers
    (73 bins);
  - input energies from iteration 100;
  - its `sim_params.txt` lists no separation energy, although
    `Converged_energies/Full MaxEnt model/30/sep_energ_100_site1220.txt` holds −1.042;
  - its output layout (`thread_N/lin_config_k.txt`, `Correlations/`) differs
    from the released code's layout, so the deposited runs were made with a
    different code version.

## Released code does not build as published (HEAD `13183a8`)

1. **`main.cpp` lines 1–31 are a Python-style `"""` docstring**, which is
   invalid C++. It was added in commit `305e9dd` ("added comments"). In my
   build copy only, I turned it into a `/* */` comment.
2. **Link error after that fix:** undefined reference to
   `use_fork_distribution`. Commit `8b8ca43` removed that variable's
   definition from `main.cpp`, but a declaration or use remains in a header.
   **Not yet fixed.** The likely minimal fix is to define it as `false`.

## Still to do in C0

- Fix the link error, build with `-O2`, and benchmark moves/s.
- Create the stage file `Input/crescentus_separations_3/crescentus_separations_3_stage_30.txt`
  with `lin_length 292`, `length 22`, and a `mean_separations` entry for
  site 1220 so the −1.042 energy is not zeroed.
- Set up the converged-energy folder from `Converged_energies/.../30/` and
  the processed input `.cache/harju_processed_inputs/processed_30min.txt`.
- Forward-sample with all learning rates 0, keeping configurations, and
  compare the contacts with the deposited `Contacts/contacts_0.txt` and the
  local extensions with the deposited 30-min values.
- Run a short learning check (energies should be at a fixed point).
- The audit should record items 1–2 above and the code-version mismatch,
  once confirmed.
