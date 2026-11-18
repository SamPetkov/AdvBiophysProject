# Option C: the authors' own inference code. Findings and run brief

17 November 2026. The code has been found and read, but **nothing has been
cloned, built or run.**

## What was found

| Item | Finding | Source |
|---|---|---|
| Inference code | **github.com/JorisJBM/ChromMaxEnt4D**: C++11, CMake, std::thread, Boost and Eigen headers, 19 commits, last commit 19 Apr 2025. No README; no licence file seen | v2 "Code and data availability"; repository pages (read only) |
| How it runs | No command-line arguments: settings are edited in `main.cpp`. 405 bins × 4 = 1620 lattice monomers, ori at monomer 1220, cylinder radius 3.2. 30 threads; 81 learning rounds of 4e6·√(k+1) moves per thread after 3e7 burn-in. Update ΔE = 0.05 (sim − target)/√target, capped, with the mean energy subtracted (the zero-energy condition S8). Fits only \|i−j\| ≥ 2 | `main.cpp` |
| Fork distribution | **Present until 15 Apr 2025 and then removed** (commit `8b8ca43`): per-thread fork positions, flat or Gaussian (`gaussian_width = 69`, units not stated), weighted averaging. The comment says "Not used in current implementation of the code". Per-thread `lin_length` and `read_fork_distribution` remain in the current code | Commit history; diff; `main.cpp` at `8112ae1` |
| Inputs the published fits read | `..._after_normalization_rotated_rescaled_t0.txt`, extracted from the pinned analysis repository's git objects to `.cache/harju_processed_inputs/`. They agree with my SI §2.1 re-implementation (correlation 0.98 per separation); s = 0, 1 are zeroed; low-coverage bins are balanced, not masked | Analysis repository at `65451b7` |
| Published run settings | `sim_params.txt` of every deposited run: e.g. 10 min, 20 threads × 2e8 moves, cell length 19, lin_length 72 monomers (= 180 kb), warm-started from iteration 49; 60 min, 250 threads × 2e7 moves | Deposited archive (already on disk) |
| Stage input files (`Input/<bacteria>/<bacteria>_stage_<t>.txt`: lin_length, cell length, ori constraints, separation targets) | **Not found.** They would have to be rebuilt from `sim_params.txt` and the SI ori-distance data. The deposited converged energies (`Converged_energies/`) allow warm starts | — |
| Toolchain here | WSL Ubuntu with g++, cmake, libboost-dev 1.83, libeigen3-dev 3.4 already installed (24 logical cores, shared with other jobs). Windows MinGW g++ 13.2 is also present | Checked |

## Proposed runs (each needs your yes)

**C0. Clone, build, benchmark and reproduce one fit (about 1–2 h).**
- Clone the repository at HEAD and at `8112ae1` (small download).
- Build in WSL and measure moves per second.
- Rebuild the 30-min stage file.
- Warm-start from the authors' converged 30-min energies, run the
  single-fork model, and check it reproduces their deposited contacts and
  extension values.
- **Stop if it does not reproduce.**

**C1. Their inference, their data, the measured fork spread.**
- Use the per-thread fork mechanism the code already has, with fork
  positions from our dispersion fit as thread quantiles.
- Optionally include the non-replicating fraction 1 − a as fork-0 threads.
- Re-infer at 10/30/45/60 min, warm-started from their energies.
- **Question:** does the fork-local compaction/extension pattern survive
  when forks are spread as measured?

**C2. Zero-mechanics test inside their own model.**
- Forward-simulate their t = 0 converged energies (no mechanics) with the
  measured fork spread: no learning, only sampling.
- Feed the resulting contact maps to their single-fork inference.
- Whatever pattern comes out is artefact by construction.
- This avoids every stand-in used so far.

**Cost.** Unknown until C0's benchmark. Assuming roughly 1–3 µs per move,
one full time point is about 1–3 h on this machine. C1 and C2 together are
about 10–30 h of compute; warm starts should cut this.

**Not included:**
- contacting the authors;
- any change to their physics;
- any claim about why the fork-distribution option was not used.
