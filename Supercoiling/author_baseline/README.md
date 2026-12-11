# Authentic author trajectories and an unchanged 1D source baseline

## New CPU 3D controls — 10 November 2026

Ten short controls now use authenticated native inheritance inputs: all four
lineages at generations 1 and 21 with 20 MD steps per source tick, plus both
generations of lineage 1 at 100 steps. They contain 120 full-precision saved
configurations. The original source uses 3500 steps per tick; these shorter
schedules change both burn-in and relaxation during the 1D drive. They are
execution and schedule-sensitivity controls, not equivalent faster runs of the
published dynamics. Generation 21 warms the **1D SMC history**; each 3D run
starts a new polymer conformation.

[Results](../../docs/AUTHOR_3D_CONTROL_RESULTS_20261110.md) ·
[independent audit](../../docs/AUTHOR_3D_CONTROL_AUDIT_20261110.md) ·
[raw campaign](../results/source3d_inheritance_cpu_20261110/receipt.json) ·
[analysis](../results/source3d_inheritance_cpu_analysis_20261110/summary.json) ·
[actual-frame movie](../results/source3d_inheritance_cpu_analysis_20261110/chromosome_pair.gif).

The source force file `upstream/forces.py` is now also retained verbatim and
authenticated: the manifest contains **eleven** original source files.
Polychrom is pinned to `11a870cac8a3b168a2e0e11995d2e899c3ceb657`.
The original force routine and bond updater are unchanged; a wrapper supplies
explicit random seeds, CPU threads, full-precision observations and incremental
persistence. Its source snapshot and all native input hashes are retained.

For a separate Python 3.12 CPU environment, install
`requirements-3d-cpu.txt`, then build the pinned Polychrom checkout using
`CC=gcc CXX=g++ python -m pip install --no-build-isolation /path/to/polychrom`.
The unchanged 1D Cython core still uses its separate NumPy-1.x environment.
To reproduce the **bounded** campaign with fresh output:

```sh
python Supercoiling/author_baseline/run_3d_inheritance_campaign.py \
  --output Supercoiling/results/source3d_inheritance_cpu_new --max-seconds 600
python Supercoiling/author_baseline/analyze_3d_comparison.py \
  --input Supercoiling/results/source3d_inheritance_cpu_new \
  --output Supercoiling/results/source3d_inheritance_cpu_new_analysis
```

This command reads the committed native NPZ files directly and verifies them
against the earlier eight-input receipt. It never launches a production source
ensemble. A slower machine may hit the cap; partial outputs remain visibly
incomplete. The saved-data analysis itself requires NumPy and Matplotlib, not
OpenMM. Explicit seeds do not guarantee bitwise agreement across platforms.

## Historical acquisition and original 1D runs

**Verified 8 November 2026:** one complete deposited 1D SMC HDF5 member was
retrieved from Zenodo using only a bounded 10-MiB archive prefix. Two small
CPU runs of the unchanged, Git-blob-verified author Cython cores also completed.
The adapter was exercised against real author positions, not only synthetic
format fixtures. None of this is a full Figure 5/3D/MaxEnt reproduction.

## What was acquired, and what is authenticated?

[Zenodo record 15099820](https://doi.org/10.5281/zenodo.15099820), revision 4,
contains `Results_MD_1D.tar.gz` (2,383,570,875 bytes; published MD5
`f798eea41ae29d0a2a06b04ab2aee1e5`). The download request used
`Range: bytes=0-10485759`, and the server returned HTTP 206 with that exact
range. The first complete HDF5 member was extracted in memory; the full
2.38-GB archive was **not** downloaded.

Member path, preserved in [the acquisition receipt](results/zenodo_acquisition.json):

```text
Results_MD_1D/
  Replicating_fork_bypass_caulobacter_N_1620_M_40_loopsize_480.00000000000006_ter_size_40_ter_strength_100_ori_aff_14580.000000000004_t_stall_0.11666666666666667/
    simulation_346.h5
```

The complete member is 6,263,296 bytes with local SHA-256
`e96a5797c03cef89f1fe623198d06c6b99beb524e13501efa73c8d25d77b5555`.
The deposited data are CC BY 4.0, attributed to Joris Messelink and Janni Harju.
**The whole-archive MD5 and gzip end-of-stream CRC were not verified**, because
only the prefix was downloaded. Local member hashing is not a substitute for
those checks. The acquisition script records this limitation explicitly and
refuses a server response that ignores the bounded Range request.

The HDF5 has no root or dataset attributes: it does not record a seed, input
parameter dictionary, or source commit. The deposited path indicates a
fork-bypass variant and `ori_aff=14580`; under the current source formula this
would correspond to origin-loading fraction 0.9. That folder-name inference
is **not** an authenticated full simulation configuration.

The independently retrieved source is pinned at
[`dc4a0d00986ea15470a25f90b1d5ffd99da72902`](https://github.com/PLSysGitHub/loop-extrusion_with_replication/tree/dc4a0d00986ea15470a25f90b1d5ffd99da72902),
a commit dated **14 May 2026**, later than the **3 April 2025** Zenodo deposit.
Therefore we do not claim that this exact source revision generated the
deposited realization. The ten initially retained files under `upstream/` are byte-for-byte
copies of their pinned Git blobs, with the authors' MIT license retained.
[source_manifest.json](source_manifest.json) records URLs, byte sizes, and Git
blob SHA-1s; `run.py --verify-only` independently recomputes every blob hash.

## Time and chromosome indexing: now checked on actual data

The [deposited-trajectory audit](results/zenodo_audit.json) establishes:

| Quantity | Observed or source-verified meaning |
| --- | --- |
| `l_sites`, `r_sites` | Integer arrays, shape `(4800,80)`; 80 reusable slots for initial `M=40` |
| `forks` | Integer array, shape `(4800,2)` |
| `ts` | Float64 array, shape `(4800,)`; **minutes**, not seconds or frame number |
| Actual recorded times | 0.017486211391687823 to 89.07299233268942 min |
| Inter-frame spacing | 0.01666679060049603 to 0.03582991626124343 min |
| Native fork order | First fork decreases from 1619; second increases from 0 |
| Unreplicated parent | Strictly between `sort(forks)[0]` and `sort(forks)[1]`, on copy 0 |
| Site code | `-1`: unbound/inactive; `0..1619`: copy 0; `1620..3239`: second copy |
| Genomic conversion | 4050 kb / 1620 beads = 2.5 kb per bead |
| Replication complete | First equal-fork frame 4487, at 83.40932870479129 min |

Copy-0 sites **outside** the fork interval are already replicated primary
arcs, not unreplicated parent. Copy-0 membership alone is insufficient.
The audit found zero inconsistent left/right bound-state pairs and zero
second-copy legs in the unreplicated interval over all 4800 frames.

Time units follow the source chain: `c_crescentus` sets replication and SMC
rates per minute; the 1D wrapper uses `delta_t_sec/60`; the core saves
`system.time-BURNIN_TIME`. Sampling is event-triggered: after each saved
frame the threshold is reset to that actual event time. It is **not an exact
1-second grid**, and a fixed number of samples can extend beyond `T_MAX`.
No zero-time snapshot is saved. Do not silently extend the first sample back
to time zero or replace `ts` by a frame-index clock. The 3D source separately
queries these trajectories on its own nominal clock using preceding samples;
our audit does not rerun that 3D scheduling.

## Identity limitation: positions are not molecular binding episodes

An SMC **column is a reusable slot**. The source permits detachment followed
by zero-delay rebinding, and the saved HDF5 has no event log or binding-episode
identifier. Thus a column can jump without any saved `-1` state; even a smooth
short slice cannot prove no hidden detach/rebind. The audit's circular-distance
jump screen excludes origin wrapping, but remains a diagnostic, not proof of
single-molecule identity. The existing optional maximum-speed screen also
does not confer that identity: individual waiting times are stochastic.

The [compact deposited fixture](results/zenodo_adapter_fixture.json) contains
an **exact contiguous 60-row, one-column projection** of raw data: original
slot 2, right leg, left *sorted* fork. It retains original slot/frame mapping,
the full member hash, raw timestamps, both leg arrays, and the two fork arrays.
No interpolation, smoothing, reindexing of sites, or imputation was applied.
The slot is remapped to column 0 only in this one-column test fixture.

Current adapter options tested on the full acquired HDF5:

```python
dict(
    smc_index=2, leg="right", fork_side="left",
    n_parent_beads=1620, genome_kb=4050.,
    time_zero_min=0.017486211391687823,
    duration_min=1.1704435738785046,
    max_step_speed_kb_min=1000.,
)
```

The resulting observed head distance is **45–65 kb**. The 1000-kb/min screen
is a permissive jump diagnostic, not an inferred motor speed. With default
`time_zero_min=0`, the adapter correctly rejects because the data do not span
zero. After replication completion the strict parental interval disappears
and must be rejected. Any mechanistic use of the accepted short slice must
remain labeled **observed slot-position forcing, binding identity unknown**.

## Unchanged-source CPU runs

The Cython event kernels are unmodified. `run.py` reconstructs the same
parameter formulas used by the author `c_crescentus`/1D wrapper without
importing unused 3D Polychrom dependencies. The baseline uses original
N=1620, M=40, 4050-kb genome, 1200-kb mean loop-size setting, 18-kb/min
SMC step rate, 85-min mean replication time, enhanced terminus offloading
100, and origin-loading fraction 0.5. This differs from the deposited
member's inferred origin-loading condition, so the two are not presented
as matching realizations or ensembles.

| Run | Original mechanics | Workload | Actual first/last `ts` (min) |
| --- | --- | --- | --- |
| [Default driver core](results/driver_default/source_run_receipt.json) | `replicating_bacterial_bypassing` | Original 340-min burn-in and requested 80-min recording; 1 generation instead of 200, no 20-generation skip, no 3D | 0.0230928602 / 89.5284485763 |
| [Fork-bypass smoke run](results/source_run_receipt.json) | `replicating_bacterial_bypassing_fork_bypassing` | 10-min burn-in, requested 10-min recording; 1 generation, no skip, no 3D | 0.0190840893 / 11.6602541368 |

Both preserve 1-second nominal output spacing. After compilation, simulation
wall times were approximately 2.09 s and 0.17 s respectively; these are local
1D timings, not 3D performance estimates. The default-core output contains
4800 frames; the smoke output contains 600. Separate audits and exact 60-row
fixtures are retained for both. Rates are stored losslessly as run-length
segments with dtype, shape, and SHA-256 of reconstructed bytes; tests verify
that decoding exactly recovers the original arrays.

**There is no reproducible fixed seed.** The unchanged author source calls
`np.random.seed()` without an argument at import and after every snapshot.
The receipt records `seed: null`; invoking this runner again generates a new
realization. No monkey-patching of random-number functions was done. Exact
retained slices and SHA-256s make the *observed outputs* auditable, not the
stochastic stream reproducible. The compiler also reported upstream deprecated
NumPy-C-API and potentially-uninitialized-status warnings; these were retained,
not fixed while labeling the source unchanged. No runtime assertion or
RuntimeWarning was observed in the completed runs.

## Reproduce the source and audit checks

Use an isolated environment: the unmodified `.pyx` files use `numpy.float_t`,
so NumPy 1.x is pinned. A C compiler and Python development headers are needed.

```bash
python -m venv Supercoiling/author_baseline/.venv
Supercoiling/author_baseline/.venv/bin/python -m pip install -r Supercoiling/author_baseline/requirements.txt
Supercoiling/author_baseline/.venv/bin/python Supercoiling/author_baseline/run.py --verify-only
CC=gcc CXX=g++ OPENBLAS_NUM_THREADS=1 Supercoiling/author_baseline/.venv/bin/python -W error::RuntimeWarning Supercoiling/author_baseline/run.py --variant default --burnin-min 340 --duration-min 80 --output-dir Supercoiling/author_baseline/results/new_default
CC=gcc CXX=g++ OPENBLAS_NUM_THREADS=1 Supercoiling/author_baseline/.venv/bin/python -W error::RuntimeWarning Supercoiling/author_baseline/run.py --variant fork_bypass --output-dir Supercoiling/author_baseline/results/new_fork_bypass
python Supercoiling/author_baseline/acquire_zenodo_member.py
Supercoiling/author_baseline/.venv/bin/python Supercoiling/author_baseline/audit.py Supercoiling/author_baseline/results/zenodo_first_1d.h5 --label zenodo
python -W error::RuntimeWarning -m unittest discover -s Supercoiling/author_baseline -p 'test*.py' -v
```

**Five focused tests passed**, covering byte-identical upstream source,
original rate formulas, exact compact-receipt round trips, bounded-acquisition
provenance, and retained authentic fixture hashes/identity disclaimers. The
current adapter was also invoked successfully on all three full HDF5 inputs.
Raw HDF5 files, dependencies, and build outputs are ignored; the committed
JSON slices, receipts, source manifest, scripts, and source license suffice
for lightweight provenance and adapter tests. Acquiring the larger member
again is optional and requires network access to Zenodo.

## Original 3D CUDA continuation (9 November)

The pinned 3D polymer now executes in WSL with CUDA OpenMM 8.6.1 and Polychrom
commit `11a870cac8a3b168a2e0e11995d2e899c3ceb657`. Source `forces.py` is loaded
in memory exactly as required by upstream; source force laws are unchanged.
The six-configuration short control completed in 320.63 seconds. A separate
single 4,800-frame, approximately 80-minute source schedule completed in 52.4
minutes with 80 finite configurations;
consult [dated receipts](../../Reproduction/Figure5/results/20261109) for status.
It is not the 200-trajectory production ensemble or explicit torsional DNA.

```bash
bash Supercoiling/author_baseline/setup_3d_environment.sh
OPENBLAS_NUM_THREADS=1 ~/.cache/advbiophys/venv/bin/python Supercoiling/author_baseline/run.py --variant default --burnin-min 340 --duration-min 80 --output-dir .cache/baseline1d_new
OPENBLAS_NUM_THREADS=1 ~/.cache/advbiophys/venv/bin/python Supercoiling/author_baseline/run_3d_pilot.py --input .cache/baseline1d_new/source_run_1d.h5 --output .cache/source3d_new
```

The setup script requires Linux Python 3.11/3.12, venv, git, a compiler and a
compatible NVIDIA driver. It does not install system packages or launch a
simulation. The environment and source pins were exercised locally; the new
bootstrap wrapper itself has been syntax checked, not independently installed
in a second empty environment. The full-schedule options are `--frames 4800
--save-every 60 --allow-full-cycle`; the Windows persistent launcher is
`start_3d_background.ps1`. Choose a new output name for every run.

After an unexplained interrupted process lost its buffered output, the runner
was instrumented to flush each saved frame and write an OpenMM checkpoint.
The checkpoint alone is not a complete restart: the Python bond-updater state
must also be reconstructed. The first persistent run's progress counter used
the wrong Polychrom attribute; actual HDF5 frame groups and final diagnostics
are authoritative. The correction is recorded explicitly in its receipt note.
No force, integrator or RNG call was changed by persistence instrumentation.

Remaining scientific work: matching author ensembles/generations and published
conditions, event-resolved binding-episode instrumentation in a separately
labelled modified kernel, production 3D ensemble/convergence, and the proposed
torsion/GapR/topoisomerase extension. None is implied by this checkpoint.
