# AdvBiophysProject

Advanced biophysics project on the dynamic organization of a replicating bacterial chromosome, based on Harju *et al.* and its supplementary material.

The immediate research question is whether a **conservative nucleoid-associated-protein (NAP) model coupled to fork-generated torsional stress** can explain the localization, signs, spatial widths, and relaxation times of the inferred chromosome wake:

- extension behind the replication fork;
- compaction ahead of the fork;
- approximately 10--20 min relaxation behind the fork;
- approximately 50--100 kb compacted region ahead and a longer wake behind.

The repository begins from a checked reproduction of the existing Part 6 NAP calculations. Those calculations predict **protein occupancy**, not chromosome strain. The central next task is therefore to couple occupancy and an effective torsional-load field to a calibrated mechanical observable, while keeping protein accounting explicit.

## Repository map

- `analysis/nap_binding_checked/` -- checked Part 6 source, rerun scripts, and numerical outputs.
- `docs/research_directions.md` -- ranked directions with feasibility, novelty, and falsification criteria.
- `docs/model_contract.md` -- precise distinction between conserved quantities, imposed assumptions, and predicted observables.
- `paper/` -- initial LaTeX manuscript scaffold and bibliography.
- `presentation/` -- 8-minute presentation storyboard with speaker notes and backup-slide plan.
- `.github/workflows/ci.yml` -- reproducibility checks for the audited modules.

## Reproduce the checked calculations

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\\Scripts\\activate
pip install -r analysis/nap_binding_checked/requirements.txt
python analysis/nap_binding_checked/run_part6_audit.py
python analysis/nap_binding_checked/check_newer_modules.py
```

The current audit establishes only the following narrow statement:

> The implemented conservation laws, travelling-front calculation, finite-pool examples, and two later reduced modules reproduce under their stated assumptions. They do not yet constitute a quantitative fit of chromosome extension.

## Current recommendation

For the deadline, develop a **one-dimensional moving-front NAP--torsional-load model** before attempting whole-chromosome molecular dynamics. It directly tests localization and coupling, reuses the verified code, and gives a falsifiable phase diagram. A reduced polymer simulation can then calibrate the occupancy/load-to-extension map.

## Licensing

- Source code and computational workflows: **Apache License 2.0** (`LICENSE`).
- Original prose, manuscript material, and presentation material in `docs/`, `paper/`, and `presentation/`: **CC BY 4.0** (`LICENSE-DOCS.md`).
- Third-party papers, data, and upstream repositories are not relicensed here. See `THIRD_PARTY_NOTICES.md`.

## Status

Research draft. Numerical examples in the repository are model checks, not validated biological parameter estimates.
