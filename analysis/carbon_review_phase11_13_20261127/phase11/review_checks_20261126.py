"""Review checks for Phase 11 (26 Nov 2026 review; docs/CARBON_REVIEW_PHASE11_12_20261126.md).

Read-only on all Phase 11 inputs; writes only results/review_checks_20261126.json, which build_phase11_doc.py reads
for its "Review corrections" section. Computes, from stored maps and replica CSVs:
  1. MC seed noise of the static dSMC7 metric: the same WT map scored against two Delta-smc runs that differ only in
     seed and replica count (s11_dsmc: seed 201, 16 replicas; f11_dsmc: seed 302, 32 replicas), and the 7-zone
     log ratio of the two Delta-smc runs against each other (pure seed noise), for soft22 and hard.
     Scoring code is the Phase 11C one (P4S.sec_zones_logratio on hic.balance maps; hard kernel +0.5/N_cfg off the
     first diagonals, as run_phase11c_fwd_3d_analysis.py).
  2. Effective independent samples per replica from the between-replica variance of the per-configuration binary
     right-arm indicator (p_right_pct): n_eff = p(1 - p) / Var_between(p_rep). Nominal = samples_per_replica.
     This assumes the replicas share one p; it is an estimate of mixing, not an autocorrelation analysis.
"""
from __future__ import annotations

import csv
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import unified_kinetics_engine as UKE  # noqa: F401,E402  (sets sys.path for the project helpers)
import gnet as G  # noqa: E402
import hic  # noqa: E402
import run_phase2_tournament as P2  # noqa: E402
import run_phase4_static_and_external as P4S  # noqa: E402
import run_phase8a_chiral_slip_tournament as P8A  # noqa: E402

ROOT = HERE.parents[1]
ZONES = [z for _, _, z in P2.SEC_ZONES]
S1, S2 = HERE / "track11c_stage1", HERE / "track11c_stage2"


def main() -> None:
    man3 = json.loads((ROOT / "analysis/external_validation_20261121/results/geo_manifest.json").read_text())
    c3 = ROOT / "analysis/external_validation_20261121/geo_cache"
    v0 = hic.valid_mask(hic.load_raw(0))
    r_w = P8A.load_gz(c3 / man3["swarmer_rep1"]["file"]) + P8A.load_gz(c3 / man3["swarmer_rep2"]["file"])
    r_ds = P8A.load_gz(c3 / man3["delta_smc"]["file"])
    v_st = v0 & hic.valid_mask(r_w) & hic.valid_mask(r_ds)
    one = np.ones(G.N)
    real = P4S.sec_zones_logratio(hic.balance(r_ds, one, v_st), hic.balance(r_w, one, v_st), v_st)
    ii, jj = np.meshgrid(np.arange(G.N), np.arange(G.N), indexing="ij")
    nonadj = (np.abs(ii - jj) > 1) & ~((ii == 0) & (jj == G.N - 1)) & ~((ii == G.N - 1) & (jj == 0))

    def load(d, rn, kern):
        m = np.loadtxt(d / f"{rn}_contact_{kern}.txt")
        n = json.loads((d / f"{rn}_metrics.json").read_text())["n_configs"]
        return np.where(nonadj, m + (0.5 / n if kern == "hard" else 0.0), 0.0)

    def zones(a, b):
        return P4S.sec_zones_logratio(hic.balance(a, one, v_st), hic.balance(b, one, v_st), v_st)

    seed = {}
    for kern in ("soft22", "hard"):
        wt = load(S2, "f11_wt", kern)
        out = {}
        for dd, ds in ((S1, "s11_dsmc"), (S2, "f11_dsmc")):
            sz = zones(load(dd, ds, kern), wt)
            a = np.array([sz[z] for z in ZONES]); b = np.array([real[z] for z in ZONES])
            out[f"dsmc7_rms_f11_wt_vs_{ds}"] = float(np.sqrt(np.mean((a - b) ** 2)))
        nz = zones(load(S1, "s11_dsmc", kern), load(S2, "f11_dsmc", kern))
        out["dsmc_vs_dsmc_seed_noise_rms"] = float(np.sqrt(np.mean([nz[z] ** 2 for z in ZONES])))
        wz = zones(load(S1, "s11_k03_j14", kern), load(S2, "f11_ks020_wt", kern))
        out["wt_vs_wt_seed_noise_rms"] = float(np.sqrt(np.mean([wz[z] ** 2 for z in ZONES])))
        seed[kern] = out

    neff = {}
    for f in sorted(S2.glob("*_replicas.csv")):
        rn = f.name[: -len("_replicas.csv")]
        with open(f) as fh:
            p = np.array([float(r["p_right_pct"]) for r in csv.DictReader(fh)]) / 100.0
        nom = json.loads((S2 / f"{rn}_metrics.json").read_text())["samples_per_replica"]
        pm, var = float(p.mean()), float(p.var(ddof=1))
        neff[rn] = dict(n_replicas=int(p.size), nominal_samples_per_replica=int(nom), p_mean=pm,
                        n_eff_per_replica=(pm * (1 - pm) / var) if var > 0 else None)

    res = dict(design=__doc__, dsmc7_seed_noise=seed, n_eff_from_p_right=neff)
    (HERE / "results/review_checks_20261126.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(seed, indent=1))
    for rn, v in neff.items():
        print(f"{rn:30s} n_eff/replica {v['n_eff_per_replica']:.1f} of {v['nominal_samples_per_replica']}" if v["n_eff_per_replica"] else rn)


if __name__ == "__main__":
    main()
