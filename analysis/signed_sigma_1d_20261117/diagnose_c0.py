"""POST-HOC diagnostic (not the declared protocol): re-score the parent grid with the
compaction scale c0 taken from the LOCAL-daughter behind calibration (D_d = 0) and a
torque admissibility filter (front torque <= 22 pN nm at P = 24 nm, i.e. sigma <= 0.127).

The declared protocol (run_scan.py) selected well-mixed daughters, which inflated c0 to
0.31; this script asks whether that coupling, rather than the parent physics, caused the
failure. Outputs go to results/diagnostic_local_c0/ and never overwrite declared results.
"""
from __future__ import annotations

import itertools
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import data as DATA  # noqa: E402
import model as M  # noqa: E402
import run_scan as S  # noqa: E402

C0S = {1: [0.08, 0.10, 0.12], 2: [0.08, 0.10]}
SIGMA_STALL = 22.0 / M.torque_pN_nm(1.0)


def worker(cfg):
    T = S._T
    p = S.make_params(cfg)
    out = M.run(p, T.fork_t, T.fork_x, [0.0] + S.OBS)
    snaps = {t: out["snaps"][min(out["snaps"], key=lambda k: abs(k - t))] for t in S.OBS}
    res = []
    for m, c0s in C0S.items():
        for c0 in c0s:
            gref = M.g_of_sigma(np.array([p.sigma0]), p, c0, m, abs(p.sigma0))[0]
            g = {t: M.g_of_sigma(snaps[t]["sigma"], p, c0, m, abs(p.sigma0)) for t in S.OBS}
            Em, Rm = S.model_E_table(g, T, p.dx, gref)
            res.append((m, c0, Em, Rm))
    return cfg, float(out["sigma_front"][:, 1].max()), res


def main():
    out = HERE / "results" / "diagnostic_local_c0"
    out.mkdir(parents=True, exist_ok=True)
    S._init()
    T = S._T
    cfgs = [dict(zip(S.GRID, v)) for v in itertools.product(*S.GRID.values())]
    with ProcessPoolExecutor(max_workers=4, initializer=S._init) as ex:
        results = list(ex.map(worker, cfgs, chunksize=8))
    sets = {
        "cal": T.mask("ahead", (30, 45), 40, S.CAL_AHEAD["xi"]),
        "h10": T.mask("ahead", (10,), 40, S.CAL_AHEAD["xi"]),
        "h60": T.mask("ahead", (60,), 40, S.CAL_AHEAD["xi"]),
        "h20kb": T.mask("ahead", (10, 30, 45, 60), 20, S.CAL_AHEAD["xi"]),
        "h80kb": T.mask("ahead", (10, 30, 45, 60), 80, S.CAL_AHEAD["xi"]),
    }
    near = {t: T.mask("ahead", (t,), 40, DATA.NEAR) for t in (10, 30, 45, 60)}
    rows = []
    for cfg, smax, res in results:
        for m, c0, Em, Rm in res:
            r = dict(cfg, m=m, c0=c0, sigma_front_max=smax, admissible=bool(smax <= SIGMA_STALL))
            for k, msk in sets.items():
                r[k + "_rms_pp"] = S.rms(Rm[msk], T.R[msk])
            for t, msk in near.items():
                r[f"near_t{t}_pp"] = float(np.nanmean(Rm[msk]) * 100)
            rows.append(r)
    adm = [r for r in rows if r["admissible"]]
    best = min(adm, key=lambda r: r["cal_rms_pp"])
    good = [r for r in adm if r["cal_rms_pp"] <= 1.1 * best["cal_rms_pp"]]
    best_pos10 = min((r for r in adm if r["near_t10_pp"] > 0), key=lambda r: r["cal_rms_pp"])
    summ = dict(n_rows=len(rows), n_admissible=len(adm), best=best, best_with_positive_t10=best_pos10,
                n_good=len(good),
                good_fraction_positive_t10=float(np.mean([r["near_t10_pp"] > 0 for r in good])),
                good_ranges={k: [float(min(r[k] for r in good)), float(max(r[k] for r in good))]
                             for k in best if k.endswith("_pp")})
    (out / "rows.json").write_text(json.dumps(rows, default=float))
    (out / "summary.json").write_text(json.dumps(summ, indent=1, default=float))
    print(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    main()
