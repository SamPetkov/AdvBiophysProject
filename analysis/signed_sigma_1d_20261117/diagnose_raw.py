"""POST-HOC diagnostic 2: score RAW relative extension (no far-band subtraction).

Question: does any admissible configuration of the declared parent grid (torque <= 22 pN nm)
with c0 in {0.08, 0.10, 0.12} and m in {1, 2} give, in raw values,
  near band (25-105 kb ahead): >= -1 % at 10 min and <= -3 % at 30, 45 and 60 min,
  far band (195-305 kb ahead): between -5 % and +2 % at 10-60 min (data range -4.0..+1.3)?
Also reports the raw-RMS-best configuration on the 30/45-min 40-kb ahead profiles.
Outputs: results/diagnostic_raw/.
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
import diagnose_c0 as D  # noqa: E402
import run_scan as S  # noqa: E402


def main():
    out = HERE / "results" / "diagnostic_raw"
    out.mkdir(parents=True, exist_ok=True)
    S._init()
    T = S._T
    cfgs = [dict(zip(S.GRID, v)) for v in itertools.product(*S.GRID.values())]
    with ProcessPoolExecutor(max_workers=4, initializer=S._init) as ex:
        results = list(ex.map(D.worker, cfgs, chunksize=8))
    cal = T.mask("ahead", (30, 45), 40, S.CAL_AHEAD["xi"])
    near = {t: T.mask("ahead", (t,), 40, DATA.NEAR) for t in (10, 30, 45, 60)}
    far = {t: T.mask("ahead", (t,), 40, DATA.FAR) for t in (10, 30, 45, 60)}
    rows = []
    for cfg, smax, res in results:
        if smax > D.SIGMA_STALL:
            continue
        for m, c0, Em, Rm in res:
            r = dict(cfg, m=m, c0=c0, sigma_front_max=smax, cal_raw_rms_pp=S.rms(Em[cal], T.E[cal]))
            for t in near:
                r[f"near_raw_t{t}"] = float(np.nanmean(Em[near[t]]) * 100)
                r[f"far_raw_t{t}"] = float(np.nanmean(Em[far[t]]) * 100)
            r["criterion"] = bool(r["near_raw_t10"] >= -1 and all(r[f"near_raw_t{t}"] <= -3 for t in (30, 45, 60))
                                  and all(-5 <= r[f"far_raw_t{t}"] <= 2 for t in near))
            r["near_only_criterion"] = bool(r["near_raw_t10"] >= -1 and all(r[f"near_raw_t{t}"] <= -3 for t in (30, 45, 60)))
            r["late_only_criterion"] = bool(all(r[f"near_raw_t{t}"] <= -3 for t in (30, 45, 60))
                                            and all(-5 <= r[f"far_raw_t{t}"] <= 2 for t in (30, 45, 60)))
            rows.append(r)
    data_raw = {f"{b}_t{t}": [float(np.nanmean(T.E[msk & (T.arm == a)]) * 100) for a in ("right", "left")]
                for b, d in (("near", near), ("far", far)) for t, msk in d.items()}
    best = min(rows, key=lambda r: r["cal_raw_rms_pp"])
    (out / "rows.json").write_text(json.dumps(rows, default=float))
    late = sorted([r for r in rows if r["late_only_criterion"]], key=lambda r: r["cal_raw_rms_pp"])
    summ = dict(n_admissible_rows=len(rows), n_criterion=sum(r["criterion"] for r in rows),
                n_late_only=len(late), late_only_examples=late[:10],
                late_only_near_t10_range=[min((r["near_raw_t10"] for r in late), default=None),
                                          max((r["near_raw_t10"] for r in late), default=None)],
                n_near_only=sum(r["near_only_criterion"] for r in rows), data_raw_right_left=data_raw,
                best_raw=best, criterion_rows=[r for r in rows if r["criterion"]][:20],
                near_only_examples=sorted([r for r in rows if r["near_only_criterion"]],
                                          key=lambda r: r["cal_raw_rms_pp"])[:10],
                raw_rms_zero_model=S.rms(np.zeros(cal.sum()), T.E[cal]))
    (out / "summary.json").write_text(json.dumps(summ, indent=1, default=float))
    print(json.dumps({k: summ[k] for k in ("n_admissible_rows", "n_criterion", "n_near_only", "n_late_only",
                                           "late_only_near_t10_range", "best_raw",
                                           "raw_rms_zero_model")}, indent=1, default=float))
    for r in summ["near_only_examples"][:5]:
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main()
