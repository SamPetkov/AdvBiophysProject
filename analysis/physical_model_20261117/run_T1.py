"""T1: inference artefact only (no mechanics). Spec section 3, run only after V1/V2.

Synthetic population Hi-C (Layer B, lambda = 1 in every cell, measured fork dispersion, sister
cohesion) -> the authors' normalisation -> one-fork Gaussian surrogate (Layer C) -> E bands.
Compared with the same surrogate applied to the real maps (V2), and with the authors' deposited E.

Variants (declared): baseline (fitted m, sd, v, gain a; tau_coh = (2, 25) min; Harju model forks);
a = 1; sd = 3 and 9 min; tau_coh x0.5 and x2 in the truth only (P4); no cohesion in the truth;
surrogate with median forks of the dispersion fit instead of the authors' forks.
Outputs: results/T1.json, results/T1_maps.npz (synthetic normalised maps of the baseline)
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import json  # noqa: E402
import pathlib  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gnet as G  # noqa: E402
import hic  # noqa: E402
import population as POP  # noqa: E402
from run_validation import K, TAU, V_HARJU, band_table, compare, contrasts, summarize  # noqa: E402
from surrogate import Surrogate, extension  # noqa: E402

OUT = HERE / "results"


def median_forks(pop):
    v = 0.5 * (pop["vR"] + pop["vL"])
    out = {0: -1}
    for t in hic.TIMES[1:]:
        X = min(v * (t - pop["m"]), G.HALF)
        out[t] = int(round(X / G.BIN - 0.5)) if X > G.BIN / 2 else -1
    return out, v


def _fit(args):
    n, rc, H, coh, v_model = args
    S = Surrogate(n, rc, K=K, tau=TAU, v_model=v_model, coh=coh)
    return S.fit(H, np.ones(G.N, bool))


def infer(maps, rc, forks, v_model, pool, coh=True):
    nm = hic.harju_normalise(maps, np.ones(G.N, bool))
    fits = dict(zip(hic.TIMES, pool.map(_fit, [(forks[t], rc, hic.band_of(nm[t], K), coh, v_model)
                                               for t in hic.TIMES])))
    S0 = Surrogate(-1, rc, K=K, tau=TAU, v_model=v_model, coh=coh)
    E = {}
    for t in hic.TIMES:
        St = Surrogate(forks[t], rc, K=K, tau=TAU, v_model=v_model, coh=coh)
        E[t] = {s: extension(St, fits[t]["theta"], S0, fits[0]["theta"], d) for s, d in hic.SCALES.items()}
    return nm, fits, E


def band_rows(E, forks):
    rows = []
    for t in hic.TIMES[1:]:
        for s, d in hic.SCALES.items():
            if forks[t] < 0:
                continue
            for (b, arm), val in hic.band_means(E[t][s], forks[t], d).items():
                rows.append(dict(t=t, scale=s, band=b, arm=arm, E=val))
    return rows


def synth(pop, rc, tau, pool):
    maps, info = {}, {}
    for t in hic.TIMES:
        maps[t], info[t] = POP.population_map(t, pop, rc, tau=tau, pool=pool)
    return maps, info


def main():
    OUT.mkdir(exist_ok=True)
    t0 = time.perf_counter()
    val = json.loads((OUT / "validation.json").read_text())
    rc = val["rc"]
    pop0 = POP.dispersion_params()
    real_rows = None
    # surrogate on real data (V2, cohesion variant) re-expressed as band rows for the comparison
    real_rows = [dict(t=r["t"], scale=r["scale"], band=r["band"], arm=r["arm"], E=r["surrogate_pp"] / 100)
                 for r in val["V2_coh"]["absolute"]["rows"]]
    har_rows = val["harju_bands"]
    variants = {
        "baseline": (dict(pop0), TAU, "harju"),
        "gain_a=1": (dict(pop0, a=1.0), TAU, "harju"),
        "sd=3": (dict(pop0, sd=3.0), TAU, "harju"),
        "sd=9": (dict(pop0, sd=9.0), TAU, "harju"),
        "tau_coh_x0.5": (dict(pop0), (TAU[0] * 0.5, TAU[1] * 0.5), "harju"),
        "tau_coh_x2": (dict(pop0), (TAU[0] * 2, TAU[1] * 2), "harju"),
        "no_cohesion_truth": (dict(pop0), None, "harju"),
        "median_forks": (dict(pop0), TAU, "median"),
    }
    out = dict(rc=rc, pop=pop0, tau=TAU, variants={})
    with POP.make_pool(6) as pool:   # machine shared with other jobs
        cache = {}
        for name, (pop, tau, fk) in variants.items():
            key = json.dumps([pop, tau])
            if key not in cache:
                cache[key] = synth(pop, rc, tau, pool)
            maps, info = cache[key]
            if fk == "harju":
                forks, vm = hic.HARJU_N, V_HARJU
            else:
                forks, vm = median_forks(pop)
            nm, fits, E = infer(maps, rc, forks, vm, pool)
            rows = band_rows(E, forks)
            res = dict(pop=pop, tau=tau, forks=forks, v_model=vm,
                       states={t: info[t] for t in hic.TIMES},
                       fit=[dict(t=t, rms_log=f["rms_log"], nfev=f["nfev"], status=f["status"]) for t, f in fits.items()],
                       rows=rows,
                       vs_surrogate_real=dict(absolute=summarize(compare(rows, real_rows)) if fk == "harju" else None,
                                              contrast=summarize(compare(contrasts(rows), contrasts(real_rows))) if fk == "harju" else None),
                       vs_harju=dict(absolute=summarize(compare(rows, har_rows)) if fk == "harju" else None))
            out["variants"][name] = res
            if name == "baseline":
                np.savez_compressed(OUT / "T1_maps.npz", **{f"norm_{t}": nm[t] for t in hic.TIMES},
                                    **{f"theta_{t}": fits[t]["theta"] for t in hic.TIMES})
            print(name, "done", round(time.perf_counter() - t0, 1), "s", flush=True)
            (OUT / "T1.json").write_text(json.dumps(out, indent=1, default=float))
    out["runtime_s"] = time.perf_counter() - t0
    (OUT / "T1.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
