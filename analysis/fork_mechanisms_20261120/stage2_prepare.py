"""Stage 2 inputs: Gaussian-truth Hi-C (fork spread + one behind-fork mechanism) in the authors' input format,
added to the C2 inputs so that the validated C2-B inference pipeline and readout can be reused unchanged.
The no-mechanics baseline is C2-B's infB_spread_{30,45} (same construction, T1).
usage: python stage2_prepare.py NAME PHYS 'JSON_KW' COHESION_FACTOR [GAIN_A=1]   (e.g. M1_tau10 M1 '{"tau_g": 10}' 1.0)
Writes analysis/harju_code_c2_20261119/c2_inputs/infM_<NAME>_{30,45}/ and adds them to its manifest.json.
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import json  # noqa: E402
import pathlib  # noqa: E402
import sys  # noqa: E402

import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "analysis/physical_model_20261117"))
sys.path.insert(0, str(ROOT / "analysis/harju_code_c2_20261119"))
import gnet as G  # noqa: E402
import population as POP  # noqa: E402
import c2_prepare as C2  # noqa: E402

TAU = (2.0, 25.0)


def target(t, phys, kw, f, out_file, pool, a=1.0):
    rc = json.loads((ROOT / "analysis/physical_model_20261117/results/validation.json").read_text())["rc"]
    pop = POP.dispersion_params()
    pop["a"] = a
    v = 0.5 * (pop["vR"] + pop["vL"])
    if t == 30:
        pop["m"] = t - C2.THEIRS[t] * 2.5 / v
    C, _ = POP.population_map(t, pop, rc, tau=(TAU[0] * f, TAU[1] * f), phys=phys, kw=kw, pool=pool)
    M = np.roll(np.roll(C, 305, axis=0), 305, axis=1)
    i, j = np.meshgrid(np.arange(G.N), np.arange(G.N), indexing="ij")
    mask = np.abs(i - j) > 1
    mask[0, G.N - 1] = mask[G.N - 1, 0] = False
    M = np.where(mask, 0.5 * (M + M.T), 0.0)
    M *= G.N / M.sum()
    np.savetxt(out_file, M, fmt="%.8g")


def main():
    name, phys, kw, f = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), float(sys.argv[4])
    a = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
    man_f = C2.OUT / "manifest.json"
    man = json.loads(man_f.read_text())
    with POP.make_pool(6) as pool:
        for t in (30, 45):
            run = f"infM_{name}_{t}"
            d = C2.OUT / run
            if d.exists():
                import shutil
                shutil.rmtree(d)
            C2.stage_dir(run, t, None, None)
            target(t, phys, kw, f, d / f"processed_{t}min.txt", pool, a)
            man["runs"][run] = dict(stage=t, stage_lin_length=C2.THEIRS[t], fork_table=None,
                                    role=f"fork-mechanism Stage 2: Gaussian truth + {phys} {kw}, cohesion x{f}, read gain a={a}",
                                    target=f"Gaussian population layer, spread as C2-B, gain a={a}")
            print("wrote", run)
    man_f.write_text(json.dumps(man, indent=1))


if __name__ == "__main__":
    main()
