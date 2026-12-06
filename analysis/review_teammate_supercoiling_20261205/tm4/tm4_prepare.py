"""TM4 (BRIEF.md sections 8.4, 9): candidate fork-region mechanisms as Gaussian-truth Hi-C in the authors' input
format, for the validated C2-B / infM pipeline (authors' unmodified single-fork inference on Procida).

Each candidate is a per-cell local length factor lambda (node variance v = lambda^2) on top of the no-mechanics
population layer (measured fork spread, cohesion tau = (2, 25) min, read gain a = 1), exactly as
analysis/fork_mechanisms_20261120/stage2_prepare.py. For a uniform lambda the 40-kb distance changes by lambda - 1.
s = distance ahead of the cell's own fork (kb), age = minutes since the bin was replicated.

Candidates (all parameters fixed before the runs; none is fitted to the inference output):
 N1     positive control: the authors' MD springs (Eq. 5): -10 % / 100 kb ahead, +10 % / 600 kb behind.
 SC10   teammates' supercoiling model, corrected sampling: v = 1 + (r - 1) exp(-s / 10 kb), r = (1 - sbar) / alpha
        at sigma* = 0.00206 (their -2.1 %), alpha = 0.8. [mean over the cell-to-cell barrier position]
 SC100  same with domains of mean 100 kb; sigma* = 0.000897 (gives -5.4 % in the Fig. 4D window; TM3).
 SCLN   same with log-normal domain sizes, mean 10 kb, shape 2.0: v = 1 + (r - 1) P(remaining > s);
        sigma* = 0.00133 (gives -5.4 % in the Fig. 4D window; TM3).
 NAP16  NAP eviction with reload: both daughters lambda = sqrt(1 + (r - 1) exp(-age / 16 min)), r = 1.21
        (+10 % at the fork; 16 min = Fig. 4C time constant).
 PLAT   uniform +5 % on all replicated DNA, both sisters (the plateau seen behind the fork, TM2).
 PULL   +10 % on one sister only (copy 1), the other unchanged: same mean as PLAT (ori-pulling tension on the
        translocated sister). Hi-C cannot tell sisters apart; this asks whether the inference output can.
 GLOB   global compaction of unreplicated DNA only: lambda = 1 - g, g = 2.8 % (30 min), 1.6 % (45 min), the
        far-ahead levels measured in the deposited profiles (check_global_compression.py). No fork-local term.
 SCLNNAP16         SCLN ahead + NAP16 behind.
 SCLNPLATGLOB      SCLN ahead + PLAT behind + GLOB.
Notes (code review, 6 Dec, after submission): sigma* of SC100 / SCLN was tuned with TM3's estimator (mean of sqrt over
barrier positions); the cell-averaged variance used here gives about -5.2 % / -5.1 % in the Fig. 4D window, not -5.4 %.
Cells that have not initiated (weight 6.5e-4 at 30 min) get no GLOB factor.
Nulls and references already exist from C2-B: infB_spread (no mechanics), infB_single, inf_real.

usage: python tm4_prepare.py [NAME ...]     (default: all). Writes analysis/harju_code_c2_20261119/c2_inputs/
infM_TM4<NAME>_{30,45}/ and adds them to that manifest (backup: manifest.json.pre_tm4_20261206).
Our work, 6 Dec 2026.
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import json  # noqa: E402
import pathlib  # noqa: E402
import shutil  # noqa: E402
import sys  # noqa: E402

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
for p in ("analysis/physical_model_20261117", "analysis/harju_code_c2_20261119", "analysis/fork_mechanisms_20261120",
          "analysis/review_teammate_supercoiling_20261205"):
    sys.path.insert(0, str(ROOT / p))
import gnet as G  # noqa: E402
import population as POP  # noqa: E402
import physics as PH  # noqa: E402
import c2_prepare as C2  # noqa: E402
import stage2_prepare as S2  # noqa: E402
from check_model import ALPHA, sbar  # noqa: E402

SUB = 10
GLOB_G = {30: 0.028, 45: 0.016}


def _ahead_s(cell):
    """distance ahead of the cell's own fork for SUB points inside each bin (kb); <= 0 where replicated."""
    right, X = PH._arm_fork(cell)
    y = cell["x"][:, None] + (np.arange(SUB) + 0.5 - SUB / 2) * (G.BIN / SUB)
    return y - X[:, None]


def _sc(cell, sig, surv):
    """v on unreplicated bins: 1 + (r - 1) <P(domain ahead of the fork still covers s)>, sub-bin mean."""
    r = (1 - sbar(sig)) / ALPHA
    s = np.maximum(_ahead_s(cell), 0.0)
    v = 1 + (r - 1) * surv(s).mean(axis=1)
    return np.where(cell["rep"], 1.0, v)


def _ln_surv(mean_kb=10.0, shape=2.0):
    mu = np.log(mean_kb) - shape ** 2 / 2

    def sf(a):
        a = np.maximum(a, 1e-9)
        z = (np.log(a) - mu) / shape
        return (mean_kb * stats.norm.sf(z - shape) - a * stats.norm.sf(z)) / mean_kb
    return sf


SURV = {"SC10": (0.00206, lambda s: np.exp(-s / 10.0)),
        "SC100": (0.000897, lambda s: np.exp(-s / 100.0)),
        "SCLN": (0.00133, _ln_surv())}


def _behind(cell, kind):
    """(v on copy 0, v on copy 1) for replicated bins."""
    rep = cell["rep"]
    one = np.ones(G.N)
    if kind == "NAP16":
        v = 1 + 0.21 * np.exp(-np.nan_to_num(cell["ages"], nan=0.0) / 16.0)
        return np.where(rep, v, 1.0), v
    if kind == "PLAT":
        return np.where(rep, 1.05 ** 2, 1.0), one * 1.05 ** 2
    if kind == "PULL":
        return one, one * 1.10 ** 2
    raise KeyError(kind)


def lam_TM4(topo, cell, parts=(), **kw):
    if not cell["rep"].any():
        return np.ones(topo.n)
    v0, v1 = np.ones(G.N), np.ones(G.N)
    for part in parts:
        if part in SURV:
            v0 = v0 * _sc(cell, *SURV[part])
        elif part == "GLOB":
            v0 = v0 * np.where(cell["rep"], 1.0, (1 - GLOB_G[int(round(cell["t"]))]) ** 2)
        else:
            a, b = _behind(cell, part)
            v0, v1 = v0 * a, v1 * b
    return PH._nodes(topo, v0, v1)


POP.PHYSICS["TM4"] = lam_TM4          # module level: also registered in spawned worker processes

CAND = {"N1": ("N1", {}),
        "SC10": ("TM4", {"parts": ["SC10"]}), "SC100": ("TM4", {"parts": ["SC100"]}),
        "SCLN": ("TM4", {"parts": ["SCLN"]}), "NAP16": ("TM4", {"parts": ["NAP16"]}),
        "PLAT": ("TM4", {"parts": ["PLAT"]}), "PULL": ("TM4", {"parts": ["PULL"]}),
        "GLOB": ("TM4", {"parts": ["GLOB"]}),
        "SCLNNAP16": ("TM4", {"parts": ["SCLN", "NAP16"]}),
        "SCLNPLATGLOB": ("TM4", {"parts": ["SCLN", "PLAT", "GLOB"]})}


def main():
    names = sys.argv[1:] or list(CAND)
    man_f = C2.OUT / "manifest.json"
    bak = man_f.with_name("manifest.json.pre_tm4_20261206")
    if not bak.exists():
        shutil.copy(man_f, bak)
    man = json.loads(man_f.read_text())
    with POP.make_pool(6) as pool:
        for name in names:
            phys, kw = CAND[name]
            for t in (30, 45):
                run = f"infM_TM4{name}_{t}"
                d = C2.OUT / run
                if d.exists():
                    raise SystemExit(f"{d} exists; not overwriting")
                C2.stage_dir(run, t, None, None)
                S2.target(t, phys, kw, 1.0, d / f"processed_{t}min.txt", pool, 1.0)
                man["runs"][run] = dict(stage=t, stage_lin_length=C2.THEIRS[t], fork_table=None,
                                        role=f"TM4 (6 Dec): Gaussian truth + {name} {kw}, cohesion x1, a=1",
                                        target="Gaussian population layer, spread as C2-B, a=1")
                man_f.write_text(json.dumps(man, indent=1))
                print("wrote", run, flush=True)


if __name__ == "__main__":
    main()
