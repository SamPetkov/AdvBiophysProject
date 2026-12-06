"""TM2 (BRIEF.md section 8.4): the measured 40-kb profile BEHIND the fork, and a minimal NAP-eviction model.

Data: authors' deposited inferred-model means (profiles_40kb_raw.csv, mean of the two sister copies), fork bins
from fork_positions.csv. d = distance behind the fork (kb, 40-kb pair centre); age = d / v, with v the mean
fork speed between 10 and 75 min from the fork bins.

Fit 1 (descriptive): y = c0 + A exp(-d / lambda_b), d in [20, d_max], d_max = fork position - 50 kb (max 800).
Fit 2 (minimal NAP eviction): newly replicated DNA has lost its bending NAPs, so its effective segment length is
b_dep > b0; NAPs reload with time constant tau: b(age) = b0 [1 + (r - 1) exp(-age / tau)], r = b_dep / b0.
Gaussian chain: 40-kb distance ~ sqrt(b), so y = c0 + sqrt(1 + (r - 1) exp(-d / (v tau))) - 1.
c0 is the far-behind level (not explained by the model). tau is compared with the authors' Fig. 4C
post-replication time constant, 15.96 min (our reproduction, Reproduction/Figure4/README.md).
Our work, 6 Dec 2026. Numerical fit only; r and tau are not checked against literature values here.
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np
from scipy import optimize

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROF = ROOT / "Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv"
FORKS = ROOT / "analysis/reproduction_bridge_tests/inputs/fork_positions.csv"
TIMES = (30.0, 45.0, 60.0, 75.0)
TAU_4C = 15.96


def load():
    rows = np.genfromtxt(PROF, delimiter=",", names=True)
    forks = np.genfromtxt(FORKS, delimiter=",", names=True)
    f10, f75 = forks[forks["time_min"] == 10][0], forks[forks["time_min"] == 75][0]
    v = 0.5 * ((f75["right_fork_bin"] - f10["right_fork_bin"]) + (f10["left_fork_bin"] - f75["left_fork_bin"])) * 10 / 65.0
    out = {}
    for t in TIMES:
        fr = forks[forks["time_min"] == t][0]
        rb, lb = int(fr["right_fork_bin"]), int(fr["left_fork_bin"])
        sel = rows[rows["time_min"] == t]
        mean = {}
        for b in range(1, 406):
            s = sel[sel["bin_one_based"] == b]
            mean[b] = float(s["relative_extension"].mean())
        arms = {"right": [((rb - b) * 10.0, mean[b]) for b in range(1, rb)],
                "left": [((b - lb - 1) * 10.0, mean[b]) for b in range(lb + 2, 406)]}   # mirror of bin b is 407 - b, so rb <-> lb + 1
        out[t] = {k: (np.array([p[0] for p in a]), np.array([p[1] for p in a])) for k, a in arms.items()}
    return out, float(v)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    data, v = load()
    print(f"mean fork speed 10-75 min: {v:.2f} kb/min")
    res = {"fork_speed_kb_per_min": v, "tau_fig4C_min": TAU_4C, "fits": {}}
    f1 = lambda d, c0, A, lam: c0 + A * np.exp(-d / lam)  # noqa: E731
    f2 = lambda d, c0, r, tau: c0 + np.sqrt(1 + (r - 1) * np.exp(-d / (v * tau))) - 1  # noqa: E731
    print(f"{'t':>3} {'arm':>5} {'dmax':>5} | {'c0 %':>6} {'A %':>6} {'lambda_b kb':>14} | {'c0 %':>6} {'r=b_dep/b0':>12} {'tau min':>12} {'rms %':>6}")
    for t, arms in data.items():
        for arm, (d, y) in arms.items():
            dmax = min(d.max() - 50, 800)
            m = (d >= 20) & (d <= dmax)
            p1, c1 = optimize.curve_fit(f1, d[m], y[m], p0=(0.02, 0.1, 300), bounds=([-1, -1, 5], [1, 1, 5000]), max_nfev=20000)
            p2, c2 = optimize.curve_fit(f2, d[m], y[m], p0=(0.02, 1.2, 15), bounds=([-1, 0.5, 0.2], [1, 5, 500]), max_nfev=20000)
            s1, s2 = np.sqrt(np.diag(c1)), np.sqrt(np.diag(c2))
            rms = float(np.sqrt(np.mean((y[m] - f2(d[m], *p2)) ** 2)))
            res["fits"][f"{int(t)}|{arm}"] = dict(
                d_max_kb=float(dmax), n=int(m.sum()),
                exp=dict(c0=p1[0], A=p1[1], lambda_kb=p1[2], se=list(map(float, s1))),
                nap=dict(c0=p2[0], r=p2[1], tau_min=p2[2], se=list(map(float, s2)), rms=rms),
                profile=dict(d_kb=d.tolist(), rel_ext=y.tolist()))
            print(f"{t:3.0f} {arm:>5} {dmax:5.0f} | {100*p1[0]:+6.2f} {100*p1[1]:+6.2f} {p1[2]:7.0f} ± {s1[2]:4.0f} | "
                  f"{100*p2[0]:+6.2f} {p2[1]:6.3f} ± {s2[1]:.3f} {p2[2]:6.1f} ± {s2[2]:4.1f} {100*rms:6.2f}")
    (HERE / "results/tm2_behind_fork.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print("Fig. 4C time constant:", TAU_4C, "min  ->", round(TAU_4C * v), "kb at this fork speed")


if __name__ == "__main__":
    main()
