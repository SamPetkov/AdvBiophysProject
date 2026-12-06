"""TM2b: which variable organises the extension BEHIND the fork? Global fits over 30/45/60/75 min, both arms,
replicated bins at least 20 kb behind the fork (both copies differ there) (deposited model means; mean of copies).
 A  age since replication:      y = c + A exp(-age/tau)             (NAP eviction + reload, relaxation from the fork)
 B  distance from ori:          y = a_t (1 - exp(-x_ori/ell))        (per-time amplitude, ori-proximal deficit)
 C  plateau:                    y = a_t
 D  age, per-time amplitude:    y = a_t exp(-age/tau)
Also: copy 1 vs copy 2 asymmetry behind the fork (ori-pulling acts on one sister).  Our work, 6 Dec 2026.
"""
import json, pathlib, sys
import numpy as np
from scipy import optimize
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]
sys.stdout.reconfigure(encoding="utf-8")
rows = np.genfromtxt(ROOT / "Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv", delimiter=",", names=True)
forks = np.genfromtxt(ROOT / "analysis/reproduction_bridge_tests/inputs/fork_positions.csv", delimiter=",", names=True)
V = 27.54
T, X, AGE, Y, Y1, Y2 = [], [], [], [], [], []
for t in (30., 45., 60., 75.):
    fr = forks[forks["time_min"] == t][0]; rb, lb = int(fr["right_fork_bin"]), int(fr["left_fork_bin"])
    s = rows[rows["time_min"] == t]
    c = {k: dict(zip(s[s["copy"] == k]["bin_one_based"].astype(int), s[s["copy"] == k]["relative_extension"])) for k in (1, 2)}
    for b in list(range(1, rb - 1)) + list(range(lb + 3, 406)):   # mirror of bin b is 407 - b (rb <-> lb + 1)
        d = (rb - b if b < rb else b - lb - 1) * 10.0
        xo = (b - 1 if b < rb else 406 - b) * 10.0
        T.append(t); X.append(xo); AGE.append(d / V); Y.append(0.5 * (c[1][b] + c[2][b])); Y1.append(c[1][b]); Y2.append(c[2][b])
T, X, AGE, Y, Y1, Y2 = map(np.array, (T, X, AGE, Y, Y1, Y2))
ts = np.unique(T); n = len(Y)
def amp(p): return np.array([p[list(ts).index(t)] for t in T])
models = {
 "A age, global":        (lambda p: p[0] + p[1] * np.exp(-AGE / p[2]), [0.02, 0.05, 15], ([-1, -1, .5], [1, 1, 500])),
 "B ori distance":       (lambda p: amp(p) * (1 - np.exp(-X / p[4])), [.05] * 4 + [200], ([-1] * 4 + [5], [1] * 4 + [3000])),
 "C plateau":            (lambda p: amp(p), [.05] * 4, ([-1] * 4, [1] * 4)),
 "D age, per-time amp":  (lambda p: amp(p) * np.exp(-AGE / p[4]), [.05] * 4 + [30], ([-1] * 4 + [.5], [1] * 4 + [5000])),
}
out = {"n": int(n)}
for name, (f, p0, bd) in models.items():
    r = optimize.least_squares(lambda p: f(p) - Y, p0, bounds=bd)
    rss = float(np.sum(r.fun ** 2)); k = len(p0)
    aic = n * np.log(rss / n) + 2 * k
    out[name] = dict(params=r.x.tolist(), rms_pp=100 * np.sqrt(rss / n), k=k, aic=aic)
    print(f"{name:22s} k={k} RMS {100*np.sqrt(rss/n):.2f} pp  AIC {aic:8.1f}  params {np.round(r.x,4)}")
print("\ncopy asymmetry behind the fork (copy1 - copy2), pp:")
for t in ts:
    m = T == t
    dd = 100 * (Y1[m] - Y2[m])
    print(f"  t={t:.0f}: mean {dd.mean():+.2f}, rms {np.sqrt((dd**2).mean()):.2f}, copy1 mean {100*Y1[m].mean():+.2f}, copy2 mean {100*Y2[m].mean():+.2f}")
    out[f"asym_{int(t)}"] = dict(mean_pp=float(dd.mean()), copy1=float(100*Y1[m].mean()), copy2=float(100*Y2[m].mean()))
(HERE / "results/tm2b_behind_global.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
