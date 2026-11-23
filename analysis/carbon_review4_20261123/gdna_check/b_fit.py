"""Task B/C: independent re-implementation of the asynchronous copy-number fit on gDNA and Hi-C.

model: rel(d,t) = (1 + a r)/mean(1 + a r),  r = Phi((t - d/v_arm - m)/sd)
Two normalisation conventions:
  'theirs': model mean over ALL 405 bins, data as supplied (ratio of two mean-1 profiles; not renormalised)
  'renorm': data and model both normalised to mean 1 over the bins actually fitted (per time)
"""
import json, pathlib, sys
import numpy as np
from scipy.optimize import least_squares
from scipy.special import ndtr

S = pathlib.Path(sys.argv[1])
z = np.load(S / "binned.npz")
T = (0, 10, 30, 45, 60, 75)
g = {t: z[f"g{t}"] for t in T}
h = {t: z[f"h{t}"] for t in T}
N = 405
L = float(sys.argv[2]) if len(sys.argv) > 2 else 4050.0   # genome length used for arm split (theirs: 4050)
x = 10.0 * (np.arange(N) + 0.5)
right = x <= L / 2
d = np.where(right, x, L - x)

def model(p, t, mask, conv):
    m, sd, vR, vL, a = p
    v = np.where(right, vR, vL)
    y = 1.0 + a * ndtr((t - d / v - m) / sd)
    return y / (y.mean() if conv == "theirs" else y[mask].mean())

def prep(data, mask, conv):
    if conv == "theirs":
        return data
    return {t: data[t] / np.nanmean(data[t][mask]) for t in data}

def fit(data, mask, times, conv="renorm", fix_a=None, starts=None):
    dat = prep(data, mask, conv)
    def res(q):
        p = list(q) + [fix_a] if fix_a is not None else q
        return np.concatenate([(dat[t] - model(p, t, mask, conv))[mask] for t in times])
    best = None
    m0s = (-5.0, 0.0, 5.0, 10.0, 15.0, 20.0, 25.0)
    for m0 in m0s:
        for sd0 in (2.0, 6.0, 11.0, 18.0):
            for v0 in (28.0, 36.0, 45.0):
                for a0 in ((0.4, 0.9, 1.5) if fix_a is None else (None,)):
                    p0 = [m0, sd0, v0, v0] + ([a0] if fix_a is None else [])
                    lb = [-40.0, 0.05, 5.0, 5.0] + ([0.02] if fix_a is None else [])
                    ub = [60.0, 40.0, 120.0, 120.0] + ([5.0] if fix_a is None else [])
                    try:
                        r = least_squares(res, p0, bounds=(lb, ub), x_scale="jac")
                    except Exception:
                        continue
                    if best is None or r.cost < best.cost:
                        best = r
    p = list(best.x) + ([fix_a] if fix_a is not None else [])
    n = best.fun.size
    rms = float(np.sqrt(2 * best.cost / n))
    out = dict(p=[float(v) for v in p], rms=rms, n=n)
    if fix_a is None:
        J = best.jac
        s2 = 2 * best.cost / (n - J.shape[1])
        cov = np.linalg.pinv(J.T @ J) * s2
        se = np.sqrt(np.diag(cov))
        corr = cov / np.outer(se, se)
        out["se"] = se.tolist()
        out["corr"] = np.round(corr, 3).tolist()
        # lag-1 autocorrelation of residuals within each time block -> effective n
        rho = []
        k = 0
        for t in times:
            nt = int(mask.sum())
            rr = best.fun[k:k + nt]; k += nt
            rho.append(np.corrcoef(rr[:-1], rr[1:])[0, 1])
        rho = float(np.mean(rho))
        out["resid_lag1_autocorr"] = rho
        out["se_inflation_AR1"] = float(np.sqrt((1 + rho) / (1 - rho)))
    out["rms_by_time"] = {t: float(np.sqrt(np.nanmean((dat[t] - model(p, t, mask, conv))[mask] ** 2)))
                          for t in dat if t > 0}
    return out

def fmt(o):
    m, sd, vR, vL, a = o["p"]
    s = f"a={a:.3f} m={m:.2f} sd={sd:.2f} vR={vR:.1f} vL={vL:.1f} rms={o['rms']:.4f}"
    if "se" in o:
        s += " | SE a={:.3f} m={:.2f} sd={:.2f} vR={:.2f} vL={:.2f}".format(o["se"][4], *o["se"][:4])
        s += f" | AR1 rho={o['resid_lag1_autocorr']:.2f} SE x{o['se_inflation_AR1']:.2f}"
    s += " | oos rms " + " ".join(f"{t}:{v:.4f}" for t, v in o["rms_by_time"].items())
    return s

results = {}
FT = (30, 45, 60)
all_mask = np.ones(N, bool)
hgood = h[0] > 0.2
spike = (g[0] > 1.6) | (g[0] < 0.5)
clean = ~spike
datasets = {
    "HiC_rel(h_t/h_0), Hi-C good mask": ({t: np.where(hgood, h[t] / np.where(hgood, h[0], 1), np.nan) for t in T if t}, hgood),
    "gDNA direct g_t, all 405": ({t: g[t] for t in T if t}, all_mask),
    "gDNA ratio g_t/g_0, clean (0.5<g0<1.6)": ({t: g[t] / g[0] for t in T if t}, clean),
    "gDNA ratio g_t/g_0, all 405 (unmasked)": ({t: g[t] / g[0] for t in T if t}, all_mask),
    "gDNA ratio g_t/g_0, Hi-C good & clean": ({t: g[t] / g[0] for t in T if t}, hgood & clean),
    "gDNA direct g_t, Hi-C good & clean": ({t: g[t] for t in T if t}, hgood & clean),
}
for conv in ("theirs", "renorm"):
    for name, (data, mask) in datasets.items():
        o = fit(data, mask, FT, conv)
        results[f"{conv} | {name}"] = o
        print(f"[{conv:6s}] {name:42s} n={int(mask.sum())}: {fmt(o)}", flush=True)
        if conv == "renorm":
            print("          param corr (m,sd,vR,vL,a):", o["corr"])
# mean of data over fitted bins (normalisation mismatch in 'theirs')
for name, (data, mask) in datasets.items():
    print(f"mean over fitted bins, {name}: " + " ".join(f"{t}:{np.nanmean(data[t][mask]):.4f}" for t in FT))
(S / f"b_fit_L{int(L)}.json").write_text(json.dumps(results, indent=1, default=float))
