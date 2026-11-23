"""Profile over gain a (B) and Hi-C vs gDNA capture-ratio dip test (C)."""
import json, pathlib, sys
import numpy as np
from scipy.optimize import least_squares
from scipy.special import ndtr

S = pathlib.Path(sys.argv[1])
z = np.load(S / "binned.npz")
T = (0, 10, 30, 45, 60, 75)
g = {t: z[f"g{t}"] for t in T}
h = {t: z[f"h{t}"] for t in T}
N = 405; L = 4050.0
x = 10.0 * (np.arange(N) + 0.5)
right = x <= L / 2
d = np.where(right, x, L - x)
FT = (30, 45, 60)

def model(p, t, mask):
    m, sd, vR, vL, a = p
    v = np.where(right, vR, vL)
    y = 1.0 + a * ndtr((t - d / v - m) / sd)
    return y / y[mask].mean()

def renorm(data, mask):
    return {t: data[t] / np.nanmean(data[t][mask]) for t in data}

def fit(data, mask, fix_a=None, warm=None, times=FT):
    dat = renorm(data, mask)
    def res(q):
        p = list(q) + [fix_a] if fix_a is not None else q
        return np.concatenate([(dat[t] - model(p, t, mask))[mask] for t in times])
    starts = []
    for m0 in (-5.0, 5.0, 12.0, 20.0, 28.0):
        for sd0 in (3.0, 7.0, 12.0, 18.0):
            for v0 in (30.0, 42.0):
                starts.append([m0, sd0, v0, v0] + ([0.5] if fix_a is None else []) )
                if fix_a is None:
                    starts.append([m0, sd0, v0, v0, 1.0])
    if warm is not None:
        starts.insert(0, list(warm[:4]) + ([warm[4]] if fix_a is None else []))
    best = None
    for p0 in starts:
        k = len(p0)
        lb = [-40.0, 0.05, 5.0, 5.0, 0.02][:k]; ub = [60.0, 40.0, 120.0, 120.0, 5.0][:k]
        r = least_squares(res, p0, bounds=(lb, ub), x_scale="jac")
        if best is None or r.cost < best.cost:
            best = r
    p = list(best.x) + ([fix_a] if fix_a is not None else [])
    rms = float(np.sqrt(2 * best.cost / best.fun.size))
    oos = {t: float(np.sqrt(np.nanmean((renorm({t: data[t]}, mask)[t] - model(p, t, mask))[mask] ** 2)))
           for t in (10, 75) if t in data}
    return p, rms, best.fun.size, oos

hgood = h[0] > 0.2
clean = (g[0] > 0.5) & (g[0] < 1.6)
both = hgood & clean
hic_rel = {t: np.where(hgood, h[t] / np.where(hgood, h[0], 1), np.nan) for t in T if t}
g_dir = {t: g[t] for t in T if t}
g_rat = {t: g[t] / g[0] for t in T if t}

out = {}
# ---------------- B: profile over a ----------------
a_grid = np.round(np.arange(0.30, 1.31, 0.05), 2)
for name, data, mask in (("HiC_rel", hic_rel, hgood), ("gDNA_direct", g_dir, np.ones(N, bool)),
                         ("gDNA_ratio_clean", g_rat, clean), ("gDNA_ratio_HiCgood&clean", g_rat, both)):
    pfree, rmsfree, n, oos = fit(data, mask)
    prof = []
    warm = pfree
    for a in a_grid:
        p, rms, n, oos_a = fit(data, mask, fix_a=float(a), warm=warm)
        prof.append(dict(a=float(a), rms=rms, m=p[0], sd=p[1], vR=p[2], vL=p[3], rms10=oos_a.get(10), rms75=oos_a.get(75)))
    out[name] = dict(free=dict(p=pfree, rms=rmsfree, n=n, oos=oos), profile=prof)
    print(f"\n=== {name}: free fit a={pfree[4]:.3f} m={pfree[0]:.2f} sd={pfree[1]:.2f} vR={pfree[2]:.1f} vL={pfree[3]:.1f} "
          f"rms={rmsfree:.4f} n={n} oos10={oos.get(10):.4f} oos75={oos.get(75):.4f}")
    for q in prof:
        print(f"  a={q['a']:.2f} rms={q['rms']:.4f} (x{q['rms']/rmsfree:.4f}) m={q['m']:6.2f} sd={q['sd']:6.2f} "
              f"vR={q['vR']:5.1f} vL={q['vL']:5.1f} | oos rms10={q['rms10']:.4f} rms75={q['rms75']:.4f}", flush=True)

# ---------------- C: capture ratio A_t = h_t/g_t, D_t = A_t/A_0 ----------------
print("\n=== C: Hi-C/gDNA capture ratio (mask Hi-C good & 0.5<g0<1.6) ===")
zones = [(0, 5, "ori_0-50kb"), (5, 35, "ori_50-350"), (35, 70, "arm_350-700"), (70, 115, "mid_700-1150"),
         (115, 160, "dist_1150-1600"), (160, 203, "ter_1600-2025")]
def zmean(v, a, b):
    idx = np.unique(np.r_[np.arange(a, b), N - 1 - np.arange(a, b)])
    idx = idx[both[idx]]
    return float(np.nanmean(v[idx]))
A = {t: np.where(both, h[t] / g[t], np.nan) for t in T}
D = {t: A[t] / A[0] for t in T if t}
for t in T:
    a_n = A[t] / np.nanmean(A[t])
    print(f"A_{t:2d}=h_t/g_t (mean1): " + " ".join(f"{lbl}={zmean(a_n, a, b):.3f}" for a, b, lbl in zones)
          + f" | ori50-350/ter={zmean(a_n,5,35)/zmean(a_n,160,203):.3f}")
for t in D:
    dn = D[t] / np.nanmean(D[t])
    print(f"D_{t:2d}=A_t/A_0 (mean1): " + " ".join(f"{lbl}={zmean(dn, a, b):.3f}" for a, b, lbl in zones)
          + f" | ori50-350/ter={zmean(dn,5,35)/zmean(dn,160,203):.3f}")
# arm-symmetric 100-kb profile of D
def armprof(v, w=10):
    vals = []
    for k in range(0, 200, w):
        idx = np.r_[np.arange(k, k + w), N - 1 - np.arange(k, k + w)]
        idx = idx[both[idx]]
        vals.append(float(np.nanmean(v[idx])))
    return np.array(vals)
for t in D:
    print(f"D_{t} arm-avg 100-kb profile:", np.round(armprof(D[t] / np.nanmean(D[t])), 2).tolist())
# correlation of D_t between times
keys = list(D)
C = np.array([[np.corrcoef(np.log(D[i][both]), np.log(D[j][both]))[0, 1] for j in keys] for i in keys])
print("corr(log D_t, log D_t') times", keys, "\n", np.round(C, 3))
Cs = np.array([[np.corrcoef(armprof(D[i]), armprof(D[j]))[0, 1] for j in keys] for i in keys])
print("corr of arm-avg 100-kb D profiles\n", np.round(Cs, 3))

# Does a time-invariant D explain a_HiC vs a_gDNA?  D_hat from OUT-OF-FIT times (10, 75), arm-symmetric smooth
def smooth_arm(v, w=10):
    """arm-symmetric, 100-kb block average of v, mapped back to all bins (as function of d)."""
    prof = armprof(v, w)
    out = np.empty(N)
    for i in range(N):
        k = min(int(d[i] // (10 * w)), len(prof) - 1)
        out[i] = prof[k]
    return out
Dhat_out = smooth_arm(0.5 * (D[10] / np.nanmean(D[10]) + D[75] / np.nanmean(D[75])))
Dhat_75 = smooth_arm(D[75] / np.nanmean(D[75]))
Dhat_in = smooth_arm(np.mean([D[t] / np.nanmean(D[t]) for t in FT], axis=0))
res_c = {}
for tag, Dh in (("Dhat(10,75)", Dhat_out), ("Dhat(75 only)", Dhat_75), ("Dhat(30,45,60) in-sample", Dhat_in)):
    hic_corr = {t: hic_rel[t] / Dh for t in hic_rel}
    g_dist = {t: g_rat[t] * Dh for t in g_rat}
    p1, r1, n1, _ = fit(hic_corr, both)
    p2, r2, n2, _ = fit(g_dist, both)
    res_c[tag] = dict(hic_div_D=p1, hic_div_D_rms=r1, gdna_times_D=p2, gdna_times_D_rms=r2)
    print(f"{tag}: Hi-C rel / Dhat -> a={p1[4]:.3f} m={p1[0]:.2f} sd={p1[1]:.2f} v={p1[2]:.1f}/{p1[3]:.1f} rms={r1:.4f} | "
          f"gDNA ratio x Dhat -> a={p2[4]:.3f} m={p2[0]:.2f} sd={p2[1]:.2f} v={p2[2]:.1f}/{p2[3]:.1f} rms={r2:.4f}")
pH, rH, _, _ = fit(hic_rel, both)
pG, rG, _, _ = fit(g_rat, both)
print(f"reference on same mask ({int(both.sum())} bins): Hi-C rel a={pH[4]:.3f} m={pH[0]:.2f} sd={pH[1]:.2f} rms={rH:.4f}; "
      f"gDNA ratio a={pG[4]:.3f} m={pG[0]:.2f} sd={pG[1]:.2f} rms={rG:.4f}")
print("Dhat(10,75) arm profile (100 kb from ori):", np.round(armprof(Dhat_out), 3).tolist())
out["C"] = res_c
(S / "c_profile_dip.json").write_text(json.dumps(out, indent=1, default=float))
