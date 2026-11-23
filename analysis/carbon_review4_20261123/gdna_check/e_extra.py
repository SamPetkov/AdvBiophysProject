"""Extra checks: fit-window sensitivity, alternative reference time (removes t=0 anomaly), L variant,
per-time erf, model-light ori/ter bounds, 10-min prediction."""
import pathlib, sys
import numpy as np
from scipy.optimize import least_squares
from scipy.special import ndtr

S = pathlib.Path(sys.argv[1])
z = np.load(S / "binned.npz")
T = (0, 10, 30, 45, 60, 75)
g = {t: z[f"g{t}"] for t in T}
h = {t: z[f"h{t}"] for t in T}
N = 405

def geom(L):
    x = 10.0 * (np.arange(N) + 0.5)
    right = x <= L / 2
    return np.where(right, x, L - x), right

d, right = geom(4050.0)

def y_of(p, t, dd=None, rr=None):
    dd = d if dd is None else dd; rr = right if rr is None else rr
    m, sd, vR, vL, a = p
    v = np.where(rr, vR, vL)
    return 1.0 + a * ndtr((t - dd / v - m) / sd)

def fit(data, mask, times, ref=None, geo=None):
    """data[t] ~ y(t)/y(ref) renormalised to mean 1 over mask (ref=None: y(t) itself)."""
    dd, rr = geo if geo is not None else (d, right)
    dat = {t: data[t] / np.nanmean(data[t][mask]) for t in times}
    def mdl(p, t):
        y = y_of(p, t, dd, rr)
        if ref is not None:
            y = y / y_of(p, ref, dd, rr)
        return y / y[mask].mean()
    def res(p):
        return np.concatenate([(dat[t] - mdl(p, t))[mask] for t in times])
    best = None
    for m0 in (-5.0, 5.0, 12.0, 20.0, 28.0):
        for sd0 in (3.0, 7.0, 12.0):
            for v0 in (30.0, 42.0):
                for a0 in (0.4, 1.0):
                    r = least_squares(res, [m0, sd0, v0, v0, a0], bounds=([-40, 0.05, 5, 5, 0.02], [60, 40, 120, 120, 5]),
                                      x_scale="jac")
                    if best is None or r.cost < best.cost:
                        best = r
    J = best.jac; n = best.fun.size
    se = np.sqrt(np.diag(np.linalg.pinv(J.T @ J) * 2 * best.cost / (n - 5)))
    return best.x, se, float(np.sqrt(2 * best.cost / n)), mdl

def show(tag, p, se, rms):
    print(f"{tag}: a={p[4]:.3f}±{se[4]:.3f} m={p[0]:.2f}±{se[0]:.2f} sd={p[1]:.2f}±{se[1]:.2f} vR={p[2]:.1f} vL={p[3]:.1f} rms={rms:.4f}", flush=True)

hgood = h[0] > 0.2
clean = (g[0] > 0.5) & (g[0] < 1.6)
both = hgood & clean
allm = np.ones(N, bool)
hic_rel = {t: np.where(hgood, h[t] / np.where(hgood, h[0], 1), np.nan) for t in T if t}
g_dir = {t: g[t] for t in T}
g_rat = {t: g[t] / g[0] for t in T if t}

print("=== 1. fit-window sensitivity (renormalised convention) ===")
for times in ((30, 45, 60), (10, 30, 45, 60, 75), (30, 45, 60, 75), (10, 30, 45, 60), (30, 45)):
    p, se, rms, _ = fit(g_dir, allm, times); show(f"gDNA direct   {times}", p, se, rms)
    p, se, rms, _ = fit(g_rat, both, times); show(f"gDNA g/g0 cln {times}", p, se, rms)
    p, se, rms, _ = fit(hic_rel, both, times); show(f"Hi-C h/h0     {times}", p, se, rms)

print("=== 2. reference time != 0 (removes any t=0-specific anomaly); model y(t)/y(ref) ===")
for ref in (10, 75):
    hr = {t: np.where(both, h[t] / h[ref], np.nan) for t in (30, 45, 60)}
    gr = {t: g[t] / g[ref] for t in (30, 45, 60)}
    p, se, rms, _ = fit(hr, both, (30, 45, 60), ref=ref); show(f"Hi-C h_t/h_{ref}  (30,45,60)", p, se, rms)
    p, se, rms, _ = fit(gr, both, (30, 45, 60), ref=ref); show(f"gDNA g_t/g_{ref}  (30,45,60)", p, se, rms)

print("=== 3. genome length 4042.93 kb for arm split ===")
geo = geom(4042.93)
p, se, rms, _ = fit(g_dir, allm, (30, 45, 60), geo=geo); show("gDNA direct L=4042.93", p, se, rms)
p, se, rms, _ = fit(hic_rel, hgood, (30, 45, 60), geo=geo); show("Hi-C h/h0  L=4042.93", p, se, rms)

print("=== 4. per-time erf (indep. mean fork per arm, common spread), direct gDNA & Hi-C rel ===")
def pte(data, mask, t):
    def mr(q):
        muR, muL, s, a = q
        y = 1.0 + a * ndtr((np.where(right, muR, muL) - d) / s)
        return y / y[mask].mean()
    dat = data[t] / np.nanmean(data[t][mask])
    best = None
    for s0 in (30.0, 100.0, 300.0):
        for mu0 in (200.0, 700.0, 1200.0):
            for a0 in (0.5, 1.0):
                r = least_squares(lambda q: (dat - mr(q))[mask], [mu0, mu0, s0, a0],
                                  bounds=([0, 0, 5.0, 0.02], [2025, 2025, 2000.0, 3.0]), x_scale="jac")
                if best is None or r.cost < best.cost:
                    best = r
    J = best.jac
    se = np.sqrt(np.diag(np.linalg.pinv(J.T @ J) * 2 * best.cost / (best.fun.size - 4)))
    return best.x, se
for t in (10, 30, 45, 60, 75):
    q, se = pte(g_dir, allm, t)
    q2, se2 = pte(hic_rel, hgood, t)
    print(f"t={t}: gDNA direct muR={q[0]:.0f} muL={q[1]:.0f} s={q[2]:.0f} a={q[3]:.3f}±{se[3]:.3f} | "
          f"Hi-C rel muR={q2[0]:.0f} muL={q2[1]:.0f} s={q2[2]:.0f} a={q2[3]:.3f}±{se2[3]:.3f}")

print("=== 5. model-light ori/ter (direct gDNA; ori = within 50 kb of oriC, ter = 1950-2100 kb) ===")
ori = (d < 50); ter = (np.abs(10.0 * (np.arange(N) + 0.5) - 2025) < 75)
for t in T:
    oo = g[t][ori].mean(); tt = g[t][ter].mean()
    hh = h[t][ori & hgood].mean() / h[t][ter & hgood].mean() / (h[0][ori & hgood].mean() / h[0][ter & hgood].mean())
    print(f"t={t}: gDNA ori={oo:.3f} ter={tt:.3f} ori/ter={oo/tt:.3f} (=> f_ori - f_ter*ori/ter >= {oo/tt-1:.3f} if gain 1) "
          f"| g/g0 ori/ter={(g[t]/g[0])[ori].mean()/(g[t]/g[0])[ter].mean():.3f} | Hi-C (h_t/h_0) ori/ter={hh:.3f}")

print("=== 6. 10-min prediction of the 30/45/60 gDNA fit vs data (direct) ===")
p, se, rms, mdl = fit(g_dir, allm, (30, 45, 60))
m10 = mdl(p, 10)
for lo, hi in ((0, 50), (50, 150), (150, 300), (300, 500), (500, 2100)):
    k = (d >= lo) & (d < hi)
    print(f"  d {lo}-{hi} kb: data {g[10][k].mean():.3f}  model {m10[k].mean():.3f}")
