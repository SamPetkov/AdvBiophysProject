"""Task A: inspect gDNA RPKPM tracks (read as data only) and Hi-C column sums; check coordinates."""
import gzip, pathlib, sys
import numpy as np

ROOT = pathlib.Path(sys.argv[1])
GC = ROOT / "analysis/external_validation_20261121/geo_cache"
HIC = ROOT / ".cache/4D_MaxEnt_analysis/Input_sims/crescentus_Hi-c/Data_Le_2013"
TIMES = (0, 10, 30, 45, 60, 75)
N = 405

def load1kb(t):
    f = next(GC.glob(f"GSM11204*_gDNA_sequencing_NA1000_cellcycle_{t}min.RPKPM.txt.gz"))
    with gzip.open(f, "rt", encoding="utf-8") as fh:
        return np.array([float(x) for x in fh.read().split()])

g1 = {t: load1kb(t) for t in TIMES}
for t in TIMES:
    v = g1[t]
    print(f"t={t:2d} n={v.size} sum={v.sum():.1f} mean={v.mean():.2f} min={v.min():.1f} max={v.max():.1f} "
          f"n_zero={int((v==0).sum())} last={v[-1]:.1f} last/median={v[-1]/np.median(v):.3f}")
# 1e6/4043 if RPKM over 1-kb bins:
print("1e6/4042.929 =", 1e6/4042.929, " (expected mean if RPKM with all reads mapped to 1-kb bins)")

def bin10(v):
    b = np.array([v[10*i:min(10*(i+1), v.size)].mean() for i in range(N)])
    return b / b.mean()
g = {t: bin10(g1[t]) for t in TIMES}

def hic_cs(t):
    m = np.loadtxt(next(HIC.glob(f"*_{t}min_overlap_before_normalization.txt")))
    c = m.sum(1)
    return c * N / c.sum(), m.shape
h = {}
for t in TIMES:
    h[t], shp = hic_cs(t)
print("Hi-C shape", shp)

# spikes in 0 min and other times (relative to own mean, and relative to running median)
from scipy.ndimage import median_filter
for t in TIMES:
    sp = np.where(g[t] > 1.6)[0]
    lo = np.where(g[t] < 0.5)[0]
    sm = median_filter(g[t], size=21, mode="wrap")
    resid = g[t] / sm
    sp2 = np.where(resid > 1.4)[0]
    print(f"t={t}: bins>1.6x mean: {sp.tolist()}  bins<0.5: {lo.tolist()}  range [{g[t].min():.3f},{g[t].max():.3f}]  "
          f"bins >1.4x running-median(21): {sp2.tolist()}")
print("0m spike values:", {int(i): round(float(g[0][i]), 2) for i in np.where(g[0] > 1.6)[0]})
for i in (18, 43, 47, 48, 77, 118, 208, 305):
    vals = g1[0][10*i:10*i+10] / np.median(g1[0])
    vals30 = g1[30][10*i:10*i+10] / np.median(g1[30])
    print(f"bin {i}: 0m 1-kb/median = {np.round(vals,2).tolist()}  | 30m 1-kb/median = {np.round(vals30,2).tolist()}")
print("same bins at other times (10-kb, rel to running median):")
for t in TIMES:
    sm = median_filter(g[t], size=21, mode="wrap")
    print(t, [round(float(g[t][i]/sm[i]), 2) for i in (18, 43, 47, 48, 77, 118, 208, 305)])

# coordinate convention: smooth profiles, locate max/min
def smooth(x, w=15):
    k = np.ones(w)/w
    xp = np.r_[x[-w:], x, x[:w]]
    return np.convolve(xp, k, mode="same")[w:-w]
for t in TIMES:
    sg = smooth(g[t]); sh = smooth(h[t])
    sgr = smooth(g[t]/g[0]); shr = smooth(h[t]/np.where(h[0] > 0.2, h[0], np.nan)) if t else None
    print(f"t={t}: gDNA direct argmax={int(np.argmax(sg))} argmin={int(np.argmin(sg))} max/min={sg.max()/sg.min():.3f}"
          + (f" | g/g0 argmax={int(np.nanargmax(sgr))} argmin={int(np.nanargmin(sgr))}" if t else "")
          + f" | HiC colsum argmax={int(np.argmax(sh))} argmin={int(np.argmin(sh))}")

# full circular cross-correlation of g_t/g_0 vs Hi-C rel, incl. reflection
good = (h[0] > 0.2)
for t in (30, 45, 60):
    hr = np.where(good, h[t]/np.where(good, h[0], 1), np.nan)
    gr = g[t]/g[0]
    best = []
    for refl in (False, True):
        x = gr[::-1] if refl else gr
        for s in range(N):
            xs = np.roll(x, s)
            ok = np.isfinite(hr)
            best.append((np.corrcoef(xs[ok], hr[ok])[0, 1], s, refl))
    best.sort(reverse=True)
    print(f"t={t}: top shifts (corr, shift, reflected): {[(round(c,4), s, r) for c, s, r in best[:3]]}")
    # also direct gDNA vs Hi-C direct colsum
    best = []
    for s in range(N):
        best.append((np.corrcoef(np.roll(g[t], s), h[t])[0, 1], s))
    best.sort(reverse=True)
    print(f"   direct g_t vs HiC_t colsum: top {[(round(c,4), s) for c, s in best[:2]]}")

# gDNA 0m large-scale shape: ori/ter and zone means
def zone(x, a, b):
    idx = np.r_[np.arange(a, b), np.arange(N-b, N-a)]
    return float(np.nanmean(x[idx]))
for t in TIMES:
    print(f"t={t}: direct gDNA zone means ori5-35={zone(g[t],5,35):.3f} 35-70={zone(g[t],35,70):.3f} "
          f"70-115={zone(g[t],70,115):.3f} 115-160={zone(g[t],115,160):.3f} ter175-230={np.mean(g[t][175:230]):.3f}; "
          f"HiC colsum ori={zone(h[t],5,35):.3f} ter={np.mean(h[t][175:230]):.3f}")
np.savez(pathlib.Path(sys.argv[2]) / "binned.npz", **{f"g{t}": g[t] for t in TIMES}, **{f"h{t}": h[t] for t in TIMES})
