"""Locate oriC independently as the reflection-symmetry axis of the replication profile (gDNA 1-kb and Hi-C 10-kb)."""
import gzip, pathlib, sys
import numpy as np
ROOT = pathlib.Path(sys.argv[1]); S = pathlib.Path(sys.argv[2])
GC = ROOT / "analysis/external_validation_20261121/geo_cache"
def load1kb(t):
    f = next(GC.glob(f"GSM11204*_cellcycle_{t}min.RPKPM.txt.gz"))
    with gzip.open(f, "rt", encoding="utf-8") as fh:
        return np.array([float(x) for x in fh.read().split()])
g0 = load1kb(0)
z = np.load(S / "binned.npz")
def axis(p, n, halfw):
    """circular symmetry centre c (in units of bins, half-bin steps) maximising corr(p[c+k], p[c-k]), k<=halfw"""
    best = None
    for c2 in range(2 * n):                  # c = c2/2
        k = np.arange(1, halfw)
        a = p[((c2 + 2 * k) // 2) % n] if c2 % 2 == 0 else p[((c2 - 1) // 2 + k) % n]
        b = p[((c2 - 2 * k) // 2) % n] if c2 % 2 == 0 else p[((c2 + 1) // 2 - k) % n]
        ok = np.isfinite(a) & np.isfinite(b)
        r = np.corrcoef(a[ok], b[ok])[0, 1]
        if best is None or r > best[0]:
            best = (r, c2 / 2)
    return best
for t in (10, 30, 45, 60):
    g = load1kb(t)
    pr = g / np.where(g0 > 0, g0, np.nan)
    pr = np.where((g0 > 0.5 * np.median(g0)) & (g0 < 1.6 * np.median(g0)), pr, np.nan)
    # smooth 1-kb ratio with 21-kb window ignoring NaN
    k = 21; num = np.convolve(np.nan_to_num(np.r_[pr[-k:], pr, pr[:k]]), np.ones(k), "same")[k:-k]
    den = np.convolve(np.isfinite(np.r_[pr[-k:], pr, pr[:k]]).astype(float), np.ones(k), "same")[k:-k]
    ps = num / np.maximum(den, 1)
    r1, c1 = axis(ps, ps.size, 1500)
    c1kb = c1 + 0.5  # centre in kb coordinate (bin i spans i..i+1 kb)
    h = z[f"h{t}"] / np.where(z["h0"] > 0.2, z["h0"], np.nan)
    r2, c2 = axis(h, 405, 150)
    print(f"t={t}: gDNA g/g0 symmetry axis at {c1kb % 4042.93:.1f} kb (corr {r1:.3f}); ter-side axis = +{(c1kb + 4042.93/2) % 4042.93:.0f} kb | "
          f"Hi-C h/h0 axis at bin {c2:.1f} -> {(10*(c2+0.5)) % 4050:.0f} kb (corr {r2:.3f})")
