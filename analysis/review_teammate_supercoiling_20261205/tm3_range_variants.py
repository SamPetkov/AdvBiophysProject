"""TM3 (BRIEF.md section 8.4): which supercoiling variants reach ~100 kb ahead of the fork?
(i)  mean domain size L0 scanned (exponential domains, corrected sampling): range = L0 exactly.
(ii) broad domain sizes at fixed mean 10 kb (log-normal, shape s): the length remaining ahead of the fork has
     density S(x)/mean (renewal theory), so a heavy tail gives a long range.
(iii) supercoils diffusing through barriers with a first-order gyrase sink: steady profile exp(-d/ell),
     ell = sqrt(D / k). D = 60 kb^2/min is the value used in our Round-3 review (docs/CARBON_REVIEW_ROUND3_20261119.md).
For each: 40-kb relative change for the window at the fork, mean over pair centres 10-100 kb ahead (Fig. 4D
window), and the sigma* needed to make that mean equal -5.4 % (Fig. 4D) with alpha = 0.8 as in Biophysics.pdf.
Uses check_model.Cw (their Eq. 20 with a general remaining-length density). Our work, 6 Dec 2026.
"""
import json, pathlib, sys
import numpy as np
from scipy import optimize, stats, integrate
import check_model as M
sys.stdout.reconfigure(encoding="utf-8")
HERE = pathlib.Path(__file__).resolve().parent
SIG, TARGET = 0.00206, -0.054
DS = np.linspace(10, 100, 19)

def make_exp(L0):
    p = lambda L: np.exp(-L / L0) / L0
    p.sf = lambda a: np.exp(-a / L0)
    return p

def make_lognorm(mean, s):
    mu = np.log(mean) - s * s / 2
    d = stats.lognorm(s, scale=np.exp(mu))
    p = lambda L: d.sf(L) / mean                       # remaining-length density
    def sf(a):                                         # P(remaining > a) = E[(L-a)+]/mean
        if a <= 0: return 1.0
        z = (np.log(a) - mu) / s
        return (mean * stats.norm.sf(z - s) - a * stats.norm.sf(z)) / mean
    p.sf = sf
    p.mean_rem = np.exp(2 * mu + 2 * s * s) / (2 * mean)
    return p

def fig4d(sig, p):
    return float(np.mean([M.Cw(max(d - 20, 0) * 1e3, M.sbar(sig), p) for d in DS]))

def sig_needed(p):
    f = lambda s: fig4d(s, p) - TARGET
    try: return float(optimize.brentq(f, 1e-5, 0.3))
    except ValueError: return None     # not reachable even at sigma* = 0.3

out = {}
print("variant                         mean remaining kb | window at fork | Fig.4D window (10-100 kb) | sigma* for -5.4 %")
for L0 in (10, 25, 50, 100, 200):
    p = make_exp(L0 * 1e3); s = sig_needed(p)
    r = dict(mean_rem_kb=L0, at_fork=float(M.Cw(0, M.sbar(SIG), p)), fig4d=fig4d(SIG, p), sigma_needed=s)
    out[f"exp_L0_{L0}"] = r
    print(f"exponential, L0 = {L0:3d} kb        {L0:8.0f}          | {100*r['at_fork']:+6.2f} %      | {100*r['fig4d']:+6.2f} %                  | {s}")
for s_ln in (0.5, 1.0, 1.5, 2.0, 2.5):
    p = make_lognorm(1e4, s_ln); s = sig_needed(p)
    r = dict(mean_rem_kb=p.mean_rem / 1e3, at_fork=float(M.Cw(0, M.sbar(SIG), p)), fig4d=fig4d(SIG, p), sigma_needed=s)
    out[f"lognorm_mean10_s{s_ln}"] = r
    print(f"log-normal mean 10 kb, s = {s_ln:3.1f}  {r['mean_rem_kb']:8.1f}          | {100*r['at_fork']:+6.2f} %      | {100*r['fig4d']:+6.2f} %                  | {s}")
D = 60.0
print("\n(iii) diffusion + gyrase sink: ell = sqrt(D/k), D = 60 kb^2/min")
for ell in (2, 10, 30, 100):
    k = D / ell ** 2
    print(f"  ell = {ell:3d} kb needs k = {k:.4g} /min  (supercoil lifetime {1/k:.3g} min)")
    out[f"diffusion_ell_{ell}"] = dict(k_per_min=k, lifetime_min=1 / k)
(HERE / "results/tm3_range_variants.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
