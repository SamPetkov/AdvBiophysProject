"""Task D: implied fork distance from ori among replicating (initiated) cells under the async model.
Initiation time T ~ N(m, sd^2); fork distance X = v (t - T), capped at ter (L_arm = 2025 kb, model convention).
Reports: P(initiated), E[min(X, Larm) | T < t], E[X | 0 < X < Larm] (active forks only), median of active forks.
"""
import numpy as np
from scipy.special import ndtr
from scipy.stats import norm

Larm = 2025.0
sets = {
    "gDNA direct (Gemini)":        (20.75, 11.04, 43.90, 42.33, 0.961),
    "gDNA clean ratio (Gemini)":   (19.92, 10.35, 42.22, 42.30, 0.917),
    "Hi-C async (ours)":           (12.22, 6.44, 35.31, 35.12, 0.438),
}
import sys
extra = sys.argv[1:]  # optional "name,m,sd,vR,vL,a"
for e in extra:
    nm, *vals = e.split(",")
    sets[nm] = tuple(float(v) for v in vals)
harju = {30: 730.0, 45: 1140.0}
for name, (m, sd, vR, vL, a) in sets.items():
    v = 0.5 * (vR + vL)
    print(f"== {name}: m={m}, sd={sd}, v={v:.1f}, a={a}")
    for t in (10, 30, 45, 60, 75):
        tau = np.linspace(m - 8 * sd, t, 200001)       # initiation times before t
        w = norm.pdf(tau, m, sd)
        X = v * (t - tau)
        pin = ndtr((t - m) / sd)
        Xc = np.minimum(X, Larm)
        e_all = np.trapezoid(Xc * w, tau) / np.trapezoid(w, tau)
        act = X < Larm
        e_act = np.trapezoid((X * w)[act], tau[act]) / np.trapezoid(w[act], tau[act])
        cdf = np.cumsum(w[act][::-1]); cdf /= cdf[-1]
        med_act = X[act][::-1][np.searchsorted(cdf, 0.5)]
        p_act = ndtr((t - m) / sd) - ndtr((t - Larm / v - m) / sd)
        sd_act = np.sqrt(np.trapezoid(((X - e_act) ** 2 * w)[act], tau[act]) / np.trapezoid(w[act], tau[act]))
        hj = f" | Harju {harju[t]:.0f} kb" if t in harju else ""
        print(f"  t={t:2d}: P(init)={pin:.3f} P(active forks)={p_act:.3f} | E[fork|init, capped]={e_all:6.0f} kb "
              f"E[fork|active]={e_act:6.0f} kb (sd {sd_act:4.0f}) median(active)={med_act:6.0f} kb{hj}")
