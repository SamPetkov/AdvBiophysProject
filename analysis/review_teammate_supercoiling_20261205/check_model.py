"""Reproduce the teammates' supercoiling-compaction model (Biophysics.pdf, Eqs. 1-20) with their table values,
and test three things: (i) which kz/kg ratio rho gives their quoted ~2.1%; (ii) effect of the domain-remaining
distribution (their E1 vs the memoryless exponential); (iii) consistent baseline (model s(sigma0) instead of alpha=0.8)."""
import numpy as np
from scipy import integrate, optimize, special

S0, STG, EG, STI, EI = -0.025, 0.010, 0.025, -0.040, 0.012
B, C, ALPHA, L0, W = 10.5, 0.7, 0.8, 10_000.0, 40_000.0
B0 = 0.34

def gy(s): return 1 / (1 + np.exp(-(s - STG) / EG))
def ti(s): return 1 / (1 + np.exp((s - STI) / EI))
A_AMP = gy(S0) / ti(S0)
def A(s): return gy(s) - A_AMP * ti(s)

def sig_star_approx(rho): return STG + EG * np.log(rho / (1 - rho))           # their Eq. 4
def sig_star_exact(rho): return optimize.brentq(lambda s: A(s) - rho, -0.2, 0.5)  # rho = A(sigma), Topo I kept

def Kt(lp): return 2 * np.pi**2 * lp / B0                                      # K/kBT in bp
def sbar(sig, lp=50.0):
    x = C * abs(sig) / B * Kt(lp)
    return 0.5 * x * (np.sqrt(1 + 4 / x) - 1) if x > 0 else 0.0

def p_E1(L): return special.exp1(L / L0) / L0 if L > 0 else 0.0
def p_exp(L): return np.exp(-L / L0) / L0
# survival functions (probability that more than a bp remain), used for the tail integral of Eq. 20
p_E1.sf = lambda a: np.exp(-a / L0) - (a / L0) * special.exp1(a / L0) if a > 0 else 1.0
p_exp.sf = lambda a: np.exp(-a / L0)

def Cw(x, sb, p, base_unc=ALPHA, w=W):
    r = (1 - sb) / base_unc
    f_full = np.sqrt(r) - 1
    if hasattr(p, "sf"):
        tail = p.sf(w + x) * f_full
    else:
        tail = integrate.quad(lambda L: p(L + x), w, np.inf, limit=200)[0] * f_full
    part = integrate.quad(lambda L: (np.sqrt((r - 1) * L / w + 1) - 1) * p(L + x), 0, w, limit=200)[0]
    return tail + part


def main():
    print(f"a (Topo I amplitude from A(sigma0)=0) = {A_AMP:.4f}")
    print(f"K/kBT = {Kt(45):.0f} bp (lp 45 nm), {Kt(50):.0f} bp (lp 50 nm)")
    print(f"model plectoneme fraction at sigma0=-0.025: sbar = {sbar(S0):.3f} -> uncoiled {1-sbar(S0):.3f} (their alpha = {ALPHA})")
    print()
    print(" rho  sig*_Eq4  sig*_exact  sbar(Eq4)  C_in(alpha)  Cw0_E1   Cw0_exp  | consistent-baseline C_in")
    for rho in [0.30, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.80, 0.90]:
        s4, se = sig_star_approx(rho), sig_star_exact(rho)
        if s4 <= 0:
            print(f"{rho:4.2f} {s4:+8.4f}  {se:+8.4f}   sigma*<=0: Eq.4 premise (positive sigma, Topo I off) fails")
            continue
        sb = sbar(s4)
        cin = np.sqrt((1 - sb) / ALPHA) - 1
        cons = np.sqrt((1 - sb) / (1 - sbar(S0))) - 1
        print(f"{rho:4.2f} {s4:+8.4f}  {se:+8.4f}   {sb:8.3f}  {cin:+9.3f}  {Cw(0, sb, p_E1):+8.4f} {Cw(0, sb, p_exp):+8.4f}  | {cons:+.3f}")

    # which sigma* gives Cw(0) = -2.1% with E1 ?
    f = lambda s: Cw(0, sbar(s), p_E1) + 0.021
    s21 = optimize.brentq(f, 1e-6, 0.2)
    print(f"\nsigma* giving Cw(0) = -2.1% with their E1: {s21:.5f}  (sbar {sbar(s21):.4f}); same sigma* with exp: {Cw(0, sbar(s21), p_exp):+.4f}")
    # profile shape: Cw vs window-centre distance d = x + W/2
    print("\nprofile vs window start x (kb), sigma*=0.01:")
    for xk in [0, 5, 10, 20, 40, 60, 100]:
        sb = sbar(0.01)
        print(f"  x={xk:4d} kb  E1 {Cw(xk*1e3, sb, p_E1):+.4f}   exp {Cw(xk*1e3, sb, p_exp):+.4f}")
    # Monte Carlo check of the remaining-length distribution: Poisson barriers, fork at a fixed point / at a random time
    rng = np.random.default_rng(1)
    gaps = rng.exponential(L0, 2_000_000); edges = np.cumsum(gaps)
    pts = rng.uniform(0, edges[-1] * 0.99, 400_000)          # fork position = uniform along genome (constant speed, random time)
    nxt = edges[np.searchsorted(edges, pts)]
    rem = nxt - pts
    print(f"\nMC remaining length: mean {rem.mean():.0f} bp (exp predicts {L0:.0f}; E1 predicts {L0/2:.0f})")


if __name__ == "__main__":
    main()
