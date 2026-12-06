import numpy as np
from check_model import Cw, sbar, p_E1, p_exp
# 40-kb pair centred at g kb ahead of the fork -> window start x = g - 20 kb (clipped at 0)
def band(lo, hi, sig, p):
    gs = np.linspace(lo, hi, 33)
    return np.mean([Cw(max(g - 20, 0) * 1e3, sbar(sig), p) for g in gs])
for sig in (0.00206, 0.01):
    for name, p in (("E1", p_E1), ("exp", p_exp)):
        near, far = band(25, 105, sig, p), band(195, 305, sig, p)
        at0 = Cw(0, sbar(sig), p)
        print(f"sigma*={sig:.5f} {name:3s}: window starting at the fork {at0*100:+.2f} %, "
              f"near band 25-105 kb {near*100:+.2f} %, far 195-305 kb {far*100:+.3f} %, near-far {100*(near-far):+.2f} pp")
