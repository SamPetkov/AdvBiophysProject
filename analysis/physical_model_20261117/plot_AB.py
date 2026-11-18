"""Figure for options A and B. Output: results/options_AB.png"""
from __future__ import annotations

import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
R = HERE / "results"
d = json.loads((R / "contact_T1.json").read_text())
vb = json.loads((R / "validation_B.json").read_text())
cols = {10: "#0072B2", 30: "#E69F00", 45: "#009E73", 60: "#CC79A7", 75: "#D55E00"}
mk = {"near-far": "o", "behind-far": "s", "behind_near-far": "^"}
fig, ax = plt.subplots(1, 3, figsize=(14, 4.4))

S, Rl, B = d["sharp_L"], d["real_L"], d["variants"]["baseline"]["L"]
for t in (10, 30, 45, 60):
    for q, m in mk.items():
        for arm in ("right", "left"):
            k = f"{t}|40|{q}|{arm}"
            ax[0].scatter(Rl[k] - S[k], B[k] - S[k], color=cols[t], marker=m, s=22)
lim = [-1.4, 0.7]
ax[0].plot(lim, lim, "k-", lw=0.8)
ax[0].axhline(0, color="0.8", lw=0.6); ax[0].axvline(0, color="0.8", lw=0.6)
ax[0].set_xlabel("real maps: anomaly vs no-mechanics one-fork model\n(log contacts, 40 kb, contrast vs far band)")
ax[0].set_ylabel("synthetic maps, fork spread only (no mechanics)")
ax[0].set_title("A. Contact space: fork spread alone vs real data", fontsize=9)
for t, c in cols.items():
    if t != 75:
        ax[0].scatter([], [], color=c, label=f"{t} min")
for q, m in mk.items():
    ax[0].scatter([], [], color="k", marker=m, label=q)
ax[0].legend(fontsize=7, frameon=False, ncol=2)

names = ["baseline", "gain_a=1", "sd=3", "sd=9", "tau_coh_x0.5", "tau_coh_x2", "no_cohesion"]
w = 0.26
for j, q in enumerate(mk):
    fr = []
    for nm in names:
        V = d["variants"][nm]["L"]
        ks = [f"{t}|40|{q}|{a}" for t in (30, 45, 60) for a in ("right", "left")]
        fr.append(sum(V[k] - S[k] for k in ks) / sum(Rl[k] - S[k] for k in ks))
    ax[1].bar(np.arange(len(names)) + (j - 1) * w, fr, w, label=q)
ax[1].axhline(1, color="k", lw=0.8)
ax[1].set_xticks(np.arange(len(names)), names, rotation=35, ha="right", fontsize=8)
ax[1].set_ylabel("fraction of real anomaly reproduced (30-60 min, both arms)")
ax[1].set_title("A. Fraction produced with no mechanics, by variant", fontsize=9)
ax[1].legend(fontsize=7, frameon=False)

for x in vb["V2B_topo"]["cmp_contrast"]:
    ax[2].scatter(x["harju_pp"], x["surrogate_pp"], color=cols[x["t"]], s=16)
lim = [-12, 40]
ax[2].plot(lim, lim, "k-", lw=0.8)
ax[2].fill_between(lim, [lim[0] - 2, lim[1] - 2], [lim[0] + 2, lim[1] + 2], color="0.85")
s = vb["V2B_topo"]["heldout"]["contrast"]
ax[2].set_title(f"B. Stand-in with the authors' contact response (topology only)\n"
                f"held-out contrasts: RMS {s['rms_diff_pp']:.1f} pp -> fails; 10 min far off", fontsize=9)
ax[2].set_xlabel("authors' 4D-MaxEnt contrast E (pp)")
ax[2].set_ylabel("recalibrated stand-in contrast E (pp)")
fig.tight_layout()
fig.savefig(R / "options_AB.png", dpi=150)
print("saved")
