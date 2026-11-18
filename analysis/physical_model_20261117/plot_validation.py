"""Figure for the V2 stop note: surrogate vs authors' band values, and the surrogate's contact gain.
Output: results/validation_V2.png
"""
from __future__ import annotations

import json
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gnet as G  # noqa: E402

v = json.loads((HERE / "results/validation.json").read_text())
fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
cols = {10: "#0072B2", 30: "#E69F00", 45: "#009E73", 60: "#CC79A7", 75: "#D55E00"}
for k, tag in enumerate(("V2_coh", "V2_topo")):
    rows = v[tag]["absolute"]["rows"]
    for t in cols:
        r = [x for x in rows if x["t"] == t]
        ax[k].scatter([x["harju_pp"] for x in r], [x["surrogate_pp"] for x in r], s=14, color=cols[t], label=f"{t} min")
    lim = [-80, 90]
    ax[k].plot(lim, lim, "k-", lw=0.8)
    ax[k].fill_between(lim, [lim[0] - 2, lim[1] - 2], [lim[0] + 2, lim[1] + 2], color="0.85")
    s = v[tag]["absolute"]["summary"]
    ax[k].set_title(f"{'cohesion rule' if tag == 'V2_coh' else 'topology only'}: RMS diff {s['rms_diff_pp']:.1f} pp,\n"
                    f"sign agreement {100 * s['frac_sign_agree']:.0f} %, within 2 pp {100 * s['frac_within_2pp']:.0f} %",
                    fontsize=9)
    ax[k].set_xlabel("authors' 4D-MaxEnt band E (pp)")
    ax[k].set_ylabel("Gaussian surrogate band E (pp)")
    ax[k].set_xlim(-30, 40)
    ax[k].set_ylim(-80, 90)
ax[0].legend(fontsize=8, frameon=False)
rc = v["rc"]
s = np.arange(1, 9)
R2 = s * (G.N - s) / G.N
p = G.pc(R2, rc)
gain = -2 * R2 * G.dpc_dR2(R2, rc) / p
ax[2].plot(s * 10, gain, "o-", color="k", label=r"$-d\log p/d\log R$ (surrogate)")
ax[2].plot(s * 10, p, "s--", color="0.5", label="contact probability p")
ps = np.array(v["rc_info"]["mean_Ps"])
ax[2].plot(s * 10, ps / ps[0], "^:", color="#0072B2", label="data P(s) / P(10 kb), t = 0")
ax[2].set_xlabel("pair separation (kb)")
ax[2].set_title(f"r_c = {rc:.2f} bins: contacts saturate at 10-20 kb,\nso small contact changes need large distance changes", fontsize=9)
ax[2].legend(fontsize=8, frameon=False)
fig.tight_layout()
fig.savefig(HERE / "results/validation_V2.png", dpi=150)
print("saved")
