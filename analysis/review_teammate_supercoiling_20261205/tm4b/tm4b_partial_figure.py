"""TM4b figure and per-thread check (BRIEF.md section 10.1). Reads results/tm4b_compare.json, ../tm4/results/tm4_compare.json and
results/tm4b_readout/infS_NOMECH_*.json; writes results/tm4b_partial_figure.png / .pdf and prints the correlation of the
NOMECH behind-band level with each thread's fork position. Our work, 6 Dec 2026.
"""
import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
for t in (30, 45):
    xs, ys = [], []
    for s in (1, 2, 3):
        d = json.loads((HERE / f"results/tm4b_readout/infS_NOMECH_{t}__s{s}.json").read_text())
        e = [v for v in d.values() if isinstance(v, dict) and "per_thread" in v][0]
        for p in e["per_thread"]:
            xs.append(p["fork_kb"])
            ys.append(0.5 * (p["40|behind|right"] + p["40|behind|left"]))
    print(t, "min: r(behind level, thread fork position) =", round(float(np.corrcoef(xs, ys)[0, 1]), 3), "n =", len(xs))
c = json.loads((HERE / "results/tm4b_compare.json").read_text(encoding="utf-8"))
c4 = json.loads((HERE.parent / "tm4/results/tm4_compare.json").read_text(encoding="utf-8"))
MUT, BLUE, RED = "#6b7280", "#2f6fb0", "#b0452f"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ks = ["30|near|right", "30|near|left", "45|near|right", "45|near|left"]
single = [c4["contrasts"]["infB_spread"][k] for k in ks]
aware = [c["contrasts"]["NOMECH"][k]["mean"] for k in ks]
se = [c["contrasts"]["NOMECH"][k]["se"] for k in ks]
x = np.arange(4)
ax[0].bar(x - 0.2, single, 0.38, color=RED, label="analysed as one fork (1 run)")
ax[0].bar(x + 0.2, aware, 0.38, yerr=se, color=BLUE, capsize=3, label="fork spread given (3 runs, ±SE)")
ax[0].axhline(0, color=MUT, lw=0.8)
ax[0].axhline(-5.4, color=MUT, lw=0.8, ls="--")
ax[0].text(3.45, -5.25, "paper, −5.4 %", ha="right", fontsize=8, color=MUT)
ax[0].set_xticks(x)
ax[0].set_xticklabels(["30 min R", "30 min L", "45 min R", "45 min L"])
ax[0].set_ylabel("near band − far band ahead of fork (pp)")
ax[0].set_title("a  Synthetic maps with NO mechanics", loc="left", fontsize=10.5)
ax[0].legend(frameon=False, fontsize=8.5, loc="lower left")
e = c["effect_arm_avg"]["N1"]
kk = ["30|near", "45|near", "30|behind", "45|behind"]
ax[1].bar(x - 0.2, [e[k]["truth"] for k in kk], 0.38, color="#c9ccd1", label="put in (authors' springs)")
ax[1].bar(x + 0.2, [e[k]["mean"] for k in kk], 0.38, yerr=[e[k]["se"] for k in kk], color=BLUE, capsize=3, label="recovered (3 runs, ±SE)")
ax[1].axhline(0, color=MUT, lw=0.8)
ax[1].set_xticks(x)
ax[1].set_xticklabels(["ahead 30", "ahead 45", "behind 30", "behind 45"])
ax[1].set_ylabel("springs − no mechanics (pp)")
ax[1].set_title("b  Positive control, fork spread given to the inference", loc="left", fontsize=10.5)
ax[1].legend(frameon=False, fontsize=8.5)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"results/tm4b_partial_figure.{ext}", dpi=200)
