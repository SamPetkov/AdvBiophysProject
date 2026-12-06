"""TM4b replicate independence (BRIEF.md section 10.1). The authors' code seeds thread i with time(0) + i, so two
replicates started d seconds apart share seed values between thread j + d of the earlier and thread j of the later run.
For each pair of replicates of the same target and time: start-time difference (start_epochs.txt) and the correlation
of the per-thread 40-kb band values (near, far, behind; both arms) at the same thread and at the thread shift d.
Our work, 6 Dec 2026.
"""
import itertools
import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
KEYS = [f"40|{b}|{a}" for a in ("right", "left") for b in ("near", "far", "behind")]
ep = dict(l.split() for l in (HERE / "start_epochs.txt").read_text().splitlines() if l and not l.startswith("#"))


def pt(n):
    d = json.loads((HERE / f"results/tm4b_readout/{n}.json").read_text())
    e = [v for v in d.values() if isinstance(v, dict) and "per_thread" in v][0]
    return np.array([[p[k] for k in KEYS] for p in e["per_thread"]])


groups = {}
for n in ep:
    if (HERE / f"results/tm4b_readout/{n}.json").exists():
        groups.setdefault(n.split("__")[0], []).append(n)
print("pair, start difference (s), r same thread, r at seed-matching thread shift (if < 30)")
for g, names in sorted(groups.items()):
    for x, y in itertools.combinations(sorted(names), 2):
        d = int(ep[y]) - int(ep[x])
        a, b = pt(x), pt(y)
        r0 = np.corrcoef(a.ravel(), b.ravel())[0, 1]
        s = ""
        if 0 < abs(d) < 30:
            aa, bb = (a[d:], b[:-d]) if d > 0 else (a[:d], b[-d:])
            s = f"{np.corrcoef(aa.ravel(), bb.ravel())[0, 1]:+.2f}"
        print(f"{x} {y} {d:+6d} {r0:+.2f} {s}")
