"""Build a synthetic Hi-C target from a C2 forward run (runs on Procida, Python 3.7).

Average the per-round contact maps (the code's normalised final_contacts: Eq. S1 copy-summed, |i-j| <= 1 and
corner pairs zeroed) over rounds FIRST..LAST, zero the same entries, rescale to a total of N over the fitted
pairs (the authors' normalize()), and write it in the model's coordinates (ori at bin 305, like the authors'
processed inputs).
usage: python3 c2_build_target.py FORWARD_RUN_DIR OUT_FILE [FIRST=30] [LAST=59]
"""
import pathlib
import sys

import numpy as np

N = 405
run = pathlib.Path(sys.argv[1])
out = pathlib.Path(sys.argv[2])
first = int(sys.argv[3]) if len(sys.argv) > 3 else 30
last = int(sys.argv[4]) if len(sys.argv) > 4 else 59
res = sorted(run.glob("2026-*"))[-1]
acc = np.zeros((N, N))
n = 0
for s in range(first, last + 1):
    f = res / "Contacts" / f"contacts_{s}.txt"
    if f.exists():
        acc += np.loadtxt(f)
        n += 1
if n < (last - first + 1) // 2:
    raise SystemExit(f"too few rounds found ({n})")
i, j = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
mask = np.abs(i - j) > 1
mask[0, N - 1] = mask[N - 1, 0] = False
m = np.where(mask, acc / n, 0.0)
m = 0.5 * (m + m.T)
m *= N / m.sum()
out.parent.mkdir(parents=True, exist_ok=True)
np.savetxt(out, m, fmt="%.8g")
print(f"target from {n} rounds of {res} -> {out}; sum {m.sum():.3f}")
