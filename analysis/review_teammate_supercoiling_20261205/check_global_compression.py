"""Check of the teammates' claim (message of 5 Dec 2026): the part of the ~5 % ahead-of-fork compression (Fig. 4D)
that their supercoiling model does not explain is "of the order of the global compression present everywhere from
the onset of replication (Fig. 4A)".

Data: the authors' deposited inferred-model means as exported in
Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv (relative_extension = 40-kb distance at time t over the
same locus at t = 0, minus 1; 10-kb bins, 405 bins, copies 1 and 2). Fork bins from
analysis/reproduction_bridge_tests/inputs/fork_positions.csv (right fork moves to higher bins, left to lower).

For each time, the 40-kb relative extension is averaged over:
  ahead_0_100  : fork bin to 100 kb ahead of each fork, fork bin included (the Fig. 4D quantity; reproduces the export)
  far_ahead    : unreplicated bins more than FAR_KB ahead of both forks (the "global" level in unreplicated DNA)
  far_behind   : replicated bins more than FAR_KB behind both forks
  all_bins     : every bin, both copies
If the claim holds, far_ahead should be about -3 % (5.4 % - 2.1 %).
Our work, 6 Dec 2026.
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FAR_KB = 200
BIN_KB = 10


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    prof = pd.read_csv(ROOT / "Reproduction/Figure4/results/20261109/profiles_40kb_raw.csv")
    forks = pd.read_csv(ROOT / "analysis/reproduction_bridge_tests/inputs/fork_positions.csv")
    out = {}
    print(f"{'t':>4} {'ahead 0-100':>12} {'far ahead':>10} {'n':>4} {'far behind':>11} {'n':>4} {'all':>7}")
    for _, f in forks.iterrows():
        t = float(f.time_min)
        if t == 0:
            continue
        rb, lb = int(f.right_fork_bin), int(f.left_fork_bin)
        p = prof[prof.time_min == t].groupby("bin_one_based").relative_extension.mean()  # mean of the two copies
        b = p.index.to_numpy()
        y = p.to_numpy()
        unrep = (b > rb) & (b < lb)
        d_ahead = np.minimum(b - rb, lb - b) * BIN_KB          # distance to the nearer fork, unreplicated side
        d_behind = np.where(b <= rb, rb - b, b - lb) * BIN_KB  # distance behind, replicated side (ori at both ends)
        # Fig. 4D convention (authors' Plots.jl, Reproduction/Figure4): fork bin included, rb..rb+10 and lb-10..lb
        fig4d = ((b >= rb) & (b <= rb + 10)) | ((b >= lb - 10) & (b <= lb))
        sel = {"ahead_0_100": fig4d,
               "far_ahead": unrep & (d_ahead > FAR_KB),
               "far_behind": (~unrep) & (d_behind > FAR_KB),
               "all_bins": np.ones_like(b, bool)}
        row = {k: (float(y[m].mean()) if m.any() else None, int(m.sum())) for k, m in sel.items()}
        out[str(int(t))] = {k: {"mean": v[0], "n_bins": v[1]} for k, v in row.items()}

        def fmt(v):
            return f"{100 * v:+.2f}%" if v is not None else "   —  "
        print(f"{t:4.0f} {fmt(row['ahead_0_100'][0]):>12} {fmt(row['far_ahead'][0]):>10} {row['far_ahead'][1]:4d} "
              f"{fmt(row['far_behind'][0]):>11} {row['far_behind'][1]:4d} {fmt(row['all_bins'][0]):>7}")
    res = HERE / "results/global_compression_check.json"
    res.write_text(json.dumps({"far_kb": FAR_KB, "by_time": out}, indent=2) + "\n", encoding="utf-8")
    print("wrote", res)


if __name__ == "__main__":
    main()
