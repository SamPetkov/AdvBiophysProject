"""Cross-build check (our review, 28 Nov 2026; not Gemini's).

Do the Procida g++ 8.3 / glibc build and Gemini's Windows binary sample the same score distribution?
Both builds ran the same 21 reseeds (same seeds and settings). Their trajectories differ because exp/log/sin/cos
differ in the last bits between glibc and the Windows UCRT, so each build's reseeds are independent draws.

Reads the two outputs of score_reseeds_20261127.py and, for every regulariser x model x key, compares the three
reseed scores of each build (indices 1-3; index 0 is Gemini's original run, shared, and is excluded).
  diff = mean_procida - mean_local, SE = pooled SD (local, 15 dof) * sqrt(2/3); flagged if |diff| > 2 SE.
Under "same distribution" about 6.4% of cells would be flagged by chance: P(|t| > 2) with 15 dof, since the SD is
estimated (corrected 30 Nov 2026 from the normal-theory 4.6%). Cells are correlated, so this is a rough guide, not a test. Also reports the mean signed z per key (a systematic shift would show up there).
Writes results/crossbuild_check_20261128.json.
"""
from __future__ import annotations

import json
import pathlib

import numpy as np
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
L = json.loads((HERE / "results" / "reseed_scores_local_20261128.json").read_text())
P = json.loads((HERE / "results" / "reseed_scores_procida_crosscheck_20261128.json").read_text())
assert L["reproduction_check_seed601"]["passed"], "local build must reproduce seed 601"

cells, by_key = [], {}
for mode, ks in L["stats"].items():
    for k, ent in ks.items():
        se = ent["pooled_sd"] * np.sqrt(2.0 / 3.0)
        for m, pm in ent["per_model"].items():
            a = np.array(pm["values"][1:])
            b = np.array(P["stats"][mode][k]["per_model"][m]["values"][1:])
            d = float(b.mean() - a.mean())
            z = d / se if se > 0 else 0.0
            cells.append(dict(mode=mode, key=k, model=m, local=a.tolist(), procida=b.tolist(),
                              diff=round(d, 4), se=round(float(se), 4), z=round(z, 2), flagged=bool(abs(z) > 2)))
            by_key.setdefault(k, []).append(z)

out = dict(
    note=__doc__.strip().splitlines()[0],
    n_cells=len(cells), n_flagged=sum(c["flagged"] for c in cells),
    frac_flagged=round(sum(c["flagged"] for c in cells) / len(cells), 3),
    expected_frac_if_same=round(float(2 * stats.t.sf(2.0, 15)), 3),  # t with 15 dof (pooled SD); was 0.046 (normal)
    mean_z_by_key={k: round(float(np.mean(v)), 2) for k, v in by_key.items()},
    max_abs_z=round(max(abs(c["z"]) for c in cells), 2),
    procida_seed601_vs_gemini_score_diffs=P["reproduction_check_seed601"]["score_diffs"],
    cells=cells,
)
(HERE / "results" / "crossbuild_check_20261128.json").write_text(json.dumps(out, indent=2))
print(f"flagged {out['n_flagged']}/{out['n_cells']} ({out['frac_flagged']}); max|z| {out['max_abs_z']}; "
      f"mean z by key {out['mean_z_by_key']}")
