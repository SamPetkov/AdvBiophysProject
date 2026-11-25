"""Write the per-thread separation factors (docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md, fork-coupled separation).
  gate : 1 if fork >= 600 kb else 0        (V1)
  grad : min(1, fork / 600 kb)             (V2; 0 for threads without a fork)
  ones / orig / orig2 : 1.0 for every thread (validation)
fork_kb = lin_length x 2.5 kb from the gdna_30 fork table in ~/harju_c1s/manifest.json.
usage: python3 fc_factors.py VARIANT OUTFILE
"""
import json
import os
import sys

v, out = sys.argv[1], sys.argv[2]
man = json.load(open(os.path.expanduser("~/harju_c1s/manifest.json")))
lin = man["runs"]["gdna_30"]["fork_table"]
kb = [2.5 * x for x in lin]
if v == "gate":
    f = [1.0 if k >= 600 else 0.0 for k in kb]
elif v == "grad":
    f = [min(1.0, k / 600.0) for k in kb]
else:
    f = [1.0] * len(kb)
with open(out, "w") as fh:
    fh.write(" ".join("%.6f" % x for x in f) + "\n")
print(v, " ".join("%.3f" % x for x in f))
