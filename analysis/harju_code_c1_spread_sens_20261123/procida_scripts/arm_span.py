"""Mechanism check B (docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md, "Mechanism check", declared 25 Nov).

Runs on Procida (Python 3.7). For each run and thread: configurations of the last 20 rounds (as the readout), reduced
4x and reoriented with the readout's reorient (verbatim). Arm span = distance between the ori bin and the last
replicated bin of each arm (zero-based n-1 and 405-n, the readout's replicated set), along each sister's own chain;
mean over both sisters, both arms and all configurations (3D, and the long-axis |dz|). Also: sister-ori distance.
Output: ~/harju_c1s/arm_span.json  {run: [seed1, seed2, seed3]}, each {thread: {span3d, spanz, ori_dist, n_conf, n}}
"""
import json
import os

import numpy as np

H = os.path.expanduser("~")
N, RED, ORI_BIN, USE = 405, 4, 305, 20
RUNS = {
    "gdna_30__sepcont": ["harju_c1s/runs/gdna_30__sepcont", "harju_c1s/runs_ref/gdna_30__sepcont_s2", "harju_c1s/runs_ref/gdna_30__sepcont_s3"],
    "gdna_30__sep": ["harju_c1s/runs/gdna_30__sep", "harju_c1s/runs_ref/gdna_30__sep_s2", "harju_c1s/runs_ref/gdna_30__sep_s3"],
    "gdna_30__seph": ["harju_c1s/runs/gdna_30__seph", "harju_c1s/runs/gdna_30__seph_s2", "harju_c1s/runs/gdna_30__seph_s3"],
    "gdna_30__sep0": ["harju_c1s/runs/gdna_30__sep0", "harju_c1s/runs/gdna_30__sep0_s2", "harju_c1s/runs/gdna_30__sep0_s3"],
    "theirs_30": ["harju_c1/runs/theirs_30", "harju_c1s/runs_ref/theirs_30__ref_s2", "harju_c1s/runs_ref/theirs_30__ref_s3"],
    "theirs_30__sep0": ["harju_c1s/runs/theirs_30__sep0", "harju_c1s/runs/theirs_30__sep0_s2", "harju_c1s/runs/theirs_30__sep0_s3"],
}


RUNS_FC = {  # fork-coupled separation (declared 25 Nov); ARM_SPAN_SET=fc
    "gdna_30__gate": ["harju_c1s/runs_fc/gdna_30__gate_s%d" % i for i in (1, 2, 3)],
    "gdna_30__gatecont": ["harju_c1s/runs_fc/gdna_30__gatecont_s%d" % i for i in (1, 2, 3)],
    "gdna_30__grad": ["harju_c1s/runs_fc/gdna_30__grad_s%d" % i for i in (1, 2, 3)],
    "gdna_30__gradcont": ["harju_c1s/runs_fc/gdna_30__gradcont_s%d" % i for i in (1, 2, 3)],
}
FC = os.environ.get("ARM_SPAN_SET") == "fc"
if FC:
    RUNS = RUNS_FC


def reorient(r, l, ori, n):   # verbatim from Reproduction/recompute_ensembles.py
    ter = (int(np.floor((ori + 1) + 405 / 2)) - 1) % 405
    swap = np.abs(r[:, ori, 2] - r[:, ter, 2]) < np.abs(l[:, ori, 2] - r[:, ter, 2])
    indices = np.arange(ori - n, ori + n + 1) % 405
    for k in np.flatnonzero(swap):
        temp = r[k, indices].copy(); r[k, indices] = l[k, indices]; l[k, indices] = temp
    flip = r[:, ori, 2] > r[:, ter, 2]
    r[flip, :, 2] *= -1; l[flip, :, 2] *= -1
    return np.roll(r, -ori, axis=1), np.roll(l, -ori, axis=1)


def main():
    man = json.load(open(H + "/harju_c1s/manifest.json"))
    out = {}
    for run, dirs in RUNS.items():
        table = man["runs"]["gdna_30"]["fork_table"] if run.startswith("gdna") else [man["runs"]["theirs_30"]["stage_lin_length"]] * man["threads"]
        out[run] = []
        for d in dirs:
            res = sorted(p for p in os.listdir(H + "/" + d) if p.startswith("2026-"))[0]
            base = H + "/" + d + "/" + res
            steps = sorted(int(f.split("_")[1].split(".")[0]) for f in os.listdir(base + "/Contacts") if f.startswith("contacts_"))[-USE:]
            seed = {}
            for k, lin in enumerate(table):
                n = lin // RED
                if n < 2:
                    continue
                rs, ls = [], []
                for s in steps:
                    fr = "%s/Configurations/configuration_ring_%d_%d.txt" % (base, s, k)
                    fl = "%s/Configurations/configuration_strand_%d_%d.txt" % (base, s, k)
                    if os.path.exists(fr) and os.path.exists(fl):
                        rs.append(np.loadtxt(fr, dtype=int)[::RED]); ls.append(np.loadtxt(fl, dtype=int)[::RED])
                r, l = reorient(np.array(rs, float), np.array(ls, float), ORI_BIN, n)
                ends = (n - 1, N - n)
                d3 = [np.linalg.norm(c[:, 0] - c[:, e], axis=1) for c in (r, l) for e in ends]
                dz = [np.abs(c[:, 0, 2] - c[:, e, 2]) for c in (r, l) for e in ends]
                seed[str(k)] = dict(span3d=float(np.mean(d3)), spanz=float(np.mean(dz)), n=int(n), n_conf=len(rs),
                                    ori_dist=float(np.mean(np.linalg.norm(r[:, 0] - l[:, 0], axis=1))),
                                    ori_dz=float(np.mean(np.abs(r[:, 0, 2] - l[:, 0, 2]))))
            out[run].append(seed)
            print(run, d, res, "steps", steps[0], steps[-1], "threads", len(seed), flush=True)
    json.dump(out, open(H + ("/harju_c1s/arm_span_fc.json" if FC else "/harju_c1s/arm_span.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
