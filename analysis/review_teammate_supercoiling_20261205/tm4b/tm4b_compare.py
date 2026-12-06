"""TM4b comparison (BRIEF.md section 10): the TM4 targets through the authors' inference WITH the measured fork
spread (one fork per thread), 3 replicate runs per target and time. Applies the decision rules declared in
BRIEF section 10 before the runs; nothing here is tuned to the output.

Inputs
  results/tm4b_readout/infS_<TARGET>_<t>__s<k>.json   readout of each run (c1_readout.py as deployed on Procida on
                                                      20 Nov), bands registered to each thread's own fork
  ../tm4/results/tm4_compare.json                     own-fork truths of the TM4 candidates
Contrasts: near - far and behind - far, 40 kb, both arms, 30 and 45 min, pp; per run the mean of the last two
20-round windows; then mean and standard error (sd / sqrt(n)) over the replicates. Effect = target - NOMECH,
standard errors added in quadrature. "Arm-averaged": right and left arm averaged within each replicate first.
Targets that have no finished replicates are skipped and listed as missing (partial readouts are allowed; the
verdicts printed for a partial set use only the rules whose inputs are complete).
Our work, 6 Dec 2026. Numerical comparison only.
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
W = ("bands_fork_registered", "bands_fork_registered_previous_window")
TARGETS = ("NOMECH", "N1", "SCLN", "SCLNPLATGLOB", "REAL")
TIMES = (30, 45)
BANDS = ("near", "behind")
ARMS = ("right", "left")
KEYS = [(t, c, a) for t in TIMES for c in BANDS for a in ARMS]
TOL = 3.0
HALF_TRUTH = {"near": -2.2, "behind": 4.2}     # BRIEF section 10
TRUTH_ZERO = 0.5                               # |own-fork truth| below this (pp) counts as zero for the detection rule


def load():
    """{target: {t: [per-replicate dict (c, arm) -> contrast pp]}}, plus per-run bookkeeping."""
    runs, info = {}, {}
    for f in sorted((HERE / "results/tm4b_readout").glob("infS_*.json")):
        name = f.stem                                  # infS_<TARGET>_<t>__s<k>
        base, rep = name.split("__")
        _, target, t = base.split("_")
        d = json.loads(f.read_text())
        ent = [v for v in d.values() if isinstance(v, dict) and W[0] in v]
        if len(ent) != 1:
            raise SystemExit(f"{f.name}: expected one run entry, found {len(ent)}")
        e = ent[0]
        if e["rounds"] != 120:
            print(f"SKIPPED {name}: {e['rounds']} rounds, not 120 (unfinished run)")
            continue
        con = {}
        for c in BANDS:
            for a in ARMS:
                v = [e[w][f"40|{c}|{a}"]["mean_pp"] - e[w][f"40|far|{a}"]["mean_pp"] for w in W]
                con[(c, a)] = 0.5 * (v[0] + v[1])
        lev = {(b, a): 0.5 * sum(e[w][f"40|{b}|{a}"]["mean_pp"] for w in W) for b in ("near", "far", "behind") for a in ARMS}
        runs.setdefault(target, {}).setdefault(int(t), []).append(dict(rep=rep, con=con, lev=lev))
        info[name] = dict(rounds=e["rounds"],
                          fit_near_last40=float(np.mean([x["fit_near"] for x in e["convergence"][-40:]])))
    return runs, info


def ms(x):
    x = np.asarray(x, float)
    return float(x.mean()), (float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else float("nan")), \
        (float(x.std(ddof=1)) if len(x) > 1 else float("nan"))


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    runs, info = load()
    truth_all = json.loads((HERE.parent / "tm4/results/tm4_compare.json").read_text())["truth"]
    have = [g for g in TARGETS if all(len(runs.get(g, {}).get(t, [])) > 0 for t in TIMES)]
    out = dict(design=__doc__, targets_present=have, targets_missing=[g for g in TARGETS if g not in have],
               n_replicates={g: {str(t): len(runs[g][t]) for t in TIMES} for g in have}, runs=info,
               contrasts={}, levels={}, arm_avg={}, effect={}, effect_arm_avg={}, truth_own={}, verdict={})
    print("targets present:", have, "| missing:", out["targets_missing"])
    print("replicates:", out["n_replicates"])
    if any(n != 3 for g in out["n_replicates"].values() for n in g.values()):
        print("WARNING: not every target has 3 replicates; verdicts below are provisional")

    hdr = "  ".join(f"{t}{c[:2]}{a[0].upper()}" for t, c, a in KEYS)
    print(f"\ncontrasts (band minus far, own-fork registered, 40 kb), replicate mean, pp\n{'target':14s} {hdr}")
    for g in have:
        out["contrasts"][g] = {}
        for t, c, a in KEYS:
            m, se, sd = ms([r["con"][(c, a)] for r in runs[g][t]])
            out["contrasts"][g][f"{t}|{c}|{a}"] = dict(mean=m, se=se, sd=sd)
        print(f"{g:14s} " + "  ".join(f"{out['contrasts'][g][f'{t}|{c}|{a}']['mean']:+6.2f}" for t, c, a in KEYS))
    print("replicate SD (run-to-run noise), pp")
    for g in have:
        print(f"{g:14s} " + "  ".join(f"{out['contrasts'][g][f'{t}|{c}|{a}']['sd']:6.2f}" for t, c, a in KEYS))
    sds = [out["contrasts"][g][k]["sd"] for g in have for k in out["contrasts"][g]]
    out["noise"] = dict(median_sd_pp=float(np.nanmedian(sds)), max_sd_pp=float(np.nanmax(sds)))
    print(f"run-to-run SD of one contrast: median {out['noise']['median_sd_pp']:.2f} pp, max {out['noise']['max_sd_pp']:.2f} pp")

    print("\nband levels, replicate mean, pp: nearR farR behR | nearL farL behL")
    for t in TIMES:
        for g in have:
            lv = {f"{b}|{a}": float(np.mean([r["lev"][(b, a)] for r in runs[g][t]])) for a in ARMS for b in ("near", "far", "behind")}
            out["levels"].setdefault(g, {})[str(t)] = lv
            print(f"{t} {g:14s} " + " ".join(f"{v:+7.2f}" for v in lv.values()))

    for g in have:                                   # arm-averaged contrast per replicate
        out["arm_avg"][g] = {}
        for t in TIMES:
            for c in BANDS:
                m, se, sd = ms([0.5 * (r["con"][(c, "right")] + r["con"][(c, "left")]) for r in runs[g][t]])
                out["arm_avg"][g][f"{t}|{c}"] = dict(mean=m, se=se, sd=sd)

    if "NOMECH" in have:
        print("\neffect = target - NOMECH (arm-averaged), pp: mean ± SE [truth, own-fork frame]")
        for g in have:
            if g in ("NOMECH", "REAL"):
                continue
            tr = truth_all[f"infM_TM4{g}"]
            out["effect"][g], out["effect_arm_avg"][g], out["truth_own"][g] = {}, {}, {}
            for t, c, a in KEYS:
                x, r0 = out["contrasts"][g][f"{t}|{c}|{a}"], out["contrasts"]["NOMECH"][f"{t}|{c}|{a}"]
                out["effect"][g][f"{t}|{c}|{a}"] = dict(mean=x["mean"] - r0["mean"], se=float(np.hypot(x["se"], r0["se"])))
            line = []
            for t in TIMES:
                for c in BANDS:
                    x, r0 = out["arm_avg"][g][f"{t}|{c}"], out["arm_avg"]["NOMECH"][f"{t}|{c}"]
                    tv = 0.5 * (tr[str(t)][f"own|{c}|right"] + tr[str(t)][f"own|{c}|left"])
                    e = dict(mean=x["mean"] - r0["mean"], se=float(np.hypot(x["se"], r0["se"])), truth=tv)
                    e["z"] = e["mean"] / e["se"] if e["se"] > 0 else float("nan")
                    out["effect_arm_avg"][g][f"{t}|{c}"] = e
                    out["truth_own"][g][f"{t}|{c}"] = tv
                    line.append(f"{t} {c:6s} {e['mean']:+5.2f} ± {e['se']:.2f} [{tv:+.1f}]")
            print(f"{g:14s} " + " | ".join(line))

        if "N1" in have:                              # power rule
            e = out["effect_arm_avg"]["N1"]
            ok = {}
            for t in TIMES:
                for c in BANDS:
                    x = e[f"{t}|{c}"]
                    s = -1.0 if c == "near" else 1.0
                    ok[f"{t}|{c}"] = bool(s * x["mean"] > 0 and abs(x["mean"]) >= 2 * x["se"] and s * x["mean"] >= abs(HALF_TRUTH[c]))
            out["verdict"]["power"] = dict(per_contrast=ok, recovered=bool(all(ok.values())))
            print("\nPOWER rule (N1, both times: right sign, >= 2 SE, >= half the truth):",
                  {k: ("pass" if v else "fail") for k, v in ok.items()}, "->",
                  "RECOVERED" if all(ok.values()) else "NOT recovered")
        for g in ("SCLN", "SCLNPLATGLOB"):            # detection rule
            if g in have:
                e = out["effect_arm_avg"][g]
                ok = {}
                for k, x in e.items():
                    if abs(x["truth"]) < TRUTH_ZERO:
                        continue
                    ok[k] = bool(np.sign(x["mean"]) == np.sign(x["truth"]) and abs(x["mean"]) >= 2 * x["se"])
                out["verdict"][f"detection_{g}"] = dict(per_contrast=ok, detected=bool(all(ok.values())),
                                                         valid=bool(out["verdict"].get("power", {}).get("recovered", False)))
                print(f"DETECTION rule ({g}):", {k: ("pass" if v else "fail") for k, v in ok.items()}, "->",
                      "detected" if all(ok.values()) else "not detected",
                      "" if out["verdict"][f"detection_{g}"]["valid"] else "(no verdict: power rule not met)")

    if "REAL" in have:                                # match rule
        print(f"\ntarget minus REAL, pp; match rule: all 8 within {TOL}")
        for g in have:
            if g == "REAL":
                continue
            d = np.array([out["contrasts"][g][f"{t}|{c}|{a}"]["mean"] - out["contrasts"]["REAL"][f"{t}|{c}|{a}"]["mean"] for t, c, a in KEYS])
            out["verdict"][f"match_{g}"] = dict(diff_pp=d.tolist(), max_abs=float(np.abs(d).max()), rms=float(np.sqrt((d ** 2).mean())),
                                                n_within=int((np.abs(d) <= TOL).sum()), reproduces=bool((np.abs(d) <= TOL).all()))
            print(f"{g:14s} " + "  ".join(f"{x:+6.2f}" for x in d) + f" | max {np.abs(d).max():.2f} rms {np.sqrt((d**2).mean()):.2f} "
                  f"within {(np.abs(d) <= TOL).sum()}/8 -> " + ("REPRODUCES" if (np.abs(d) <= TOL).all() else "does not"))

    print("\nconvergence: rounds, mean near-diagonal fit (RMS log) over the last 40 rounds")
    for k, v in info.items():
        print(f"{k:28s} {v['rounds']} {v['fit_near_last40']:.4f}")
    (HERE / "results/tm4b_compare.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
