"""Regenerate declared free-chain tests and physical-budget tables.

Run from any directory. Source mean-distance outputs are direct samples, not
Gaussian/RMS replacements. The exact second moment is only a control variate.
"""
from pathlib import Path
import argparse,csv,hashlib,json,time
import numpy as np
from geometry import Material,slot_mask,chain,sample,summarize,second_moment,continuous_second_moment

ROOT=Path(__file__).resolve().parent
def table(path, rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)

def main(samples_per_seed=None):
    cfg=json.loads((ROOT/"inputs/scenarios.json").read_text())
    with (ROOT/"inputs/wei_fig3_reanalysis.csv").open() as f:source=list(csv.DictReader(f))
    bare=next(r for r in source if float(r["concentration_nM"])==0)
    occupied=next(r for r in source if float(r["concentration_nM"])==1400)
    material=Material(bare_lp_nm=float(bare["persistence_raw_mean_nm"]),
        occupied_lp_nm=float(occupied["persistence_raw_mean_nm"]),
        contour_ratio=float(occupied["contour_raw_mean_um"])/float(bare["contour_raw_mean_um"]))
    chains=[chain(slot_mask(cfg["segment_bp"],material.footprint_bp,s["count"],s["placement"]),
             cfg["step_bp"],material,s["action"]) for s in cfg["scenarios"]]
    names=[s["case"] for s in cfg["scenarios"]]
    ns=cfg["samples_per_seed"] if samples_per_seed is None else samples_per_seed
    out=ROOT/"results";out.mkdir(exist_ok=True)
    raw=[];checks=[];start=time.time()
    for seed in cfg["primary_seeds"]:
        r=sample(chains,ns,seed)
        dest=out/f"norms_seed{seed}.npy"
        same=None
        if dest.exists():
            prior=np.load(dest)
            same=bool(np.array_equal(prior,r)) if prior.shape==r.shape else False
        np.save(dest,r);raw.append(r)
        checks.append({"seed":seed,"samples":ns,"matches_prior_bytes_in_values":same})
        print(json.dumps(checks[-1]),flush=True)
    results=summarize(np.vstack(raw),chains,names)
    table(out/"primary_distance.csv",results)
    summary={"scope":"conditional free-chain mean-distance tests; NOT a chromosome fit",
      "reference_budget":"500 complexes split over two 100-kb zones",
      "segment_bp":cfg["segment_bp"],"samples_per_case":ns*len(raw),
      "material":material.__dict__,"source_groups_not_paired":True,
      "observed_statistic":"mean Euclidean end-to-end distance",
      "standard_errors":"Monte Carlo only, not biological or parameter confidence",
      "no_confinement_force_bridges_or_topology":True,
      "last_run_seconds":time.time()-start,"results":results,"rerun_checks":checks}
    (out/"primary_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    return summary
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--samples-per-seed",type=int)
    args=p.parse_args();main(args.samples_per_seed)
