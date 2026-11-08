"""Run a frozen five-arm mechanistic ablation without fitting source profiles."""
from __future__ import annotations

import argparse
from dataclasses import asdict
import csv
import json
from pathlib import Path

import numpy as np

from geometry import GeometryParameters, observe
from model import Parameters, simulate


def scenarios() -> dict[str, Parameters]:
    base = Parameters()
    return {
        "01_no_smc": base.with_changes(smc_enabled=False, gapr_enabled=False),
        "02_smc_open": base.with_changes(smc_push_speed_kb_min=0.,
                                         smc_head_permeability=1.,gapr_enabled=False),
        "03_smc_push": base.with_changes(gapr_enabled=False),
        "04_gapr_binding": base.with_changes(gapr_topo_stimulation=0.),
        "05_gapr_topo": base,
    }


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError("Cannot save an empty table")
    with path.open("w",newline="",encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def execute(output: Path, *, write: bool=True):
    """Return all fields and the geometry ablations; persist just lean CSVs."""
    pset=scenarios()
    g=GeometryParameters()
    trials={}
    summaries={}
    profile_rows=[]
    time_rows=[]
    distance_rows=[]
    for name,p in pset.items():
        trajectory=simulate(p)
        geometry=observe(trajectory,p,g)
        trials[name]=(trajectory,geometry)
        selected={}
        for moment in [0,30,45,60]:
            k=int(np.argmin(abs(trajectory.time_min-moment)))
            assert abs(trajectory.time_min[k]-moment)<1e-10
            selected[str(moment)]={
                "stored_turns":float(trajectory.stored_turns[k]),
                "generated_turns":float(trajectory.generated_turns[k]),
                "topo_removed_turns":float(trajectory.topo_removed_turns[k]),
                "max_sigma":float(np.max(trajectory.sigma[k])),
                "max_gapr_occupancy":float(np.max(trajectory.occupancy[k])),
                "max_plectoneme_proxy_sigma":float(np.max(trajectory.writhe_proxy[k])),
                "near_minus_far_extension_pp":float(geometry.near_minus_far_pp[k]),
            }
            for j,x in enumerate(trajectory.x_kb):
                profile_rows.append({
                    "scenario":name,"time_min":moment,"x_kb":float(x),
                    "superhelical_density":float(trajectory.sigma[k,j]),
                    "gapr_fraction":float(trajectory.occupancy[k,j]),
                    "plectoneme_proxy_density":float(trajectory.writhe_proxy[k,j]),
                })
            if moment == 60:
                for j,x in enumerate(geometry.centers_kb):
                    distance_rows.append({
                        "scenario":name,"center_kb":float(x),
                        "endpoint_distance_kb":g.endpoint_separation_kb,
                        "relative_mean_euclidean_extension":float(
                            geometry.relative_extension[k,j]),
                    })
        for k,time in enumerate(trajectory.time_min):
            time_rows.append({
                "scenario":name,"time_min":float(time),
                "stored_turns":float(trajectory.stored_turns[k]),
                "generated_turns":float(trajectory.generated_turns[k]),
                "topo_removed_turns":float(trajectory.topo_removed_turns[k]),
                "near_minus_far_extension_pp":float(geometry.near_minus_far_pp[k]),
                "ledger_error_turns":float(trajectory.ledger_error_turns[k]),
            })
        summaries[name]={
            "parameters":asdict(p),
            "max_abs_ledger_error_turns":float(max(abs(trajectory.ledger_error_turns))),
            "snapshots":selected,
        }
    summary={
        "scope":"illustrative 1D turn transport + conditional Gaussian-chain observation",
        "calibration":"none; all numerical rates and contacts illustrative",
        "status":"mechanistic hypothesis, NOT 3D torsion-resolved polymer MD or empirical prediction",
        "source_author_simulation_repo":"PLSysGitHub/loop-extrusion_with_replication@dc4a0d00986ea15470a25f90b1d5ffd99da72902",
        "harju_paper_doi":"10.1101/2025.04.03.647011",
        "gapr_sources":["10.1016/j.cell.2018.08.029","10.1093/nar/gkag729"],
        "loop_source":"10.1038/s41594-022-00802-x",
        "geometry_parameters":asdict(g),
        "interpretation":"Reflecting fork-comoving domain, fixed geometry and source turn retention. Writhe is free-energy allocation proxy. 40kb means are exact within phantom-Gaussian spring assumptions; contact law is unvalidated.",
        "source_45_60_min_status":"retrospective inspection; no source-profile data are fitted or loaded",
        "scenarios":summaries,
    }
    if write:
        output.mkdir(parents=True,exist_ok=True)
        (output/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
        _write_csv(output/"profiles_0_30_45_60.csv",profile_rows)
        _write_csv(output/"time_courses.csv",time_rows)
        _write_csv(output/"relative_mean_distance_60min.csv",distance_rows)
    return trials,summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=Path(__file__).resolve().parent/"results")
    args=parser.parse_args()
    _,result=execute(args.output)
    for name,data in result["scenarios"].items():
        last=data["snapshots"]["60"]
        print(f"{name:<19} stored {last['stored_turns']:8.2f} turns, "
              f"maximum sigma {last['max_sigma']:.4f}, "
              f"40kb near-far {last['near_minus_far_extension_pp']:+.2f} pp; "
              f"ledger {data['max_abs_ledger_error_turns']:.2e} turns")
