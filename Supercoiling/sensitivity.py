"""Frozen no-fitting stress-test of supercoiling-to-geometry identifiability."""
from __future__ import annotations

import csv
from dataclasses import replace
from pathlib import Path

from geometry import GeometryParameters, observe
from model import Parameters, simulate


def scan(output: Path) -> list[dict]:
    p0=Parameters()
    rows=[]
    for retention in (.003,.015,.03):
        for head in ("transparent","pushing"):
            for topo_boost in (0.,4.):
                p=replace(p0,retained_fraction=retention,
                          smc_push_speed_kb_min=(0. if head=="transparent" else 5.),
                          smc_head_permeability=(1. if head=="transparent" else .08),
                          gapr_topo_stimulation=topo_boost)
                t=simulate(p)
                for contact in (0.,.8):
                    g=GeometryParameters(plectoneme_spring=contact)
                    obs=observe(t,p,g)
                    for minute in (45,60):
                        k=round(minute/p.sample_every_min)
                        rows.append({
                            "retained_fraction":retention,
                            "smc_motion_rule":head,
                            "gapr_topo_stimulation":topo_boost,
                            "plectoneme_contact_spring":contact,
                            "time_min":minute,
                            "stored_turn_equivalents":float(t.stored_turns[k]),
                            "mean_sigma":float(t.sigma[k].mean()),
                            "max_sigma":float(t.sigma[k].max()),
                            "near_far_40kb_mean_distance_pp":float(obs.near_minus_far_pp[k]),
                            "ledger_error_turns":float(t.ledger_error_turns[k]),
                        })
    if output:
        output.parent.mkdir(parents=True,exist_ok=True)
        with output.open("w",newline="") as handle:
            writer=csv.DictWriter(handle,fieldnames=list(rows[0]))
            writer.writeheader();writer.writerows(rows)
    return rows


if __name__=="__main__":
    dst=Path(__file__).resolve().parent/"results"/"sensitivity.csv"
    data=scan(dst)
    print(f"Saved {len(data)} rows to {dst}")
