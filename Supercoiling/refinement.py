"""Grid refinement of the conserved 1D field, not the polymer readout.

Gaussian spring strengths/contact spans are defined in bead units, so they
would need separate continuum renormalization before a polymer-grid study.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from model import Parameters,simulate


def study(output: Path | None=None) -> dict:
    p0=Parameters()
    check_x=np.linspace(8.,300.,74)
    cells=(80,160,320)
    step={80:.01,160:.01,320:.005}
    cases={}
    for motor in (False,True):
        record={}
        for n in cells:
            p=p0.with_changes(n_cells=n,dt_min=step[n],smc_enabled=motor)
            t=simulate(p)
            record[n]={
                "stored_turns":float(t.stored_turns[-1]),
                "max_abs_ledger_error_turns":float(max(abs(t.ledger_error_turns))),
                "sigma":np.interp(check_x,t.x_kb,t.sigma[-1]),
            }
        def distance(n,m):
            return float(np.sqrt(np.mean((record[n]["sigma"]-record[m]["sigma"])**2)))
        cases["smc_push" if motor else "transparent_no_smc"]={
            "n_cells":list(cells),"dt_min":[step[n] for n in cells],
            "stored_turns":[record[n]["stored_turns"] for n in cells],
            "max_abs_ledger_error_turns":max(
                record[n]["max_abs_ledger_error_turns"] for n in cells),
            "L2_sigma_80_vs_160":distance(80,160),
            "L2_sigma_160_vs_320":distance(160,320),
        }
    result={
        "scope":"torsional finite-volume field only, not Gaussian-polymer continuum",
        "domain_kb":p0.domain_kb,"duration_min":p0.duration_min,
        "comparison":"unweighted RMS on common 8..300kb grid; injection cell excluded",
        "warning":"nearest-face moving SMC permeability reduces convergence order",
        "cases":cases,
    }
    if output is not None:
        output.parent.mkdir(parents=True,exist_ok=True)
        output.write_text(json.dumps(result,indent=2)+"\n")
    return result


if __name__=="__main__":
    out=study(Path(__file__).resolve().parent/"results"/"refinement.json")
    for name,vals in out["cases"].items():
        print(name,vals["L2_sigma_80_vs_160"],vals["L2_sigma_160_vs_320"])
