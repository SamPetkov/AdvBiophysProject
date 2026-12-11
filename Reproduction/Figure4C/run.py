"""Reproduce the 400-kb Figure 4C integral fit from retained model exports."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis"/"reproduction_bridge_tests"))
from reproduce import TIMES, load_inputs, mask, integral_fit  # noqa: E402


def run(output: Path | None=None) -> dict:
    input_table,_=load_inputs()  # includes retained-file SHA checks
    sub=input_table[(input_table.center_kb==400)&(input_table.halfwidth_kb==100)]
    if len(sub)!=1:
        raise ValueError("Expected exactly one center=400kb, halfwidth=100kb row")
    r=sub.iloc[0]
    y=np.array([r[f"y{int(t)}"] for t in TIMES])
    keep=mask(400.,100.)
    fit=integral_fit(TIMES[keep],y[keep])
    if not np.isclose(fit["tau"],r.paper_tau_min,rtol=0,atol=2e-10):
        raise AssertionError("Figure 4C no longer matches pinned source export")
    result={
        "center_kb":400,"averaging_halfwidth_kb":100,
        "local_endpoint_separation_kb":40,"fit_times_min":TIMES[keep].tolist(),
        "source_inferred_export_tau_min":float(r.paper_tau_min),
        "recomputed_integral_tau_min":float(fit["tau"]),
        "recomputed_vs_source_error_min":float(fit["tau"]-r.paper_tau_min),
        "separate_pdf_vector_tau_min_approx":15.963191,
        "source_level":"recovered inferred ensemble means, NOT raw Hi-C or MaxEnt refit",
    }
    dest=output or Path(__file__).resolve().parent/"results"/"figure4c.json"
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(result,indent=2)+"\n")
    return result


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
