"""Audit >= versus > 10 min in the already-exported source Figure 4 panel."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/"analysis"/"reproduction_bridge_tests"/"inputs"


def run(output: Path | None=None) -> dict:
    expected=json.loads((SOURCE/"provenance.json").read_text())["files"]["ahead_window_exports.csv"]
    src=SOURCE/"ahead_window_exports.csv"
    if hashlib.sha256(src.read_bytes()).hexdigest()!=expected:
        raise ValueError("Ahead-window export checksum does not match pinned input")
    df=pd.read_csv(src,float_precision="round_trip")
    rows=df[df.width_ahead_kb==100]
    strict=rows[rows.time_min>10]
    inclusive=rows[rows.time_min>=10]
    if len(strict)==0 or len(inclusive)==0:
        raise ValueError("Missing requested time samples")

    def arm_mean(frame):
        return float(frame[["right_mean","left_mean"]].to_numpy().mean())

    result={
        "width_ahead_kb":100,
        "strict_times_min":sorted(strict.time_min.unique().astype(float).tolist()),
        "inclusive_times_min":sorted(inclusive.time_min.unique().astype(float).tolist()),
        "strict_gt10_fraction":arm_mean(strict),
        "inclusive_ge10_fraction":arm_mean(inclusive),
        "inferred_ensemble_means_not_biological_replicates":True,
        "t75_windows_may_overlap":True,
    }
    dest=output or Path(__file__).resolve().parent/"results"/"figure4d.json"
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(result,indent=2)+"\n")
    return result


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
