"""Rerun all 58 recovered-export Table S2 entries in this figure folder."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis"/"reproduction_bridge_tests"))
from reproduce import run as rerun_released_export  # noqa: E402


if __name__=="__main__":
    dest=Path(__file__).resolve().parent/"results"
    result=rerun_released_export(dest)
    if result["entries_reproduced"]!=58 or result["max_table_error_min"]>1e-9:
        raise AssertionError("Table S2 reproduction diverged from pinned source")
    print(json.dumps(result,indent=2))
