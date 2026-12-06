"""Write the Tier B barrier files for the Phase 13 hypothesis campaign (our review, 5 Dec 2026; not Gemini's).

Uses Gemini's generator `phase13_engine.build_phase13_barrier_fields` unchanged. Writes in the same format as
Gemini's `track13c_inputs/` files ("%.8f", CRLF). Before writing, it checks that this writer reproduces Gemini's
stored `B_hk.txt` and `B_hk_p2p0.txt` byte for byte.

Outputs (to the run folder outside OneDrive, and a copy in ./inputs/ for provenance):
  B_hk_p1p5.txt, B_hk_p2p5.txt, B_hk_p3p0.txt, B_hk_p2p0_no38.txt
and results/barrier_bin38_share.json (bin-38 share of the total barrier for every field used in the campaign).
"""
from __future__ import annotations

import io
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
P12_IN = HERE.parent / "phase12_microscopic_sphase_and_cliff_3d_20261126" / "track12c_inputs"
P13_DIR = HERE.parent / "phase13_microscopic_closure_and_audit_20261126"
P13_IN = P13_DIR / "track13c_inputs"
RUN_DIR = pathlib.Path("C:/Users/petko/sim_runs/phase13_campaign_20261205/inputs")
sys.path.insert(0, str(P13_DIR))
import phase13_engine as E  # noqa: E402

NEW = ("B_hk_p1p5", "B_hk_p2p5", "B_hk_p3p0", "B_hk_p2p0_no38")


def fmt(b: np.ndarray) -> bytes:
    s = io.StringIO()
    np.savetxt(s, b, fmt="%.8f", newline="\r\n")
    return s.getvalue().encode("ascii")


def main() -> None:
    bf = E.build_phase13_barrier_fields()
    for name, key in (("B_hk.txt", "B_hk"), ("B_hk_p2p0.txt", "B_hk_p2p0")):
        assert fmt(bf[key]) == (P13_IN / name).read_bytes(), f"writer does not reproduce {name}"
    RUN_DIR.mkdir(parents=True, exist_ok=True)
    (HERE / "inputs").mkdir(exist_ok=True)
    for key in NEW:
        data = fmt(bf[key])
        (RUN_DIR / f"{key}.txt").write_bytes(data)
        (HERE / "inputs" / f"{key}.txt").write_bytes(data)
    # bin-38 share of the total barrier, read from the exact files the simulator gets
    files = {"B_hk (p=1)": P13_IN / "B_hk.txt", "B_hk_p1p5": RUN_DIR / "B_hk_p1p5.txt", "B_hk_p2p0": P13_IN / "B_hk_p2p0.txt",
             "B_hk_p2p5": RUN_DIR / "B_hk_p2p5.txt", "B_hk_p3p0": RUN_DIR / "B_hk_p3p0.txt",
             "B_hk_p2p0_no38": RUN_DIR / "B_hk_p2p0_no38.txt", "B_hk_no38": P12_IN / "B_hk_no38.txt",
             "B_smooth (phase 12 file, k26)": P12_IN / "B_smooth.txt", "B_smooth (phase 13 file, k32)": P13_IN / "B_smooth.txt"}
    share = {}
    for k, f in files.items():
        b = np.loadtxt(f)
        share[k] = dict(file=str(f.relative_to(HERE.parents[1])) if HERE.parents[1] in f.parents else str(f),
                        bin38=round(float(b[38]), 6), total=round(float(b.sum()), 6),
                        bin38_share=round(float(b[38] / b.sum()), 6), argmax_bin=int(np.argmax(b)),
                        max_share=round(float(b.max() / b.sum()), 6))
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / "barrier_bin38_share.json").write_text(json.dumps(share, indent=2))
    for k, v in share.items():
        print(f"{k:32s} bin38={v['bin38']:.4f} total={v['total']:.3f} share={v['bin38_share']:.4f} argmax={v['argmax_bin']}")


if __name__ == "__main__":
    main()
