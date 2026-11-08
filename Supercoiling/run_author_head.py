"""Optional real-author HDF5 head trajectory into the conditional 1D pilot."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from author_adapter import load_author_h5
from geometry import GeometryParameters, observe
from model import Parameters, simulate


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5",type=Path,required=True,help="Author simulation_*.h5; never committed here")
    parser.add_argument("--smc-index",type=int,required=True,help="Reusable SMC slot; not a molecular identity")
    parser.add_argument("--leg",choices=("left","right"),required=True)
    parser.add_argument("--fork-side",choices=("left","right"),required=True)
    parser.add_argument("--n-beads",type=int,default=1620)
    parser.add_argument("--genome-kb",type=float,default=4050.)
    parser.add_argument("--start-min",type=float,default=0.)
    parser.add_argument("--duration-min",type=float,default=60.)
    parser.add_argument("--dt-min",type=float,default=.02)
    parser.add_argument("--sample-min",type=float,default=.5)
    parser.add_argument("--max-step-speed",type=float,default=None,
                        help="Optional jump screen in kb/min; cannot prove episode identity")
    parser.add_argument("--output",type=Path,
                        default=Path(__file__).resolve().parent/"results"/"author_head_control.json")
    args=parser.parse_args()
    p=Parameters(duration_min=args.duration_min,dt_min=args.dt_min,
                 sample_every_min=args.sample_min)
    path=load_author_h5(args.h5,smc_index=args.smc_index,leg=args.leg,
                        fork_side=args.fork_side,n_parent_beads=args.n_beads,
                        genome_kb=args.genome_kb,time_zero_min=args.start_min,
                        duration_min=p.duration_min,max_step_speed_kb_min=args.max_step_speed)
    t=simulate(p,head_path=path)
    obs=observe(t,p,GeometryParameters())
    result={
        "source_file":str(args.h5),"smc_index":args.smc_index,
        "leg":args.leg,"fork_side":args.fork_side,
        "n_parent_beads":args.n_beads,"genome_kb":args.genome_kb,
        "time_zero_min":args.start_min,
        "note":"one observed parental slot path; hidden detach/rebind unknown; not 3D MD",
        "binding_episode_identity":"not_emitted_by_upstream",
        "max_ledger_error_turns":float(max(abs(t.ledger_error_turns))),
        "times_min":t.time_min.tolist(),
        "head_distance_ahead_fork_kb":t.smc_head_kb.tolist(),
        "mean_extension_near_minus_far_pp":obs.near_minus_far_pp.tolist(),
    }
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(f"Wrote {args.output}; maximum turn-ledger error {result['max_ledger_error_turns']:.2e}")


if __name__=="__main__":
    main()
