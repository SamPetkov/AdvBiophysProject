"""Authenticate a recorded end-chunk replay and measure bounded extension cost.

No new retained Markov-chain samples are generated: replay the last saved
chunk from its authenticated starting frame with the original proposal RNG.
This checks cross-platform numerical agreement, not bitwise future paths.
"""
from __future__ import annotations
import argparse
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import sys
import time
import numpy as np
import numba

from analyze_sampling_campaign import verify_campaign, IntegrityError
from extend_sampling_campaign import restore_production_rng
from fast_closed_domain import advance
from run_sampling_campaign import proposals, circle, FIELDS


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    if a.output.exists():raise FileExistsError('Choose a new receipt path')
    old,cases,issues,verified=verify_campaign(a.input,a.input/'source_snapshot')
    if issues or not old.get('all_completed') or not old.get('all_invariants_passed'):
        raise IntegrityError('Probe requires a completed valid parent')
    if old['numpy']!=np.__version__ or old['numba']!=numba.__version__:
        raise IntegrityError('Recorded NumPy/Numba versions are required')
    args=old['parameters']; chunk=args['chunk']
    if len(cases)!=4 or old['vertices']!=[96] or old['conditions']!=['baseline']:
        raise ValueError('This follow-up probes only the four fine-mesh baseline chains')
    tolerances=dict(writhe=1e-10,energy_kbt=1e-8,bending_energy_kbt=1e-8,
                    rg=1e-11,mean_chord_quarter=1e-11,coordinate=1e-11)
    begin=time.perf_counter()
    advance(circle(16),.1,.2,2.,args['radius'],*proposals(np.random.default_rng(1),16,2),
            record_stride=1,max_depth=args['max_depth'])
    compile_seconds=time.perf_counter()-begin
    rows=[]
    for key,case in sorted(cases.items()):
        row=deepcopy(case['receipt']); arrays=case['arrays']; material=row['material']
        if row['production_completed']<2*chunk:raise ValueError('Need two saved chunks')
        row['production_completed']-=chunk
        rng=restore_production_rng(row,args)
        start=time.perf_counter()
        end,draws,counters=advance(arrays['frames'][-2].copy(),material['A'],material['C'],
            material['actual_link']-material['natural_shift'],args['radius'],
            *proposals(rng,row['vertices'],chunk,args['angle_scale']),
            record_stride=args['stride'],max_depth=args['max_depth'])
        elapsed=time.perf_counter()-start
        reference=arrays['draws'][-len(draws):]
        if draws.shape!=reference.shape:raise ValueError('Replay save schedule differs')
        errors={name:float(np.max(np.abs(draws[:,i]-reference[:,i]))) for i,name in enumerate(FIELDS)}
        errors['coordinate']=float(np.max(np.abs(end-arrays['frames'][-1])))
        rows.append(dict(vertices=key[0],condition=key[1],chain=key[2],proposals=chunk,
                         seconds=elapsed,max_absolute_errors=errors,
                         tolerance_pass=all(errors[k]<=tolerances[k] for k in errors),
                         replay_counters=np.asarray(counters).tolist()))
    worst=max(row['seconds']/row['proposals'] for row in rows)
    estimates={str(n):30+2.5*worst*n for n in [400000,200000,100000]}
    selected=next((n for n in [400000,200000,100000] if estimates[str(n)]<=520),None)
    result=dict(generated_utc=datetime.now(timezone.utc).isoformat(),
                parent_receipt_sha256=hashlib.sha256((a.input/'receipt.json').read_bytes()).hexdigest(),
                probe_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                platform=platform.platform(),python=sys.version,numpy=np.__version__,numba=numba.__version__,
                authenticated_files=len(verified),compile_seconds=compile_seconds,
                tolerance_units='L=1; writhe in turns, energies in kBT, coordinates/size in L',
                tolerances=tolerances,replays=rows,all_replays_pass=all(r['tolerance_pass'] for r in rows),
                projected_wall_seconds=estimates,selected_additional_proposals_per_chain=selected,
                cost_rule='30 s startup + 2.5 times worst one-worker replay seconds/proposal; require <=520 s estimate before a 600 s/four-worker cap',
                no_new_retained_samples=True,
                limitation='Cross-platform numerical replay only; archived prefixes remain exact bytes. Future floating-point trajectories are not promised bitwise identical across platforms.')
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
    print(json.dumps(result,indent=2))
    if not result['all_replays_pass'] or selected is None:
        raise SystemExit('Replay/cost gate failed; no extension authorized by this measurement')


if __name__=='__main__':main()
