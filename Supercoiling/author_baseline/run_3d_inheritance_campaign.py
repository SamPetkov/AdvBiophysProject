"""Bounded four-lineage inherited-SMC CPU comparison plus schedule sensitivity.

The first speed pilot can be reused by exact hash-checked copying. This does
not select on its measured distances. All comparisons are descriptive.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    temporary = path.with_suffix('.partial.json')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--pilot',type=Path)
    p.add_argument('--max-seconds',type=float,default=600)
    a=p.parse_args()
    if a.output.exists() or not 0<a.max_seconds<=600:
        raise ValueError('Require a fresh directory and at most 600 seconds')
    out=a.output.resolve();out.mkdir(parents=True)
    runner=Path(__file__).with_name('run_3d_inheritance_control.py')
    archive=out/'source_snapshot';archive.mkdir()
    shutil.copy2(runner,archive/runner.name)
    shutil.copy2(__file__,archive/Path(__file__).name)
    source=Path(__file__).parent/'upstream'
    for name in ['forces.py','src/bacterial_species.py','src/simulations_3D/replicating_smcs_edit_springs.py']:
        q=archive/'author'/name;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(source/name,q)
    inputs=ROOT/'compute/procida/results/20261109/inheritance'
    input_receipt=inputs/'three_d_input_receipt.json'
    shutil.copy2(input_receipt,out/'input_reference_receipt.json')
    plan=[(l,g,20) for l in range(1,5) for g in [1,21]]+[(1,g,100) for g in [1,21]]
    receipt=dict(schema_version=1,status='running',generated_utc=datetime.now(timezone.utc).isoformat(),
        plan=[dict(lineage=l,generation=g,steps_per_sample=s) for l,g,s in plan],
        selection='Four previously preselected native lineages, generations 1 and 21; all 20-step runs and lineage-1 100-step sensitivity. No outcome-based selection.',
        interpretation='Original chromosome forces; fresh 3D initial configurations, inherited 1D SMC inputs. Reduced polymer relaxation per nominal clock tick. Not equilibrium or biologically calibrated dynamics.',
        max_wall_seconds=a.max_seconds,cpu_threads_per_run=2,concurrent_runs=1,
        run_wrapper_sha256=digest(runner),campaign_wrapper_sha256=digest(__file__),runs=[])
    write_json(out/'receipt.json',receipt)
    started=time.perf_counter()
    for lineage,generation,steps in plan:
        if digest(runner)!=receipt['run_wrapper_sha256']:
            raise ValueError('Runner changed after campaign declaration')
        name=f'lineage_{lineage:02d}_generation_{generation:02d}_steps_{steps:04d}'
        dest=out/name
        seed=202611100+lineage
        reused=False
        if a.pilot and (lineage,generation,steps)==(1,1,20):
            pilot=json.loads((a.pilot/'receipt.json').read_text())
            if (pilot['status']!='completed_accelerated_schedule_execution_control' or
                pilot['wrapper_sha256']!=digest(runner) or pilot['seed']!=seed or
                pilot['input_frames']!=62 or pilot['steps_per_sample']!=20 or
                pilot['save_every']!=5 or pilot['frames_npz_sha256']!=digest(a.pilot/'frames.npz')):
                raise ValueError('Pilot reuse mismatch')
            dest.mkdir()
            for filename in ['receipt.json','frames.npz']:
                shutil.copy2(a.pilot/filename,dest/filename)
            reused=True
        else:
            remaining=a.max_seconds-(time.perf_counter()-started)
            if remaining<1:
                receipt['status']='wall_cap_reached';break
            command=[sys.executable,str(runner),'--input-npz',str(inputs/'inheritance_results'/f'lineage_{lineage:02d}'/f'generation_{generation:02d}.npz'),
                '--input-receipt',str(input_receipt),'--lineage',str(lineage),'--generation',str(generation),
                '--seed',str(seed),'--input-frames','62','--steps-per-sample',str(steps),
                '--save-every','5','--threads','2','--output',str(dest)]
            try:
                with (out/(name+'.log')).open('w') as log:
                    process=subprocess.run(command,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,
                                           timeout=min(180,remaining))
                if process.returncode:
                    receipt.update(status='child_failed',failed_run=name,returncode=process.returncode)
                    break
            except subprocess.TimeoutExpired:
                receipt.update(status='wall_cap_reached',interrupted_run=name)
                break
        r=json.loads((dest/'receipt.json').read_text())
        if r['status']!='completed_accelerated_schedule_execution_control':
            raise ValueError('Child did not complete')
        row=dict(condition=f'generation_{generation:02d}',lineage=lineage,seed=seed,
                 steps_per_sample=steps,npz=name+'/frames.npz',receipt=name+'/receipt.json',
                 npz_sha256=digest(dest/'frames.npz'),receipt_sha256=digest(dest/'receipt.json'),
                 reused_throughput_pilot=reused,wall_seconds=r['wall_seconds'])
        receipt['runs'].append(row)
        receipt['wall_seconds']=time.perf_counter()-started
        write_json(out/'receipt.json',receipt)
        print(json.dumps(row),flush=True)
    if len(receipt['runs'])==len(plan):
        receipt['status']='completed_all_ten_descriptive_controls'
    receipt['wall_seconds']=time.perf_counter()-started
    write_json(out/'receipt.json',receipt)
    print(json.dumps({k:receipt[k] for k in ['status','wall_seconds']}),flush=True)
    if len(receipt['runs'])!=len(plan):
        raise SystemExit(1)


if __name__=='__main__':
    main()
