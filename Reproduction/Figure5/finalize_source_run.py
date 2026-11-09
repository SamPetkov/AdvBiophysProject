"""Authenticate a completed single original 80-minute source schedule.

Preserves the raw runner receipt and explicitly corrects its conservative
short-run template. Never promotes one realization to production validation.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import h5py
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from analyze_new_3d import frames_from_hdf5


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--input-1d',type=Path,default=ROOT/'.cache/baseline1d_20261109/source_run_1d.h5');a=parser.parse_args()
    folder=a.input.resolve();out=ROOT/'Reproduction/Figure5/results/20261109'
    receipt=out/(folder.name+'_receipt.json');raw_copy=out/(folder.name+'_raw_runner_receipt.json')
    if not (folder/'sim_done.txt').exists() or not receipt.exists():raise ValueError('Source has not completed with its receipt')
    if not raw_copy.exists():raw_copy.write_bytes(receipt.read_bytes())
    r=json.loads(raw_copy.read_text());frames=frames_from_hdf5(folder)
    if r['frames']!=4800 or r['save_every']!=60 or len(frames)!=80:raise ValueError('Unexpected source schedule/frame count')
    if [int(f['block']) for f in frames]!=list(range(80)):raise ValueError('Source block IDs are not contiguous')
    if not all(np.isfinite(f['pos']).all() and np.isfinite([f['kineticEnergy'],f['potentialEnergy']]).all() for f in frames):raise ValueError('Invalid saved state')
    if digest(a.input_1d)!=r['input_sha256']:raise ValueError('1D input changed')
    with h5py.File(a.input_1d) as f:arrays={name:f[name][:] for name in ['l_sites','r_sites','forks','ts']}
    export=out/'source_input_1d.npz';np.savez_compressed(export,**arrays)
    launched=ROOT/'.cache'/(folder.name+'.launched_runner.py')
    if launched.exists():
        snapshot=out/'launched_persistence_runner.py.txt';snapshot.write_bytes(launched.read_bytes())
        r['launched_runner_snapshot']=dict(path=snapshot.relative_to(ROOT).as_posix(),sha256=digest(snapshot),scope='Archival source snapshot, not a runnable path-dependent entry point')
    r['raw_runner_status']=r['status'];r['raw_runner_receipt_sha256']=digest(raw_copy)
    r['status']='completed_single_80min_source_schedule_not_production_Figure5'
    r['saved_configurations']=80;r['nominal_saved_time_min_range']=[2/60,4742/60]
    r['nominal_schedule_last_update_min']=4799/60
    r['completion_marker']=True
    r['metadata_correction']='Raw running script used a short-run receipt template and mislabelled Simulation.step in progress.json. Counts/times here come from authenticated HDF5 blocks and the original schedule. No force/integrator or saved coordinate was changed.'
    r['limitations']=['One realization, first 1D generation without the published 20-generation inheritance warm-up','No production ensemble, uncertainty, equilibrium or numerical-convergence claim','Soft source excluded volume allows crossings; no DNA twist/writhe or GapR law','Source default 50-nm length and nominal clock not independently matched to the supplied supplement calibration','Automatic source RNG seeds; not a bitwise stochastic replay claim','No zero-time saved ensemble; no relative-distance fit from this single run','Last checkpoint is at the final saved configuration, before the last unsaved source updates']
    r['compact_1d_input']=dict(path=export.relative_to(ROOT).as_posix(),sha256=digest(export),array_sha256={name:hashlib.sha256(value.tobytes()).hexdigest() for name,value in arrays.items()},
                               scope='Exact input array values/dtypes retained; reconstructed HDF5 container bytes need not match the original container hash')
    r['raw_hdf5_files']=[dict(name=p.name,bytes=p.stat().st_size,sha256=digest(p)) for p in sorted(folder.glob('blocks*.h5'))]
    r['linear_200_trajectory_cost_estimate_days']=r['wall_seconds']*200/86400
    r['cost_estimate_scope']='Single-run linear extrapolation on this hardware, excluding additional controls/convergence/overheads; production not launched'
    receipt.write_text(json.dumps(r,indent=2)+'\n',encoding='utf-8',newline='\n')
    # The legacy progress record is retained. This separate derived record
    # cannot be mistaken for values emitted by the running process.
    (folder/'progress_corrected.json').write_text(json.dumps(dict(saved_configurations=80,nominal_saved_time_min=4742/60,source_schedule_complete=True,correction=r['metadata_correction']),indent=2)+'\n',encoding='utf-8',newline='\n')
    print(json.dumps({k:r[k] for k in ['status','saved_configurations','wall_seconds','linear_200_trajectory_cost_estimate_days']},indent=2))

if __name__=='__main__':main()
