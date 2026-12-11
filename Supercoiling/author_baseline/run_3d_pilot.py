"""Bounded execution of pinned authors' unchanged 3D polymer routine.

This checks execution and the 40-kb observation operator, not equilibration,
full-cycle Figure 5 reproduction, or an explicit torsional chromosome model.
Run on Linux/WSL with the documented CUDA OpenMM and Polychrom environment.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import importlib.metadata
import json
from pathlib import Path
import subprocess
import sys
import time
import zipfile
import io
import numpy as np
import h5py

ROOT=Path(__file__).resolve().parents[2]
PIN='dc4a0d00986ea15470a25f90b1d5ffd99da72902'

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--frames',type=int,default=62)
    p.add_argument('--steps-per-sample',type=int,default=3500)
    p.add_argument('--save-every',type=int,default=10)
    p.add_argument('--allow-full-cycle',action='store_true',help='One original 4800-frame trajectory; not a production ensemble')
    p.add_argument('--platform',choices=['cuda','CPU'],default='cuda')
    p.add_argument('--output',type=Path,default=ROOT/'.cache/source3d_pilot_20261109')
    a=p.parse_args()
    cap=4800 if a.allow_full_cycle else 602
    if not 3<=a.frames<=cap or not 10<=a.steps_per_sample<=3500 or not 1<=a.save_every<=60:raise ValueError('Declared workload cap exceeded')
    out=a.output.resolve()
    if not out.is_relative_to(ROOT/'.cache') or out.exists():raise ValueError('Require a new output under this repo .cache')
    source=ROOT/'.cache/source3d_pinned';source.mkdir(parents=True,exist_ok=True)
    gitrepo=ROOT/'.cache/loop-extrusion_with_replication'
    archive=zipfile.ZipFile(io.BytesIO(subprocess.check_output(['git','archive','--format=zip',PIN],cwd=gitrepo)))
    source_files=[]
    for info in archive.infolist():
        if info.is_dir() or not info.filename.endswith(('.py','.pyx')):continue
        path=(source/info.filename).resolve()
        if not path.is_relative_to(source):raise ValueError('Unsafe source path')
        path.parent.mkdir(parents=True,exist_ok=True);data=archive.read(info);path.write_bytes(data)
        source_files.append(dict(path=info.filename,sha256=hashlib.sha256(data).hexdigest()))
    inputs=ROOT/'.cache'/('inputs_'+out.name);inputs.mkdir(parents=True,exist_ok=False)
    with h5py.File(a.input,'r') as original,h5py.File(inputs/'simulation_0.h5','x') as target:
        for k in ['l_sites','r_sites','forks','ts']:target[k]=original[k][:a.frames]
        if target['ts'].shape!=(a.frames,):raise ValueError('Insufficient input coverage')
        frame_times=target['ts'][:]
    # The upstream README requires its custom forces.py in Polychrom. Load
    # those exact bytes as that module, leaving the installed package intact.
    import polychrom
    spec=importlib.util.spec_from_file_location('polychrom.forces',source/'forces.py')
    custom=importlib.util.module_from_spec(spec);sys.modules['polychrom.forces']=custom
    spec.loader.exec_module(custom);polychrom.forces=custom
    sys.path.insert(0,str(source))
    from src.bacterial_species import c_crescentus
    import src.simulations_3D.replicating_smcs_edit_springs as upstream
    run_simulation=upstream.run_simulation
    from polychrom.hdf5_format import list_URIs,load_URI
    # Change only persistence: the source buffers the whole trajectory, so
    # an external interruption otherwise loses every saved configuration.
    # Force laws, integrator, source event schedule and RNG calls are intact.
    original_reporter=upstream.HDF5Reporter
    def incremental_reporter(*args,**kwargs):
        kwargs['max_data_length']=1
        return original_reporter(*args,**kwargs)
    upstream.HDF5Reporter=incremental_reporter
    original_block=upstream.Simulation.do_block
    saved_count=0
    def checkpointed_block(sim,*args,**kwargs):
        nonlocal saved_count
        result=original_block(sim,*args,**kwargs)
        saved_count+=1
        checkpoint=sim.context.createCheckpoint()
        temporary=out/'latest_checkpoint.bin.partial'
        temporary.write_bytes(checkpoint);temporary.replace(out/'latest_checkpoint.bin')
        progress=dict(schema_version=2,saved_configurations=saved_count,checkpoint_sha256=hashlib.sha256(checkpoint).hexdigest(),
                      saved_utc=datetime.now(timezone.utc).isoformat(),source_commit=PIN,
                      nominal_source_time_min=(2+a.save_every*(saved_count-1))/60,
                      checkpoint_scope='OpenMM checkpoint only; Python bond-updater reconstruction is additionally required for an exact restart')
        (out/'progress.json').write_text(json.dumps(progress,indent=2)+'\n',encoding='utf-8',newline='\n')
        return result
    upstream.Simulation.do_block=checkpointed_block
    # Original 1620-bead driver values; factor=1 is the unedited mechanics
    # control. One trajectory does not replace the 200-trajectory campaign.
    bacterium=c_crescentus(1620,50.,1200.,100.,.5)
    start=time.perf_counter()
    run_simulation(str(inputs),bacterium,.6,a.steps_per_sample,1.,.5,str(out),a.save_every,
                   GPU_choice=0,F_z=10.,mass=25.,col_rate=.0075,trunc=5.,
                   top_monomer=0,num_tethers=2,decay_l_behind=0,factor_behind=1.,
                   decay_l_ahead=0,factor_ahead=1.,compression_t=5,dt_1D=1/60,
                   platform=a.platform)
    elapsed=time.perf_counter()-start
    snapshots=[]
    for i,uri in enumerate(list_URIs(str(out))):
        frame=load_URI(uri);pos=np.asarray(frame['pos'],float)
        if pos.shape!=(3240,3) or not np.all(np.isfinite(pos)):raise ValueError('Invalid 3D configuration')
        # Copy-0 segments separated by 16*2.5 kb = 40 kb, in source length
        # units. A global average is an execution diagnostic, not a fit.
        distances=np.linalg.norm(np.roll(pos[:1620],-8,axis=0)-np.roll(pos[:1620],8,axis=0),axis=1)*50.
        snapshots.append(dict(index=i,nominal_source_time_min=(2+a.save_every*i)/60,
                              mean_40kb_distance_nm=float(distances.mean()),
                              min_40kb_distance_nm=float(distances.min()),max_40kb_distance_nm=float(distances.max())))
    receipt=dict(generated_utc=datetime.now(timezone.utc).isoformat(),source_commit=PIN,source_files=source_files,
                 status=('completed_single_80min_source_schedule_not_full_Figure5' if a.frames==4800 else 'completed_short_original_3D_execution_control_not_full_Figure5'),
                 input_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest(),frames=a.frames,
                 input_time_min_range=[float(frame_times[0]),float(frame_times[-1])],
                 source_time_convention='Original nominal 1/60-min schedule and preceding-sample lookup, including first-sample fallback; not re-timed to irregular HDF5 timestamps',
                 steps_per_sample=a.steps_per_sample,save_every=a.save_every,source_burnin_steps=500*a.steps_per_sample,
                 monomers_per_copy=1620,copies=2,kb_per_monomer=2.5,monomer_size_nm=50,
                 platform=a.platform,wall_seconds=elapsed,seed=None,
                 limitations=['Single realization; no production statistics or convergence claim','Original source may allow chain crossings; no explicit twist/writhe','Nominal source clock retained; 80 minutes is shorter than nominal 85-minute replication time','No zero-time saved polymer ensemble for relative-distance validation','Automatic source RNG seeds; not a bitwise-replay claim'],
                 packages={n:importlib.metadata.version(n) for n in ['openmm','polychrom','numpy','h5py']},snapshots=snapshots)
    receipt['persistence_instrumentation']='One-frame HDF5 flush and OpenMM checkpoint after each saved frame; no force or integrator change'
    dest=ROOT/'Reproduction/Figure5/results/20261109';dest.mkdir(parents=True,exist_ok=True)
    (dest/(out.name+'_receipt.json')).write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8',newline='\n')
    print(json.dumps({k:v for k,v in receipt.items() if k!='source_files'},indent=2))

if __name__=='__main__':main()
