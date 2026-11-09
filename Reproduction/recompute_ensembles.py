"""Recompute local/global statistics from the complete deposited text ensemble.

Python translation of pinned preprocess_ME_data.jl and statistics_functions.jl.
No MaxEnt inference is rerun. Exact source-summary agreement is an acceptance
test of this translation and this deposited ensemble, not biological validation.
"""
from __future__ import annotations
from pathlib import Path
import argparse
from datetime import datetime,timezone
import hashlib
import io
import json
import re
import tarfile
import time
import h5py
import numpy as np
from source_inputs import ROOT,load_manifest

TIMES=[0,10,30,45,60,75]
MODELS=['Full_MaxEnt_correct_oridist','Hic_only','Ori_only']

def reorient(r,l,ori,n):
    # Input arrays: sample, genomic bin, xyz. ori is zero based here.
    ter=(int(np.floor((ori+1)+405/2))-1)%405
    swap=np.abs(r[:,ori,2]-r[:,ter,2])<np.abs(l[:,ori,2]-r[:,ter,2])
    indices=np.arange(ori-n,ori+n+1)%405
    for k in np.flatnonzero(swap):
        temp=r[k,indices].copy();r[k,indices]=l[k,indices];l[k,indices]=temp
    flip=r[:,ori,2]>r[:,ter,2]
    r[flip,:,2]*=-1;l[flip,:,2]*=-1
    return np.roll(r,-ori,axis=1),np.roll(l,-ori,axis=1)

def calculate(r,l,n):
    samples=len(r);fork=np.array([n+1,405-n]) # authors' one-based boundaries
    local=np.empty((6,810));pos=np.concatenate([r,l],axis=1).astype(float)
    for d in range(1,7):
        first=np.linalg.norm(np.roll(r,-d,axis=1)-np.roll(r,d,axis=1),axis=2)
        second=first.copy()
        own=np.linalg.norm(np.roll(l,-d,axis=1)-np.roll(l,d,axis=1),axis=2)
        second[:,:max(0,fork[0]-d)]=own[:,:max(0,fork[0]-d)]
        second[:,min(405,fork[1]+d):]=own[:,min(405,fork[1]+d):]
        local[d-1]=np.concatenate([first,second],axis=1).mean(axis=0)
    zs=pos[:,:,2].copy();zs[:,405+fork[0]:405+fork[1]-1]=zs[:,fork[0]:fork[1]-1]
    radial=np.linalg.norm(pos[:,:,:2],axis=2)
    radial[:,405:]=radial[:,:405]
    ids=np.r_[np.arange(max(1,fork[0]-1)),np.arange(min(405,fork[1]),405)]
    radial[:,405+ids]=np.linalg.norm(l[:,ids,:2],axis=2)
    sister=np.linalg.norm(r-l,axis=2).astype(float)
    sister[:,fork[0]:fork[1]-1]=np.nan
    repl=np.r_[np.arange(fork[0]-1),np.arange(fork[1],405)]
    if len(repl):
        z1=r[:,repl,2];z2=l[:,repl,2]
        segregated=np.maximum(((z1<0).sum(1)+(z2>0).sum(1))/len(repl)-1,
                             ((z2<0).sum(1)+(z1>0).sum(1))/len(repl)-1)
    else:segregated=np.zeros(samples)
    return dict(mean_local_extensions_different_n=local,mean_zs=zs.mean(0),
                mean_radial_pos=radial.mean(0),mean_sister_distances=sister.mean(0),
                mean_seg_frac=segregated.mean(),mean_forks=fork,num_samps=samples)

def process(group,pairs,params,manifest,out):
    model,folder=group; t=int(folder.rsplit('_',1)[1])
    if model not in MODELS or t not in TIMES:raise ValueError(group)
    match=re.search(r'oriC:\s*(\d+)',params);ori_raw=int(match[1])
    n_raw=int(re.search(r'lin_lengths:\s*(\d+)',params)[1]);n=n_raw//4;ori=ori_raw//4
    if ori_raw%4 or n_raw%4:raise ValueError('Nonintegral source downsampling')
    keys=sorted(pairs)
    if any('r' not in pairs[k] or (t and 'l' not in pairs[k]) for k in keys):raise ValueError('Unpaired configuration')
    r=np.stack([pairs[k]['r'] for k in keys]);l=np.stack([pairs[k]['l'] if t else pairs[k]['r'] for k in keys])
    if t:r,l=reorient(r,l,ori,n)
    else:r=np.roll(r,-ori,axis=1);l=r.copy()
    cache=ROOT/'.cache/reoriented';cache.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(cache/f'{model}_{t}.npz',ring=r,linear=l,n=n,keys=np.array(keys))
    computed=calculate(r.astype(float),l.astype(float),n)
    entry=next(e for e in manifest['files'] if e['source_path']==f'Stats/MaxEnt/{model}_fast.h5')
    errors={}
    with h5py.File(ROOT/entry['cache_path']) as f:
        for name,actual in computed.items():
            expected=f[name][:,TIMES.index(t)] if name=='mean_local_extensions_different_n' else f[name][TIMES.index(t)]
            if np.asarray(actual).shape!=np.asarray(expected).shape:raise ValueError((name,np.shape(actual),np.shape(expected)))
            if not np.array_equal(np.isnan(actual),np.isnan(expected)):raise ValueError(('NaN mismatch',name,group))
            errors[name]=float(np.nanmax(np.abs(actual-expected))) if np.any(np.isfinite(expected)) else 0.
    # Persist all six 20..120-kb local means. Units are source lattice units.
    np.savez_compressed(out/f'{model}_{t}.npz',**computed)
    record=dict(model=model,time_min=t,samples=len(keys),source_folder=folder,n=n,ori_raw=ori_raw,
                max_absolute_errors_source_units=errors,all_statistics_within_1e_10=all(e<1e-10 for e in errors.values()))
    print(json.dumps(record),flush=True)
    return record

def main():
    p=argparse.ArgumentParser();p.add_argument('--model',choices=['all',*MODELS],default='all');args=p.parse_args()
    archive=ROOT/'.cache/data/4D-MaxEnt_results.tar.gz'
    receipt=json.loads((ROOT/'Reproduction/results/20261109/maxent_acquisition.json').read_text())
    digest=hashlib.sha256()
    with archive.open('rb') as f:
        while chunk:=f.read(1024**2):digest.update(chunk)
    if digest.hexdigest()!=receipt['hashes']['sha256']:raise ValueError('Archive hash mismatch')
    out=ROOT/'Reproduction/results/20261109/raw_ensembles';out.mkdir(parents=True,exist_ok=True)
    manifest=load_manifest();group=None;pairs={};params='';records=[];ignored_zips=[];start=time.perf_counter()
    with tarfile.open(archive,'r|gz') as tar:
        for member in tar:
            parts=member.name.split('/')
            if not member.isfile() or len(parts)<4 or parts[1] not in MODELS:continue
            if args.model!='all' and parts[1]!=args.model:continue
            newgroup=(parts[1],parts[2])
            if group is not None and newgroup!=group:
                records.append(process(group,pairs,params,manifest,out));pairs={};params=''
            group=newgroup
            if parts[-1]=='sim_params.txt':params=tar.extractfile(member).read().decode();continue
            if '/Configurations/' not in member.name:continue
            if member.name.endswith('.zip'):ignored_zips.append(member.name);continue
            match=re.fullmatch(r'(lin_)?config_(\d+)\.txt',parts[-1])
            if not match:continue
            payload=tar.extractfile(member).read().decode('ascii')
            raw=np.fromstring(payload,sep=' ',dtype=np.float64)
            if raw.size!=1620*3 or not np.all(np.isfinite(raw)) or not np.array_equal(raw,np.rint(raw)):
                raise ValueError(('Expected 1620 finite integer-lattice coordinates',member.name))
            if raw.min()<np.iinfo(np.int16).min or raw.max()>np.iinfo(np.int16).max:
                raise ValueError(('Coordinate exceeds compact storage range',member.name))
            data=raw.reshape(-1,3)[::4].astype(np.int16)
            if data.shape!=(405,3):raise ValueError(('Configuration shape',member.name,data.shape))
            key='/'.join([parts[-2],match[2]])
            role='l' if match[1] else 'r'
            if role in pairs.setdefault(key,{}):raise ValueError('Duplicate direct member')
            pairs[key][role]=data
    if group is not None:records.append(process(group,pairs,params,manifest,out))
    result=dict(generated_utc=datetime.now(timezone.utc).isoformat(),archive_sha256=digest.hexdigest(),
                upstream_commit=manifest['commit'],wall_seconds=time.perf_counter()-start,records=records,
                ignored_zip_backups=ignored_zips,scope='Deposited ensemble postprocessing, not new inference',
                all_passed=all(r['all_statistics_within_1e_10'] for r in records))
    (out/'receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    if not result['all_passed']:raise SystemExit('Source-statistic comparison failed; inspect differences')

if __name__=='__main__':main()
