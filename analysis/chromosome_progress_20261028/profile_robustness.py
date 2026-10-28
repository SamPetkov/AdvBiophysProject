"""Expanded averaging/registration sensitivity on recovered chromosome profiles.

This is a descriptive specification analysis, NOT a test on independent cells.
It tightens the old boundary mask: full 40-kb segments must remain ahead of
BOTH nominal and shifted forks. No paper values are modified.
"""
from __future__ import annotations
from pathlib import Path
import csv, hashlib, itertools, json
import numpy as np

ROOT=Path(__file__).resolve().parent
INPUT=ROOT.parent/'chromosome_profile_audit/inputs/fork_profiles.csv'
EXPECTED='68ca5ccb92afdff63f71328e6b7b40d4332d8fbd529d08a0be02e66318b1f0c8'
D=np.arange(0,401,10)

def load(path=INPUT):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=EXPECTED:
        raise ValueError('Input bytes differ from retained source export')
    with path.open() as f: rows=list(csv.DictReader(f))
    for r in rows:
        for k in r:
            if k!='arm': r[k]=float(r[k])
    return rows

def measure(row,near=(30,100),far=(200,300),shift=0):
    if any(x%10 for x in (*near,*far,shift)) or not 0<near[0]<=near[1]<far[0]<=far[1]:
        raise ValueError('Ordered separated 10-kb bands required')
    half=5*(row['left_fork_bin']-row['right_fork_bin'])
    out=dict(time_min=int(row['time_min']),arm=row['arm'],near_low=near[0],near_high=near[1],
             far_low=far[0],far_high=far[1],shift_kb=shift,contrast_pp=None)
    if near[0]<=20 or near[0]+shift<=20:
        return dict(out,status='excluded_segment_touches_nominal_or_shifted_fork')
    if far[1]+shift+20>=half:
        return dict(out,status='excluded_insufficient_unreplicated_length')
    if near[0]+shift<D[0] or far[1]+shift>D[-1]:
        return dict(out,status='excluded_missing_saved_profile')
    e=np.array([row[f'd{x:03d}'] for x in D])
    a=e[(D>=near[0]+shift)&(D<=near[1]+shift)].mean()
    b=e[(D>=far[0]+shift)&(D<=far[1]+shift)].mean()
    return dict(out,status='included',near_mean=float(a),far_mean=float(b),contrast_pp=float(100*(a-b)))

def run(out=ROOT/'results'):
    rows=load(); grid=[]
    for r in rows:
        for lo,hi,fl,fh,shift in itertools.product((30,40,50,60),(80,100,120,140),(160,180,200,220,240),(280,300,320,350),(-20,-10,0,10,20)):
            grid.append(measure(r,(lo,hi),(fl,fh),shift))
    by=[]
    for r in rows:
        matches=[v for v in grid if v['time_min']==r['time_min'] and v['arm']==r['arm']]
        valid=[v['contrast_pp'] for v in matches if v['status']=='included']
        by.append(dict(time_min=int(r['time_min']),arm=r['arm'],evaluated=len(matches),included=len(valid),negative=sum(v<0 for v in valid),
                       minimum_pp=min(valid) if valid else None,maximum_pp=max(valid) if valid else None,
                       median_pp=float(np.median(valid)) if valid else None))
    core=[v for v in grid if v['time_min'] in (30,45,60) and v['status']=='included']
    nominal=[measure(r) for r in rows]
    old_shift=[measure(r,shift=s) for r in rows if r['time_min'] in (30,45,60) for s in (-20,-10,0,10,20)]
    summary=dict(date='2026-10-28',source='recovered inferred means, not raw Hi-C',input_sha256=EXPECTED,
                 statistic='40-kb segment distance change; genomic averaging bands varied separately',
                 total_choices=len(grid),core_valid=len(core),core_negative=sum(v['contrast_pp']<0 for v in core),
                 core_nonnegative=sum(v['contrast_pp']>=0 for v in core),nominal=nominal,by_profile=by,
                 previous_registration_choices=30,previous_choices_excluded_by_stricter_mask=sum(v['status']!='included' for v in old_shift),
                 previous_choices_retained_negative=sum(v['status']=='included' and v['contrast_pp']<0 for v in old_shift),
                 caveat='Exploratory specification grid, not a probability, CI, independent-replicate count, or confirmatory test.')
    out.mkdir(exist_ok=True,parents=True)
    fields=['time_min','arm','near_low','near_high','far_low','far_high','shift_kb','status','near_mean','far_mean','contrast_pp']
    with (out/'window_sensitivity.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(grid)
    (out/'window_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary

if __name__=='__main__': print(json.dumps(run(),indent=2))
