"""Independent time/space refinements and declared source/feedback grid.

Intermediate numerical records are cached with code hashes so interrupted
local execution can resume without silently mixing different code versions.
"""
from dataclasses import replace
from pathlib import Path
import argparse, hashlib, json, csv
from kinetics import Parameters, periodic, metrics, ROOT


def run(group='all'):
    out=ROOT/'results';cache=out/'control_cache';cache.mkdir(parents=True,exist_ok=True)
    digest=hashlib.sha256((ROOT/'kinetics.py').read_bytes()).hexdigest()
    def calculate(label,p):
        target=cache/(label+'.json')
        if target.exists():
            old=json.loads(target.read_text())
            if old.get('model_sha256')==digest:return old['metrics']
        m=metrics(periodic(p));target.write_text(json.dumps(dict(model_sha256=digest,metrics=m),indent=2)+'\n')
        return m
    if group in ('refinement','all'):
        rows=[]
        specs=[('coarse_time',80,.2),('base',80,.025),('time_half',80,.0125),('time_quarter',80,.00625),
               ('space_half',160,.025),('space_quarter',320,.025),('space_quarter_time_half',320,.0125)]
        for label,n,dt in specs:
            m=calculate(label,replace(Parameters(),cells=n,dt_min=dt));series=m.pop('profiles')
            for z in series:
                if z['time_min'] in (30,45,60):rows.append(dict(case=label,cells=n,dt=dt,**m,**z))
            with (out/'kinetic_refinement.csv').open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
            print(label,[(x['time_min'],x['occupancy_contrast_pp']) for x in rows if x['case']==label],flush=True)
    if group in ('scan','all'):
        rows=[]
        for gain in (0.,3.,6.):
            for feedback in (0.,.4,.8):
                label=f'gain{gain}_feedback{feedback}';p=replace(Parameters(),affinity_gain=gain,feedback=feedback)
                m=calculate(label,p);series=m.pop('profiles');z=next(v for v in series if v['time_min']==45.)
                rows.append(dict(affinity_gain=gain,feedback=feedback,**m,**z))
                with (out/'kinetic_sensitivity.csv').open('w',newline='') as f:
                    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
                print(label,z['occupancy_contrast_pp'],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--group',choices=['all','refinement','scan'],default='all');args=p.parse_args();run(args.group)
