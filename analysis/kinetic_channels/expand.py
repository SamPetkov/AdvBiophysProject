"""Additional predeclared exchange-scale and fine-grid controls."""
from pathlib import Path
from dataclasses import replace,asdict
import json
from channels import Parameters,base,periodic
from run import write_csv
ROOT=Path(__file__).resolve().parent

def main():
    out=ROOT/'results';out.mkdir(exist_ok=True)
    ref=[]
    for alpha in [0.,1.]:
        for n,dt in [(1280,.0125),(1280,.00625),(2560,.00625)]:
            p=Parameters(fast=True,cells=n,dt_min=dt,alpha=alpha)
            r=periodic(p);assert r['periodic_converged'];z=base.metrics(r)
            a=next(x for x in z['profiles'] if x['time_min']==45.)
            ref.append(dict(alpha=alpha,cells=n,dt_min=dt,contrast_pp=a['occupancy_contrast_pp'],protein_error=r['mass_error'],load_error=r['load_budget_error'],periodic_error=r['periodic_error']))
            print(ref[-1],flush=True);write_csv(out/'fine_refinement.csv',ref)
    scan=[]
    for scale in [.1,1.,10.,100.]:
        for alpha in [0.,1.]:
            p=Parameters(fast=True,cells=320,dt_min=.0125,alpha=alpha,kon=3*scale,koff=.03*scale)
            r=periodic(p);assert r['periodic_converged'];z=base.metrics(r)
            a=next(x for x in z['profiles'] if x['time_min']==45.)
            scan.append(dict(exchange_scale=scale,alpha=alpha,contrast_pp=a['occupancy_contrast_pp'],free=a['free'],periodic_error=r['periodic_error'],protein_error=r['mass_error']))
            print(scan[-1],flush=True);write_csv(out/'exchange_scan.csv',scan)
    nulls={}
    for scale in [.1,1.,10.,100.]:
        p=Parameters(fast=True,cells=320,dt_min=.0125,affinity_gain=0.,kon=3*scale,koff=.03*scale)
        r=periodic(p);assert r['periodic_converged']
        nulls[scale]=next(x for x in base.metrics(r)['profiles'] if x['time_min']==45.)['occupancy_contrast_pp']
    for row in scan:
        row['no_recognition_contrast_pp']=nulls[row['exchange_scale']]
        row['increment_over_no_recognition_pp']=row['contrast_pp']-row['no_recognition_contrast_pp']
    write_csv(out/'exchange_scan.csv',scan)
    baseline=periodic(Parameters(fast=True,cells=160,dt_min=.0125,affinity_gain=0.))
    s=next(x for x in baseline['snapshots'] if x['time_after_initiation']==45.)
    write_csv(out/'no_recognition_45min.csv',[dict(x_kb=x,occupancy=s['occupancy'][i],load=s['load'][i]) for i,x in enumerate(s['x_kb'])])
    summary=json.loads((out/'summary.json').read_text());summary.update(fine_refinements=ref,exchange_scan=scan)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')

if __name__=='__main__': main()
