"""Declared finite sensitivity scan; no search for a Harju fit."""
from pathlib import Path
from dataclasses import replace
import csv,json,time
import numpy as np
from localisation import Network,drive,mechanical_profile,band_statistics
ROOT=Path(__file__).resolve().parent

def write(name,rows):
    with (ROOT/'results'/name).open('w') as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)

def main():
    start=time.perf_counter();(ROOT/'results').mkdir(exist_ok=True)
    rows=[]
    for width in [.025,.05,.10]:
      for mobile in [.25,.5,1.]:
       for bias in [0.,.5,1.,2.,4.]:
        d,p=mechanical_profile(width=width,bias=bias,mobile=mobile)
        mass0=np.dot(d['multiplicity'],d['baseline']);mass1=np.dot(d['multiplicity'],d['recruited'])
        rows.append(dict(width_arm_fraction=width,mobile_fraction=mobile,log_preference=bias,
            relative_mass_error=float(abs(mass1-mass0)/mass0),**band_statistics(p)))
    write('scan.csv',rows)
    # Declared example, not selected by fit to any structural data.
    settings=dict(width=.05,bias=2.,mobile=.5)
    d,p=mechanical_profile(**settings)
    write('example_profiles.csv',[dict(arm_fraction=float(x),baseline=float(b),recruited=float(e)) for x,b,e in zip(p['x'],p['before'],p['after'])])
    write('example_protein.csv',[dict(arm_fraction=float(x),baseline_per_copy=float(b),recruited_per_copy=float(e),copy_number=int(m),preference=float(a)) for x,b,e,m,a in zip(d['x'],d['baseline'],d['recruited'],d['multiplicity'],d['preference'])])
    controls=[]
    for label,args in [('no_recruitment',dict(width=.05,bias=0.,mobile=.5)),('immobile_pool',dict(width=.05,bias=2.,mobile=0.)),('uniform_preference',dict(width=.05,bias=2.,mobile=.5,capture='uniform')),('local_recruitment',settings)]:
        _,p1=mechanical_profile(**args);controls.append(dict(case=label,**band_statistics(p1)))
    write('controls.csv',controls)
    ref=[];last=None
    p0=Network(bridge_strength=.03)
    for factor in [1,2,4]:
        pp=replace(p0,n=80*factor+1,backbone=p0.backbone*factor,radial=p0.radial/factor,axial=p0.axial/factor,bridge_span=p0.bridge_span*factor,bridge_stride=p0.bridge_stride*factor)
        _,pr=mechanical_profile(pp,**settings,cells=1600,halfwidth=4*factor)
        keep=(np.rint(pr['x']*80*factor).astype(int)%factor)==0
        pr={k:v[keep] for k,v in pr.items()}
        diff=None if last is None else float(np.max(np.abs(pr['after']-last)))
        ref.append(dict(nodes=pp.n,max_profile_change=diff,**band_statistics(pr)))
        last=pr['after']
    write('refinement.csv',ref)
    # Allocation-grid convergence, at fixed network and measurement locations.
    allocation=[];last=None
    for cells in [800,1600,3200]:
        _,pp=mechanical_profile(**settings,cells=cells)
        diff=None if last is None else float(np.max(np.abs(pp['after']-last)))
        allocation.append(dict(cells=cells,max_profile_change=diff,**band_statistics(pp)))
        last=pp['after']
    write('allocation_refinement.csv',allocation)
    active=[r for r in rows if r['log_preference']>0]
    summary=dict(scope='Quasi-static conservative redistribution sensitivity; not kinetic supercoiling or a fit',
        scan_cases=len(rows),nonzero_bias_cases=len(active),
        sign_pattern_cases=sum(r['behind']>0 and r['ahead']<0 for r in rows),
        localised_sign_pattern_cases=sum(r['behind']>0 and r['ahead']<0 and r['localisation_contrast']<0 for r in active),
        max_relative_mass_error=max(r['relative_mass_error'] for r in rows),
        example_settings=settings,controls=controls,network_refinement=ref,allocation_refinement=allocation,
        limitations=['Preference profile is hypothesised, not inferred','No explicit twist/writhe or kinetic coupling','No excluded volume; fixed one-arm geometry','No Harju structural fit; reduced units and unknown time calibration'],elapsed_seconds=time.perf_counter()-start)
    (ROOT/'results'/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
