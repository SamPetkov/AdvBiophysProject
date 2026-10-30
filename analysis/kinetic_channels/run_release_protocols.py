"""Execute a declared finite-pool/protocol comparison; no biological data fitted."""
from pathlib import Path
from dataclasses import replace
import csv,json,platform,hashlib
import numpy as np
import scipy
from release_protocols import Experiment, simulate

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'/'release_protocols_20261030'

def save_csv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    OUT.mkdir(exist_ok=True,parents=True)
    p=Experiment();t=np.unique(np.r_[np.linspace(0,40,401),4.])
    trace=[];results=[];errors=[]
    for protocol in ['affinity_reset','protein_washout','combined_reset','affinity_decay','sustained']:
        runs=[simulate(p,alpha,protocol,t) for alpha in (0.,.5,1.)]
        for r in runs:
            errors.append(r['max_relative_budget_error'])
            for i,x in enumerate(t):
                trace.append(dict(protocol=protocol,alpha=r['alpha'],time_min=x,
                    target_occupancy=r['occupancy'][i,0],free=r['free'][i],exported=r['exported'][i]))
        a,b=runs[0],runs[-1];d=np.abs(a['occupancy'][:,0]-b['occupancy'][:,0]);i=np.argmax(d)
        results.append(dict(protocol=protocol,rise_max_difference_pp=float(100*d[t<=4].max()),
            full_max_difference_pp=float(100*d[i]),time_of_grid_max_min=float(t[i]),
            shared_target_occupancy_at_switch=float(b['switch_before'][0]),
            end_occupancy_alpha0=float(a['occupancy'][-1,0]),end_occupancy_alpha1=float(b['occupancy'][-1,0])))
    save_csv(OUT/'protocol_traces.csv',trace);save_csv(OUT/'protocol_summary.csv',results)
    heterogeneity=[]
    for fraction in (.05,.25,.5,1.):
        for ratio in (.1,.3,1.,3.,10.):
            pp=replace(p,target_fraction=fraction,free_to_bound=ratio)
            a=simulate(pp,0.,'sustained',t);b=simulate(pp,1.,'sustained',t)
            diff=100*np.abs(a['occupancy'][:,0]-b['occupancy'][:,0]);on=t<=4
            errors.extend([a['max_relative_budget_error'],b['max_relative_budget_error']])
            heterogeneity.append(dict(target_fraction=fraction,free_to_bound=ratio,
                rise_max_difference_pp=float(diff[on].max()),
                end_of_rise_alpha0=float(a['occupancy'][on,0][-1]),
                end_of_rise_alpha1=float(b['occupancy'][on,0][-1])))
    save_csv(OUT/'heterogeneous_background.csv',heterogeneity)
    independent=[]
    for protocol in ['affinity_reset','protein_washout','combined_reset','affinity_decay']:
        for alpha in (0.,1.):
            pp=replace(p,target_fraction=.25)
            a=simulate(pp,alpha,protocol,t);b=simulate(pp,alpha,protocol,t,method='Radau',rtol=2e-11,atol=2e-13)
            independent.append(dict(protocol=protocol,alpha=alpha,
                max_occupancy_difference=float(np.max(np.abs(a['occupancy']-b['occupancy'])))))
    save_csv(OUT/'independent_integrator.csv',independent)
    decay=[]
    for tau in (.1,1.,2.,10.,100.):
        pp=replace(p,affinity_decay_min=tau)
        a=simulate(pp,0.,'affinity_decay',t);b=simulate(pp,1.,'affinity_decay',t)
        d=100*np.abs(a['occupancy'][:,0]-b['occupancy'][:,0]);i=int(np.argmax(d))
        decay.append(dict(affinity_decay_min=tau,max_difference_pp=float(d[i]),time_min=float(t[i])))
    save_csv(OUT/'affinity_decay_control.csv',decay)
    summary=dict(baseline_commit='005622e9a78e0a749899d2949700ba6eec167d6a',
        scope='Synthetic finite-pool measurement design; NOT chromosome distances or measured GapR rates',
        parameters=asdict_safe(p),protocol_comparisons=results,
        heterogeneity_cases=len(heterogeneity),independent_integrator_cases=len(independent),
        affinity_decay_cases=len(decay),max_relative_budget_error=max(errors),
        max_integrator_difference=max(x['max_occupancy_difference'] for x in independent),
        common_state_identifiability='Uniform affinity plateau only; heterogeneous background can break exact equivalence',
        plotted_washout='Ideal continuous sink at unchanged affinity; not a reproduction of Wei assay',
        source_protein_units='Normalized to total site capacity; volume=1; no molecular concentration calibration')
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2));return summary

def asdict_safe(p):
    from dataclasses import asdict
    return asdict(p)

if __name__=='__main__':main()
