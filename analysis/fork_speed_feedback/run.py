"""Reproduce every declared analytic grid, PDE refinement and transient control."""
from __future__ import annotations
import csv,json,hashlib,platform,time
from dataclasses import asdict,replace
from pathlib import Path
import numpy as np
import scipy
from model import Parameters,analytic_equilibrium,discrete_equilibrium,simulate,equivalent_profile_parameters
ROOT=Path(__file__).resolve().parent

def save_csv(path,rows):
    with path.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)

def run():
    start=time.perf_counter();out=ROOT/'results';out.mkdir(exist_ok=True)
    defaults=Parameters();scans=[];comparisons=[]
    for motor in ('exponential','hyperbolic'):
        for eta in (0.,.5,1.):
            p=replace(defaults,motor=motor,transfer=eta)
            ref=analytic_equilibrium(p)
            for k in np.logspace(-4,0,81):
                par=replace(p,removal=float(k))
                for mode,v in [('regulated',None),('fixed_baseline_speed',ref['speed'])]:
                    a=analytic_equilibrium(par,fixed_speed=v)
                    scans.append(dict(motor=motor,transfer=eta,removal=k,mode=mode,**a))
            for multiplier in (1.,.1,0.):
                par=replace(p,removal=defaults.removal*multiplier)
                if multiplier==0 and eta==0:continue
                for mode,v in [('regulated',None),('fixed_baseline_speed',ref['speed'])]:
                    a=analytic_equilibrium(par,fixed_speed=v)
                    comparisons.append(dict(motor=motor,transfer=eta,removal_multiplier=multiplier,
                                            mode=mode,**a))
    save_csv(out/'steady_scan.csv',scans);save_csv(out/'matched_inhibition.csv',comparisons)
    refinements=[]
    for motor in ('exponential','hyperbolic'):
        for eta in (0.,1.):
            for k in (.1,.01):
                p=replace(defaults,motor=motor,transfer=eta,removal=k)
                a=analytic_equilibrium(p);L=20*a['length_kb']
                for n in (128,256,512,1024):
                    x,w,u,v=discrete_equilibrium(p,L,n)
                    truth=a['boundary_load']*np.exp(-x/a['length_kb'])
                    refinements.append(dict(motor=motor,transfer=eta,removal=k,intervals=n,
                        domain_kb=L,speed=v,boundary_load=u[0],
                        relative_speed_error=abs(v/a['speed']-1),
                        relative_boundary_error=abs(u[0]/a['boundary_load']-1),
                        relative_profile_sup_error=np.max(abs(u-truth))/a['boundary_load'],
                        relative_inventory_error=abs(np.dot(w,u)/a['inventory']-1)))
    save_csv(out/'spatial_refinement.csv',refinements)
    truncation=[]
    for eta in (0.,1.):
        p=replace(defaults,transfer=eta,removal=.01);a=analytic_equilibrium(p)
        # Keep grid spacing ell/32 fixed while changing far boundary.
        for lengths in (6,10,16,24):
            x,w,u,v=discrete_equilibrium(p,lengths*a['length_kb'],32*lengths)
            truncation.append(dict(transfer=eta,lengths=lengths,speed=v,boundary_load=u[0],
                                  inventory=np.dot(w,u)))
    save_csv(out/'domain_control.csv',truncation)
    traces=[];trans_summary=[]
    for eta in (0.,1.):
        base=replace(defaults,transfer=eta)
        for n in (128,256,512):
            L=4000.;x,w,initial,v_ref=discrete_equilibrium(base,L,n)
            for multiplier in (.1,0.):
                after=replace(base,removal=base.removal*multiplier)
                for mode in ('regulated','fixed_baseline_speed'):
                    s=simulate(after,np.linspace(0,120,241),L,n,initial=initial,
                               fixed_speed=None if mode=='regulated' else v_ref)
                    item=dict(transfer=eta,intervals=n,removal_multiplier=multiplier,mode=mode,
                              final_speed=s['speed'][-1],final_load=s['u'][-1,0],
                              final_inventory=s['inventory'][-1],distance=s['distance'][-1],
                              injected=s['injected'][-1],transferred=s['transferred'][-1],
                              removed=s['removed'][-1],
                              max_budget_residual=np.max(abs(s['budget_residual'])),
                              relative_budget_residual=np.max(abs(s['budget_residual']))/
                                max(1,s['inventory'][0]+s['injected'][-1]))
                    trans_summary.append(item)
                    if n==512:
                        for j,t in enumerate(s['t']):
                            traces.append(dict(transfer=eta,removal_multiplier=multiplier,mode=mode,
                                time_min=t,speed=s['speed'][j],load=s['u'][j,0],
                                inventory=s['inventory'][j],distance=s['distance'][j],
                                injected=s['injected'][j],transferred=s['transferred'][j],
                                removed=s['removed'][j],budget_residual=s['budget_residual'][j]))
    save_csv(out/'transient_summary.csv',trans_summary);save_csv(out/'transient_traces.csv',traces)
    checks=[]
    p=replace(defaults,transfer=.5,removal=.025)
    t=np.linspace(0,30,121)
    for n in (64,128):
        a=simulate(p,t,1600.,n,method='BDF',rtol=1e-10,atol=1e-12)
        b=simulate(p,t,1600.,n,method='Radau',rtol=1e-11,atol=1e-13)
        checks.append(dict(intervals=n,maximum_profile_difference=np.max(abs(a['u']-b['u'])),
                           maximum_speed_difference=np.max(abs(a['speed']-b['speed']))))
    save_csv(out/'independent_integrators.csv',checks)
    equivalent=[]
    for eta in (0.,.25,.5,.75,1.):
        p=equivalent_profile_parameters(defaults,eta)
        equivalent.append(dict(diffusion=p.diffusion,removal=p.removal,transfer=eta,**analytic_equilibrium(p)))
    save_csv(out/'equivalent_profiles.csv',equivalent)
    production= [r for r in comparisons if r['motor']=='exponential' and r['transfer']==1]
    finest=[r for r in refinements if r['intervals']==1024]
    totals=dict(analytic_grid_cases=len(scans),matched_selected_cases=len(comparisons),
                spatial_bvp_runs=len(refinements),domain_bvp_runs=len(truncation),
                transient_runs=len(trans_summary),independent_integrator_runs=2*len(checks),equivalent_profile_cases=len(equivalent))
    summary=dict(date='2026-10-31',baseline_commit='f60b104a75a3bdaa04ce2e0e81d1aca5820a1aa8',
        assumptions=asdict(defaults),counts=totals,illustrative_comparison=production,
        max_finest_speed_relative_error=max(r['relative_speed_error'] for r in finest),
        max_finest_profile_relative_error=max(r['relative_profile_sup_error'] for r in finest),
        max_relative_transient_budget_residual=max(r['relative_budget_residual'] for r in trans_summary),
        max_independent_integrator_profile_difference=max(r['maximum_profile_difference'] for r in checks),
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
        elapsed_seconds=time.perf_counter()-start,
        source_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                      for p in sorted(ROOT.glob('*.py'))},
        claims=dict(new_biological_fit=False,occupancy_simulated=False,geometry_simulated=False,
                    explicit_twist_writhe=False,full_repository_tests=False,hosted_ci_verified=False))
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2));return summary

if __name__=='__main__':run()
