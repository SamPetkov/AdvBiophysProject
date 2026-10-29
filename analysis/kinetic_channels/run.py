"""Run matched-affinity controls, common-birth interventions and refinements."""
from dataclasses import replace,asdict
from pathlib import Path
import argparse,csv,hashlib,json,platform,sys,time
import numpy as np
from scipy.integrate import solve_ivp
from channels import Parameters,base,binding_rates,clamped_equilibrium,pulse_response,periodic,cycle
ROOT=Path(__file__).resolve().parent

def write_csv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def summary(r):
    d=base.metrics(r)
    d['alpha']=r['parameters']['alpha'];d['cells']=r['parameters']['cells'];d['dt_min']=r['parameters']['dt_min']
    return d

def run(out=ROOT/'results'):
    out.mkdir(parents=True,exist_ok=True);summaries={};profiles=[];periodic_states={}
    common=periodic(Parameters(fast=True,cells=160,dt_min=.0125,affinity_gain=0.))
    assert common['periodic_converged']
    for feedback in [0.,.4]:
        for alpha in [0.,.5,1.]:
            name=f'alpha{alpha:g}_feedback{feedback:g}'
            p=Parameters(fast=True,cells=160,dt_min=.0125,alpha=alpha,feedback=feedback)
            r=periodic(p);assert r['periodic_converged'];periodic_states[name]=r
            summaries[name]=dict(parameters=asdict(p),**summary(r))
            for s in r['snapshots']:
                if s['time_after_initiation']!=45.:continue
                for i,x in enumerate(s['x_kb']):profiles.append(dict(case=name,x_kb=x,fork_kb=s['fork_kb'],occupancy=s['occupancy'][i],load=s['load'][i]))
            # An intervention shares the no-recognition birth state; it does not
            # silently compare different inherited occupancies.
            z=cycle(p,common['birth_B'],common['birth_F'])
            z.update(cycle_iterations=common['cycle_iterations'],periodic_error=common['periodic_error'],periodic_converged=True)
            summaries[name]['common_birth_intervention']=base.metrics(z)
            print(name,summaries[name]['profiles'][3]['occupancy_contrast_pp'],flush=True)
            (out/'channels.json').write_text(json.dumps(summaries,indent=2)+'\n')
    write_csv(out/'profiles_45min.csv',profiles)
    # Independently vary dt and dx; do not infer convergence from cancellation.
    refinements=[]
    for alpha in [0.,1.]:
        for n,dt in [(80,.0125),(160,.025),(160,.00625),(320,.0125),(640,.0125)]:
            p=Parameters(fast=True,cells=n,dt_min=dt,alpha=alpha)
            r=periodic(p);assert r['periodic_converged']
            z=summary(r);at45=next(x for x in z['profiles'] if x['time_min']==45.)
            refinements.append(dict(alpha=alpha,cells=n,dt_min=dt,contrast_pp=at45['occupancy_contrast_pp'],free=at45['free'],periodic_error=z['periodic_error'],protein_error=z['max_protein_error'],load_error=z['max_load_budget_error']))
            print('refine',refinements[-1],flush=True);write_csv(out/'refinement.csv',refinements)
    pulse=[]
    for t in np.linspace(0,60,601):
        pulse.append(dict(time_min=t,association=float(pulse_response(t,alpha=1.)),split=float(pulse_response(t,alpha=.5)),retention=float(pulse_response(t,alpha=0.))))
    write_csv(out/'pulse.csv',pulse)
    C=np.array([.1,.3,.6]);a=np.array([7.,2.,1.]);Beq,Feq=clamped_equilibrium(C,.3,a,3.,.03)
    equilibrium=[]
    for alpha in [0.,.5,1.]:
        on,off=binding_rates(a,3.,.03,alpha)
        def rhs(t,B):return on*(.3-B.sum())*(C-B)-off*B
        sol=solve_ivp(rhs,[0,5000],np.zeros(3),rtol=1e-10,atol=1e-12,method='Radau')
        assert sol.success
        equilibrium.append(dict(alpha=alpha,equilibrium_residual=float(np.max(abs(on*Feq*(C-Beq)-off*Beq))),integrated_error=float(np.max(abs(sol.y[:,-1]-Beq)))))
    compact=dict(pulse_at_4min={str(alpha):float(pulse_response(4.,alpha=alpha)) for alpha in [0.,.5,1.]},
        pulse_equilibrium=7/9,pulse_initial=1/3,clamped_pool_equilibrium=dict(bound=Beq.tolist(),free=Feq,checks=equilibrium),
        periodic_45min={k:dict(alpha=v['alpha'],feedback=v['parameters']['feedback'],periodic_contrast_pp=next(z for z in v['profiles'] if z['time_min']==45.)['occupancy_contrast_pp'],common_birth_contrast_pp=next(z for z in v['common_birth_intervention']['profiles'] if z['time_min']==45.)['occupancy_contrast_pp']) for k,v in summaries.items()},
        refinements=refinements,evidence='illustrative kinetic occupancy controls; not fitted geometry or calibrated GapR rates')
    (out/'summary.json').write_text(json.dumps(compact,indent=2)+'\n')
    return compact

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=ROOT/'results');a=p.parse_args()
    run(a.out)
