"""Read-only audit of retrieved Part 6 source; writes results to this directory only."""
from pathlib import Path
import importlib.util, json, hashlib, sys
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
HERE=Path(__file__).resolve().parent
SOURCE=HERE/'source'
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);mod=importlib.util.module_from_spec(spec)
    sys.modules[name]=mod;spec.loader.exec_module(mod);return mod
front=load('front_audit',SOURCE/'travelling_front_exact.py')
finite=load('finite_audit',SOURCE/'protein_conservation_model.py')
result={'source_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in SOURCE.glob('*.py')}}
result['source_front_checks']=front.checks()
# Independent matching of bulk eigenmodes and the eviction boundary, not the closed-form expression.
max_interface_error=0.
for q in [.1,1.,3.,10.]:
 for chi in [.01,.1,.5,1.,3.,10.]:
  for eps in [0,.25,.5,1.]:
   roots_plus=np.roots([chi,1-chi,-(1+q)])
   roots_minus=np.roots([chi,1-chi,-(1+2*q)])
   lp=float(min(roots_plus));lm=float(max(roots_minus));rho=(1+q)/(1+2*q)
   bp=q/(1-lp);bm=2*q/(1-lm)
   # c_plus=1+A exp(lp*x); c_minus=rho+B exp(lm*x)
   # Continuity A-B=rho-1; bound jump 2q*rho+bm*B=(1-eps)*(q+bp*A).
   A,B=np.linalg.solve([[1,-1],[-(1-eps)*bp,bm]],[rho-1,(1-eps)*q-2*q*rho])
   p=front.parameters(q,chi,eps)
   max_interface_error=max(max_interface_error,abs(1+A-float(p['free_front'])),abs(q+bp*A-float(p['bound_ahead_front'])))
result['independent_mode_matching_max_error']=max_interface_error
assert max_interface_error<1e-10
# Test the local exact Riccati update against an independent adaptive integrator.
rng=np.random.default_rng(20261024);local_error=0.
for _ in range(24):
 S=10**rng.uniform(-2,1);V=10**rng.uniform(-2,1);B=S*rng.uniform();F=10**rng.uniform(-3,1)
 kon=10**rng.uniform(-2,1);koff=10**rng.uniform(-2,1);dt=10**rng.uniform(-3,0)
 newB,newF=finite.binding_step(np.array([B]),np.array([F]),np.array([S]),V,kon,koff,dt)
 T=B+F
 sol=solve_ivp(lambda t,y:[kon/V*(T-y[0])*(S-y[0])-koff*y[0]],(0,dt),[B],rtol=2e-11,atol=2e-13)
 local_error=max(local_error,abs(float(newB[0])-sol.y[0,-1]))
 assert abs(float(newB[0]+newF[0])-T)<1e-12
 assert -1e-12<=newB[0]<=min(S,T)+1e-12
result['independent_local_reaction_max_error']=local_error
cases={'local_eviction':dict(mix_length=.05,eviction=1,supply=0),
 'rapid_exchange':dict(mix_length=.5,eviction=1,supply=0),
 'no_eviction':dict(mix_length=.05,eviction=0,supply=0),
 'matched_supply':dict(mix_length=.05,eviction=1,supply=1)}
old=pd.read_csv(SOURCE/'output/illustrative_metrics.csv');allrows=[]
for name,pars in cases.items():
 _,m,c=finite.simulate(**pars)
 row=m[m.time_min==40].iloc[0].to_dict();row['case']=name;row.update(c);allrows.append(row)
 target=old[(old.case==name)&(old.time_min==40)].iloc[0]
 for key in ['mean_ahead_relative_occupancy_change','mean_behind_relative_occupancy_change']:
  assert abs(row[key]-target[key])<1e-10
result['rerun_40_min']=allrows
result['grid_refinement']=[]
for n,dt in [(160,.05),(320,.025),(640,.0125)]:
 _,m,c=finite.simulate(n=n,dt=dt,final_time=40,record_times=(40.,))
 row=m.iloc[0].to_dict();row.update(n=n,dt=dt,**c);result['grid_refinement'].append(row)
# Re-execute the full 88-point declared grid; this is not a global bound.
grid=[]
for f in np.geomspace(.03,3.,8):
 for ml in np.geomspace(.005,.5,11):
  _,m,c=finite.simulate(mix_length=ml,free_to_bound=f,final_time=40,record_times=(40.,))
  r=m.iloc[0];grid.append(dict(free_to_bound=f,mix_length=ml,ahead_change=r.mean_ahead_relative_occupancy_change,behind_change=r.mean_behind_relative_occupancy_change,ratio=r.ahead_to_behind_magnitude_ratio,mass_error=c['max_abs_mass_error']))
grid=pd.DataFrame(grid)
result['scan']={'points':len(grid),'max_ratio':float(grid.ratio.max()),'max_ahead_change':float(grid.ahead_change.max()),'max_mass_error':float(grid.mass_error.max())}
grid.to_csv(HERE/'part6_scan_rerun.csv',index=False)
(HERE/'part6_verification.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
