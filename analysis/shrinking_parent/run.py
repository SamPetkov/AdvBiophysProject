"""Run declared finite-parent / local-window comparison and write complete results."""
import csv, json, platform
from pathlib import Path
from dataclasses import asdict
import numpy as np
from model import (Parameters, parent_length,solve,local_fixed_domain_sigma,
                   instantaneous_required_clearance)
HERE=Path(__file__).resolve().parent
OUT=HERE/'results'

def save_csv(name,rows):
    rows=list(rows)
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def run():
    OUT.mkdir(parents=True,exist_ok=True)
    t=np.linspace(0,60,601)
    p=Parameters(length0_kb=4050.,speed_per_fork_kb_min=25.,retained_fraction=.01,
                 k_topo_min=.1,k_other_export_min=0.,sweep_export_fraction=1.)
    cases=[];scans=[];ledgers=[]
    for k in [.02,.05,.1,.2]:
        for eta in [0,.5,1]:
            px=Parameters(k_topo_min=k,sweep_export_fraction=eta,retained_fraction=p.retained_fraction)
            a=solve(px,t)
            at={x:float(np.interp(x,t,a['sigma'])) for x in [10,30,45,60]}
            scans.append(dict(k_total_min=k,sweep_fraction=eta,
                       sigma10=at[10],sigma30=at[30],sigma45=at[45],sigma60=at[60],
                       ratio_60_30=at[60]/at[30],max_budget_turns=a['highest_budget_error_turns']))
            if k==.1 and eta in [0,1]:
                for i in range(len(t)):
                    cases.append(dict(time_min=float(t[i]),case='shrinking_all_sweep' if eta==1 else 'shrinking_no_sweep',
                                      sigma=float(a['sigma'][i]),length_kb=float(a['length'][i])))
                i=600
                ledgers.append(dict(case='shrinking_all_sweep' if eta==1 else 'shrinking_no_sweep',
                                    generated_turns=float(a['produced'][i]),stored_turns=float(a['T'][i]),
                                    topo_removed=float(a['removed'][i]),other_exported=float(a['exported'][i]),
                                    swept_out=float(a['swept'][i]),budget_error=a['highest_budget_error_turns']))
    local=local_fixed_domain_sigma(t,p,10.,initial_sigma=0.)
    for ti,si in zip(t,local):
        cases.append(dict(time_min=float(ti),case='fixed_near_fork_10kb',sigma=float(si),length_kb=10.))
    save_csv('profiles.csv',cases)
    save_csv('parameter_scan.csv',scans)
    save_csv('turn_ledgers.csv',ledgers)
    target_sigma=.02
    plateau=[]
    for eta in [0,.5,1]:
        px=Parameters(k_topo_min=0,retained_fraction=p.retained_fraction,sweep_export_fraction=eta)
        for x in [10,30,45,60]:
            plateau.append(dict(sweep_fraction=eta,time_min=x,length_kb=float(parent_length(x,px)),
                k_total_required_min=float(instantaneous_required_clearance(px,x,target_sigma))))
    save_csv('instantaneous_plateau_balance.csv',plateau)
    target30 = [x for x in scans if x['k_total_min']==.1 and x['sweep_fraction']==1][0]
    local_ratio=float(local[-1]/np.interp(30,t,local))
    result=dict(date='2026-11-01',status='conditional shrinking-parent model, not a Caulobacter fit',
      upstream_repository_commit='7b6d22461eac6e047383ec3f33070abf65068061',
      source_level='Harju 2025 inferred mean-distance plateau; no source torsion time series',
      declared_parameters=asdict(p),
      parent_lengths_kb={str(z):float(parent_length(z,p)) for z in [0,10,30,45,60]},
      nominal_shrinking_sigma_30=float(target30['sigma30']),
      nominal_shrinking_sigma_60=float(target30['sigma60']),
      nominal_shrinking_ratio_60_30=float(target30['ratio_60_30']),
      fixed_window_ratio_60_30=local_ratio,
      instantaneous_k_required_ratio_60_30=float(parent_length(30,p)/parent_length(60,p)),
      scan_ratio_range=[float(min(z['ratio_60_30'] for z in scans)),float(max(z['ratio_60_30'] for z in scans))],
      max_mass_budget_error_turns=float(max(z['max_budget_turns'] for z in scans)),
      limitations=['v=25 kb/min is a declared effective per-fork speed and t=0 is model replication initiation',
       'well-mixed entire parent segment is a distinct hypothesis from local fork domains',
       'sweep-fraction flux is bookkeeping, not measured precatenation or exact linking-number conservation',
       'no strand geometry or predicted 40-kb end-to-end distance',
       'Harju plateau is inferred structural response, not observed excess sigma',
       'no source HDF5 or 3D configurations acquired for this calculation'],
      python=platform.python_version(),numpy=np.__version__)
    (OUT/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    return result
if __name__=='__main__':print(json.dumps(run(),indent=2))
