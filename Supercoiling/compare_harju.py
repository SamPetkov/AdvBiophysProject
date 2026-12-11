"""Retrospective, unfitted check of frozen reduced candidates against Harju.

The common observable is mean Euclidean distance at 40-kb separation. The
Gaussian contact conversion is a conditional hypothesis, not calibrated DNA
mechanics or a 3D topology model. No success threshold or biological CI is
invented for correlated inferred means. No force-clamp extension is substituted.
"""
from pathlib import Path
from dataclasses import asdict
import argparse
import csv
import json
import numpy as np
from geometry import GeometryParameters,gaussian_laplacian,mean_segment_distance
from model import simulate
from run import scenarios

ROOT=Path(__file__).resolve().parents[1]

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=ROOT/'Supercoiling/results/harju_20261109');args=p.parse_args()
    source=ROOT/'Reproduction/results/20261109/raw_ensembles'
    data={t:np.load(source/f'Full_MaxEnt_correct_oridist_{t}.npz') for t in [0,10,30,45,60]}
    d0=data[0]['mean_local_extensions_different_n'][1,:405]
    distances=np.arange(30,301,10)
    near=(distances>=30)&(distances<=100);far=(distances>=200)&(distances<=300)
    profiles=[];contrasts=[];mechanisms=[]
    for label,params in scenarios().items():
        trajectory=simulate(params);geometry=GeometryParameters()
        half=round(geometry.endpoint_separation_kb/params.dx_kb/2)
        centers=np.arange(half,params.n_cells-half+1);pairs=np.column_stack([centers-half,centers+half]);x=centers*params.dx_kb
        baseline=mean_segment_distance(gaussian_laplacian(params,geometry,trajectory.writhe_proxy[0],trajectory.smc_head_kb[0]),pairs)
        for t in [10,30,45,60]:
            ti=int(np.argmin(abs(trajectory.time_min-t)))
            if abs(trajectory.time_min[ti]-t)>1e-10:raise ValueError('Missing exact model time')
            predicted=mean_segment_distance(gaussian_laplacian(params,geometry,trajectory.writhe_proxy[ti],trajectory.smc_head_kb[ti]),pairs)/baseline-1
            prediction=np.interp(distances,x,predicted)
            rel=data[t]['mean_local_extensions_different_n'][1,:405]/d0-1
            left,right=data[t]['mean_forks'].astype(int)
            if 300+20 >=(right-left)*5:raise ValueError('A band crosses the assigned unreplicated half')
            for arm,origin,direction in [('right',left,1),('left',right,-1)]:
                indices=origin-1+direction*(distances//10)
                observed=rel[indices]
                for d,o,m in zip(distances,observed,prediction):
                    profiles.append(dict(scenario=label,time_min=t,arm=arm,distance_ahead_kb=int(d),observed_fraction=float(o),model_fraction=float(m),residual_pp=float(100*(m-o))))
                contrasts.append(dict(scenario=label,time_min=t,arm=arm,observed_near_minus_far_pp=float(100*(observed[near].mean()-observed[far].mean())),
                                      model_near_minus_far_pp=float(100*(prediction[near].mean()-prediction[far].mean())),
                                      profile_rmse_pp=float(100*np.sqrt(np.mean((prediction-observed)**2)))))
        vals=[r for r in profiles if r['scenario']==label]
        late=[r for r in vals if r['time_min']>=30]
        mechanisms.append(dict(scenario=label,parameters=asdict(params),geometry=asdict(geometry),profile_rmse_pp=float(np.sqrt(np.mean([r['residual_pp']**2 for r in late]))),
                               max_ledger_error_turns=float(np.max(np.abs(trajectory.ledger_error_turns)))))
    out=args.output;out.mkdir(parents=True,exist_ok=True)
    for name,rows in [('profiles',profiles),('contrasts',contrasts)]:
        with (out/(name+'.csv')).open('w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
    result=dict(scope='Retrospective unfitted diagnostic of previously frozen illustrative models, not independent empirical validation',
                observation='E norm(r[g+20kb]-r[g-20kb]) normalized to each system own t=0 mean',
                source='Fresh deposited Full MaxEnt conformation postprocessing; correlated inferred means, not raw distance observations',
                fitted_parameters=0,model_contact_law_validated=False,physical_torsion_resolved=False,
                t75='Excluded: full near/far bands and 40-kb endpoints do not fit the assigned unreplicated half',
                limitations=['No finite pool or sequence-dependent GapR recruitment','No parent/daughter topology or behind-fork recovery in this fixed comoving domain','Phenomenological plectoneme-to-contact conversion and SMC pushing law','Existing parameters were not independently calibrated to micromechanics; no claim that RMSE identifies a mechanism'],
                mechanisms=mechanisms,contrasts=contrasts)
    (out/'receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k not in ['contrasts','mechanisms']},indent=2))
    for r in mechanisms:print(r['scenario'],'late profile RMSE',r['profile_rmse_pp'],'percentage points')

if __name__=='__main__':main()
