"""Equal-budget retrospective calibration and scale/time checks of candidates.

Three common nuisance parameters are fitted only to the right-arm t=30-min
40-kb profile. Everything else is evaluated without refitting. These were
previously inspected source means, so this is retrospective cross-validation,
not independent biological or prospective validation. The contact law remains
a hypothesis; fitted spring strengths are not measured GapR mechanics.
"""
from pathlib import Path
from dataclasses import asdict,replace
import argparse
import csv
import json
import time
import numpy as np
from scipy.optimize import least_squares
from geometry import GeometryParameters,gaussian_laplacian,mean_segment_distance
from model import simulate
from run import scenarios

ROOT=Path(__file__).resolve().parents[1]
DISTANCES=np.arange(30,301,10)

def predict(params,g,trajectory,t,scale):
    k=int(np.argmin(abs(trajectory.time_min-t)))
    steps=round(scale/params.dx_kb)
    if abs(steps*params.dx_kb-scale)>1e-10:raise ValueError('Scale not resolved by this grid')
    starts=np.arange(params.n_cells-steps+1);centers=starts+steps/2
    pairs=np.column_stack([starts,starts+steps])
    # The same physical network is evaluated with different endpoint pairs.
    # Odd numbers of springs give half-grid segment centres, not new gains.
    a=mean_segment_distance(gaussian_laplacian(params,g,trajectory.writhe_proxy[0],trajectory.smc_head_kb[0]),pairs)
    b=mean_segment_distance(gaussian_laplacian(params,g,trajectory.writhe_proxy[k],trajectory.smc_head_kb[k]),pairs)
    valid=(DISTANCES>=centers[0]*params.dx_kb)&(DISTANCES<=centers[-1]*params.dx_kb)
    return valid,np.interp(DISTANCES,centers*params.dx_kb,b/a-1)

def observed(source,t,arm,scale):
    f=source[t];s=scale//20-1
    rel=f['mean_local_extensions_different_n'][s,:405]/source[0]['mean_local_extensions_different_n'][s,:405]-1
    left,right=f['mean_forks'].astype(int);origin,direction=(left,1) if arm=='right' else (right,-1)
    return rel[origin-1+direction*(DISTANCES//10)]

def main():
    p=argparse.ArgumentParser();p.add_argument('--max-nfev',type=int,default=40);args=p.parse_args()
    if not 1<=args.max_nfev<=80:raise ValueError('Unbounded fit budget')
    source={t:np.load(ROOT/'Reproduction/results/20261109/raw_ensembles'/f'Full_MaxEnt_correct_oridist_{t}.npz') for t in [0,10,30,45,60]}
    target=observed(source,30,'right',40);out=ROOT/'Supercoiling/results/calibration_20261109';out.mkdir(parents=True,exist_ok=True)
    profiles=[];fits=[];start=time.perf_counter()
    for label,base in scenarios().items():
        calls=0
        def unpack(logx,duration):
            d,k,spring=np.exp(logx)
            return base.with_changes(diffusion_kb2_min=float(d),basal_topo_per_min=float(k),duration_min=duration),replace(GeometryParameters(),plectoneme_spring=float(spring))
        def residual(logx):
            nonlocal calls;calls+=1
            params,g=unpack(logx,30.);tr=simulate(params);valid,y=predict(params,g,tr,30,40)
            return 100*(y[valid]-target[valid])
        lower=np.log([2.,.005,.005]);upper=np.log([200.,1.,4.])
        # A coarse global screen protects against flat zero-plectoneme
        # plateaux that can stop a local least-squares method immediately.
        grid=[]
        for d in [3.,30.,180.]:
            for k in [.008,.04,.2,.8]:
                for spring in [.02,1.5]:
                    x=np.log([d,k,spring]);v=residual(x);grid.append((float(v@v),x))
        grid.sort(key=lambda z:z[0]);candidates=[]
        initials=[np.log([45.,.06,.8]),np.log([15.,.2,.2]),grid[0][1],grid[1][1]]
        for initial in initials:
            fit=least_squares(residual,initial,bounds=(lower,upper),max_nfev=args.max_nfev,
                              ftol=1e-7,xtol=1e-6,gtol=1e-6,diff_step=1e-3)
            candidates.append(fit)
        best=min(candidates,key=lambda z:float(z.fun@z.fun));params,g=unpack(best.x,60.);tr=simulate(params)
        near_bound=(np.minimum(abs(best.x-lower),abs(best.x-upper))<.02).tolist()
        record=dict(scenario=label,parameters=asdict(params),geometry=asdict(g),training_rmse_pp=float(np.sqrt(np.mean(best.fun**2))),
                    total_simulator_calls=calls,starts=[dict(cost=float(x.cost),status=int(x.status),nfev=int(x.nfev)) for x in candidates],
                    fitted_parameter_order=['diffusion_kb2_min','basal_topo_per_min','plectoneme_spring'],near_bound=near_bound,
                    coarse_grid_evaluations=len(grid),jacobian_singular_values=np.linalg.svd(best.jac,compute_uv=False).tolist(),
                    jacobian_rank=int(np.linalg.matrix_rank(best.jac)),
                    max_ledger_error_turns=float(np.max(np.abs(tr.ledger_error_turns))))
        for scale in [20,40,80]:
            for t in [10,30,45,60]:
                valid,pred=predict(params,g,tr,t,scale)
                for arm in ['right','left']:
                    actual=observed(source,t,arm,scale)
                    for j,d in enumerate(DISTANCES):
                        if not valid[j]:continue
                        training=scale==40 and t==30 and arm=='right'
                        profiles.append(dict(scenario=label,time_min=t,arm=arm,endpoint_separation_kb=scale,distance_ahead_kb=int(d),
                                             partition='calibration' if training else 'retrospective_check',
                                             observed_fraction=float(actual[j]),model_fraction=float(pred[j]),residual_pp=float(100*(pred[j]-actual[j]))))
        held=[r['residual_pp'] for r in profiles if r['scenario']==label and r['partition']!='calibration']
        record['check_rmse_pp']=float(np.sqrt(np.mean(np.array(held)**2)))
        fits.append(record);print(json.dumps(record),flush=True)
        (out/'fits_in_progress.json').write_text(json.dumps(fits,indent=2)+'\n',encoding='utf-8')
    with (out/'profiles.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,profiles[0]);w.writeheader();w.writerows(profiles)
    result=dict(scope=__doc__,wall_seconds=time.perf_counter()-start,training='right arm, 30 min, 40-kb scale, centres 30..300 kb ahead',
                checks='other arm and times; 20- and 80-kb scales; no refitting',
                bounds={'D_kb2_min':[2,200],'basal_topo_per_min':[.005,1],'contact_spring':[.005,4]},
                bounds_status='Declared exploratory search ranges, not literature confidence intervals',
                prospective_or_biological_validation=False,source_means_correlated=True,model_contact_law_validated=False,fits=fits)
    (out/'receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':main()
