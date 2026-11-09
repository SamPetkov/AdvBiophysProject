"""Unfitted density/author-baseline checks against the common distance readout.

Retrospective comparison of correlated inferred/source-model means; no
biological p-values, per-time gains or new mechanistic ensembles.
"""
from pathlib import Path
import csv
import hashlib
import json
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
TIMES=[0,10,30,45,60,75]
DISTANCES=np.arange(30,301,10)


def series(paths,md=False):
    if md:
        f=np.load(paths[0]);n=f['mean_local_extensions_different_n'].shape[2]//2
        # Julia writes [monomer,time,separation]; h5py reads the reversed
        # axes [separation,time,monomer]. Both middle dimensions equal six,
        # so shape alone cannot distinguish them. Preserve the source order.
        profiles=np.transpose(f['mean_local_extensions_different_n'][:,:,:n],(1,0,2))
        return dict(profiles=profiles,forks=f['mean_forks'],dx=4050/n,n=n)
    data=[np.load(p) for p in paths]
    return dict(profiles=np.stack([f['mean_local_extensions_different_n'][:,:405] for f in data]),
                forks=np.stack([f['mean_forks'] for f in data]),dx=10.,n=405)


def readout(s,ti,scale,arm,side):
    separation_index=scale//20-1
    rel=s['profiles'][ti,separation_index]/s['profiles'][0,separation_index]-1
    left,right=s['forks'][ti];origin,direction=(left,1) if arm=='right' else (right,-1)
    if side=='ahead':
        capacity=(right-left)*s['dx']/2
    else:
        capacity=((left-1) if arm=='right' else (s['n']+1-right))*s['dx'];direction*=-1
    valid=(DISTANCES>scale/2)&(DISTANCES+scale/2<capacity)
    x=(np.arange(s['n'])+1)*s['dx'];q=origin*s['dx']+direction*DISTANCES
    valid &= (q>=x[0])&(q<=x[-1])
    return np.interp(q,x,rel),valid


def main():
    target_paths=[ROOT/'Reproduction/results/20261109/raw_ensembles'/f'Full_MaxEnt_correct_oridist_{t}.npz' for t in TIMES]
    target=series(target_paths)
    source_paths={label:[ROOT/'Reproduction/Figure3/results/20261109'/f'{label}_author_summary.npz'] for label in ['ori_only','ori_smc']}
    models={label:series(paths,True) for label,paths in source_paths.items()}
    inputs=target_paths+[p for paths in source_paths.values() for p in paths]
    profiles=[];contrasts=[];exclusions=[]
    for t in [30,45,60]:
        ti=TIMES.index(t)
        # Source driver values: constant radius, exponential volume growth,
        # mean 85-min replication. This is a physical scaling hypothesis.
        density_ratio=(1+t/85)*np.exp(-np.log(2)*t/125)
        density_prediction=density_ratio**(-1/3)-1
        for scale in [20,40,80]:
            for arm in ['right','left']:
                for label in ['uniform_density','ori_only','ori_smc']:
                    values={};masks=[]
                    for side in ['ahead','behind']:
                        actual,valid=readout(target,ti,scale,arm,side)
                        if label=='uniform_density':pred=np.full_like(actual,density_prediction)
                        else:
                            pred,model_valid=readout(models[label],ti,scale,arm,side);valid &= model_valid
                        values[side]=(actual,pred,valid);masks.append(valid)
                    # Use the common eligible centres for ahead/behind so
                    # wake-minus-ahead is a declared spatial contrast.
                    common=masks[0]&masks[1]
                    near=common&(DISTANCES<=150);far=common&(DISTANCES>=200)
                    if near.sum()<2 or far.sum()<2:
                        exclusions.append(dict(model=label,time_min=t,scale_kb=scale,arm=arm,reason='Insufficient common fully eligible near/far centres'));continue
                    a,pa,_=values['ahead'];b,pb,_=values['behind']
                    for side,(actual,pred,_) in values.items():
                        for d,o,m in zip(DISTANCES[common],actual[common],pred[common]):
                            profiles.append(dict(model=label,time_min=t,scale_kb=scale,arm=arm,side=side,distance_from_fork_kb=int(d),observed=float(o),predicted=float(m),residual_pp=float(100*(m-o))))
                    contrasts.append(dict(model=label,time_min=t,scale_kb=scale,arm=arm,
                        observed_ahead_near_minus_far_pp=float(100*(a[near].mean()-a[far].mean())),
                        predicted_ahead_near_minus_far_pp=float(100*(pa[near].mean()-pa[far].mean())),
                        observed_wake_minus_far_ahead_pp=float(100*(b[near].mean()-a[far].mean())),
                        predicted_wake_minus_far_ahead_pp=float(100*(pb[near].mean()-pa[far].mean())),
                        ahead_rmse_pp=float(100*np.sqrt(np.mean((pa[common]-a[common])**2))),
                        wake_rmse_pp=float(100*np.sqrt(np.mean((pb[common]-b[common])**2)))))
    out=ROOT/'Supercoiling/results/baseline_hypotheses_20261109';out.mkdir(parents=True,exist_ok=True)
    for name,rows in [('profiles',profiles),('contrasts',contrasts)]:
        with (out/(name+'.csv')).open('w',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    receipt=dict(scope=__doc__,fitted_parameters=0,source_level='Fresh Full MaxEnt postprocessing versus released 200-trajectory author MD summaries; no fresh MD ensemble',
        target='Mean Euclidean endpoint distance divided by same-system same-locus zero-time mean, minus one; primary copy',
        registration='Each system own ensemble mean forks; interpolate its ratio profile on the common physical fork-distance grid',
        md_array_layout='Julia [monomer,time,separation] is read by h5py/NPZ as [separation,time,monomer]; explicitly transpose to time,separation,monomer. Equal axis lengths alone do not authenticate axis meaning.',
        near_centres_kb=[30,150],far_centres_kb=[200,300],scales_kb=[20,40,80],times_min=[30,45,60],
        eligibility='Entire endpoint segment stays on assigned arm/side; common eligible ahead/behind centres; no wrapping or extrapolation',
        density_null=dict(replication_time_min=85,doubling_time_min=125,equation='rho/rho0=(1+t/85)*exp(-log(2)*t/125); d/d0=(rho/rho0)^(-1/3)',spatial_contrasts_identically_zero=True),
        note='The 30–150-kb near band differs from the earlier reduced-pilot comparison using 30–100 kb; do not mix its reported contrasts.',
        input_sha256={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},exclusions=exclusions,
        limitations=['Correlated inferred means, no biological covariance or confidence intervals','Author MD averages only; interpolation at mean forks does not recover per-realization registration','Uniform density law is a declared source scaling approximation, not a molecular compaction proof'])
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8',newline='\n')
    for row in contrasts:
        if row['time_min']==60 and row['scale_kb']==40:print(json.dumps(row))

if __name__=='__main__':main()
