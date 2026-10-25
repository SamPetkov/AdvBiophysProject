"""Reproduce Harju Table S2 from recovered inferred-mean exports.

The original HDF5 was NOT downloaded in this round. Input provenance is
explicit in inputs/provenance.json. The source table was separately checked
against page32 of the supplied supplement. No independent biological
replicates or raw-read uncertainty are represented by these means.
"""
from __future__ import annotations
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import minimize_scalar

TIMES=np.array([0.,10.,30.,45.,60.,75.])
HERE=Path(__file__).resolve().parent


def load_inputs():
    manifest=json.loads((HERE/'inputs/provenance.json').read_text())
    for name,digest in manifest['files'].items():
        if hashlib.sha256((HERE/'inputs'/name).read_bytes()).hexdigest()!=digest:
            raise ValueError(f'Input hash mismatch: {name}')
    return pd.read_csv(HERE/'inputs/window_series.csv',float_precision='round_trip'),pd.read_csv(HERE/'inputs/fork_positions.csv',float_precision='round_trip')


def mask(center,halfwidth,forks=None,mode='published'):
    m,w=center/10,halfwidth/10;N=405
    lo,hi=max(1,m-w),min(N,m+w)
    right=m+w<=N/2
    if mode=='published':
        threshold=(m+w)/2.6 if right else (N-m-w)/2.6+5
        return TIMES>threshold
    if mode=='completion':
        if forks is None: raise ValueError('fork coordinates needed')
        return forks[:,0]>=hi if right else forks[:,1]<=lo
    raise ValueError('unknown mask mode')


def integral_fit(t,y):
    """n=1,m=1,withconst=true reduction of CurveFit 0.6.1 expsum_fit.

    Stage 1 is a regression on a trapezoidal integral, not minimisation
    of the final exponential residuals. Amplitude is unconstrained.
    """
    t=np.asarray(t,dtype=float);y=np.asarray(y,dtype=float)
    if t.ndim!=1 or y.shape!=t.shape or len(t)<4 or np.any(np.diff(t)<=0):
        raise ValueError('>=4 increasing times and matching values needed')
    I=cumulative_trapezoid(y,t,initial=0.)
    rate=np.linalg.lstsq(np.column_stack([I,np.ones(len(t)),t]),y,rcond=None)[0][0]
    x=np.exp(rate*(t-t[0]));amp,offset=np.linalg.lstsq(np.column_stack([x,np.ones(len(t))]),y,rcond=None)[0]
    return dict(tau=-1/rate,rate=rate,amplitude=amp,offset=offset,
                sse=float(np.sum((y-amp*x-offset)**2)))


def profile(t,y,taus):
    """Exact minimisation over offset and nonnegative amplitude at fixed tau."""
    t=np.asarray(t);y=np.asarray(y);taus=np.atleast_1d(taus)
    x=np.exp(-(t[None,:]-t[0])/taus[:,None]);xm=x.mean(axis=1);ym=y.mean()
    xc=x-xm[:,None];yc=y-ym
    a=np.maximum(0.,(xc@yc)/np.sum(xc*xc,axis=1));c=ym-a*xm
    return np.sum((y[None,:]-a[:,None]*x-c[:,None])**2,axis=1),a,c


def direct_fit(t,y):
    """Profile search with explicit fast/slow limits; no artificial boundary tau.

    This is a specified alternative loss/parameter constraint, not a better
    estimate of a known biological truth. Windows are correlated.
    """
    t=np.asarray(t,dtype=float);y=np.asarray(y,dtype=float)
    if len(t)<4:return dict(status='insufficient',tau=None,sse=None)
    grid=np.geomspace(.01,1e5,1200);ss,a,c=profile(t,y,grid)
    candidates=[(ss[i],grid[i]) for i in [0,len(grid)-1]]
    ix=np.flatnonzero((ss[1:-1]<ss[:-2])&(ss[1:-1]<=ss[2:]))+1
    for i in ix:
        if ss[i] > ss.min()+1e-7*max(np.ptp(y)**2,1e-15):continue
        opt=minimize_scalar(lambda z:float(profile(t,y,[np.exp(z)])[0][0]),
              bounds=(np.log(grid[i-1]),np.log(grid[i+1])),method='bounded',options={'xatol':1e-11})
        candidates.append((float(opt.fun),float(np.exp(opt.x))))
    sse,tau=min(candidates)
    fast_offset=y[1:].mean();fast_amp=max(0.,y[0]-fast_offset)
    if fast_amp==0:fast_offset=y.mean()
    yp=np.full(len(y),fast_offset);yp[0]+=fast_amp
    fast=float(np.sum((y-yp)**2))
    tc=t-t.mean();slope=min(0.,float(tc@(y-y.mean())/(tc@tc)))
    slow=float(np.sum((y-y.mean()-slope*tc)**2))
    tol=1e-10*max(float(np.sum((y-y.mean())**2)),1e-16)
    status='finite'
    if fast<=sse+tol: status,tau,sse='fast_boundary',None,fast
    if slow<=sse+tol: status,tau,sse='slow_boundary',None,slow
    return dict(status=status,tau=tau,sse=sse)


def ideal_estimate(tau,spacing):
    """Exact calibration on noiseless equally spaced single-exponential data."""
    tau=np.asarray(tau)
    if np.any(tau<=0) or spacing<=0:raise ValueError('positive times needed')
    return spacing/(2*np.tanh(spacing/(2*tau)))


def run(out=None):
    out=Path(out or HERE/'results');out.mkdir(parents=True,exist_ok=True)
    data,forkframe=load_inputs();forks=forkframe[['right_fork_bin','left_fork_bin']].to_numpy()
    rows=[]; comparisons=[]
    for r in data.itertuples(index=False):
        y=np.array([getattr(r,f'y{int(t)}') for t in TIMES])
        keep=mask(r.center_kb,r.halfwidth_kb)
        fit=integral_fit(TIMES[keep],y[keep])
        rows.append(dict(center_kb=r.center_kb,halfwidth_kb=r.halfwidth_kb,paper_tau_min=r.paper_tau_min,recomputed_tau_min=fit['tau'],error_min=fit['tau']-r.paper_tau_min,n_points=int(keep.sum()),amplitude=fit['amplitude'],offset=fit['offset'],integral_sse=fit['sse']))
        for mode in ['published','completion']:
            keep=mask(r.center_kb,r.halfwidth_kb,forks,mode);d=direct_fit(TIMES[keep],y[keep])
            comparisons.append(dict(center_kb=r.center_kb,halfwidth_kb=r.halfwidth_kb,mode=mode,n_points=int(keep.sum()),**d))
    result=pd.DataFrame(rows);alt=pd.DataFrame(comparisons)
    result.to_csv(out/'table_s2_reproduction.csv',index=False,float_format='%.17g')
    alt.to_csv(out/'direct_fit_controls.csv',index=False,float_format='%.17g')
    taus=np.geomspace(1,60,120)
    pd.DataFrame({'true_tau_min':taus,'estimated_h15_min':ideal_estimate(taus,15),'estimated_h5_min':ideal_estimate(taus,5)}).to_csv(out/'estimator_calibration.csv',index=False)
    summary={'entries_reproduced':len(rows),'max_table_error_min':float(result.error_min.abs().max()),'negative_rate_time_entries':int((result.paper_tau_min<0).sum()),'counts_by_points':{str(k):int(v) for k,v in result.n_points.value_counts().items()},'fit_status':{mode:alt[alt['mode']==mode].status.value_counts().to_dict() for mode in ['published','completion']},'inferred_means_not_direct_measurements':True,'raw_hdf5_reverified_this_round':False}
    ahead=pd.read_csv(HERE/'inputs/ahead_window_exports.csv',float_precision='round_trip')
    selected=ahead[(ahead.width_ahead_kb==100)&(ahead.time_min>10)]
    summary['ahead_100kb_t30_to75_mean']=float(selected[['right_mean','left_mean']].to_numpy().mean())
    (out/'reproduction_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary

if __name__=='__main__': print(json.dumps(run(),indent=2))
