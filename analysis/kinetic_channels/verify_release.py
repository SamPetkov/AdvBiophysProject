"""Bounded, reproducible reliability checks and pulse/release design outputs.

No raw Hi-C, no structural-data fit, and no biological rate calibration.
Outputs are separate from the retained October 29 execution records.
"""
from __future__ import annotations
import csv,json,hashlib,platform
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from channels import Parameters,step,periodic,base
from fast_step import advance
from observation_design import Pulse,match_rising_trace,most_separated_delay,sensitivities,infer_alpha

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'/'reliability_20261030'

def write_csv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def split_oracle(alpha):
    """Simultaneous adaptive ODE, independent of both split implementations.

    Freeze topology and volume for this isolated interval test. The moving
    fork/events remain covered by retained tests, not by this ODE comparison.
    """
    n=12;C=np.ones(n)/n;B0=C*np.linspace(.2,.34,n);F0=.04
    total=B0.sum()+F0;dx=20.;p=Parameters(alpha=alpha);s0=np.zeros(n);T=2.
    def rhs(t,y):
        B,s=y[:n],y[n:];F=total-B.sum();a=1+p.affinity_gain*s/(p.half_load+s)
        dB=p.kon*a**alpha*F*(C-B)-p.koff*a**(alpha-1)*B
        ds=-(p.basal_removal+p.feedback*B/C)*s
        flux=p.diffusivity*np.diff(s)/dx**2
        ds[:-1]+=flux;ds[1:]-=flux;ds[0]+=.5/dx
        return np.r_[dB,ds]
    sol=solve_ivp(rhs,(0,T),np.r_[B0,s0],method='DOP853',rtol=3e-12,atol=3e-14)
    if not sol.success:raise RuntimeError(sol.message)
    ref=sol.y[:,-1];rows=[]
    for dt in (.1,.05,.025,.0125):
        B=B0.copy();F=F0;s=s0.copy()
        for _ in range(round(T/dt)):
            B,F,s,_,_=advance(B,C,F,s,0,dt,dx,1.,0.,p.kon,p.koff,p.affinity_gain,p.half_load,
                p.diffusivity,p.basal_removal,p.feedback,0.,.5,alpha)
        rows.append(dict(alpha=alpha,dt_min=dt,max_occupancy_error=float(max(abs(B-ref[:n])/C)),
                         max_load_error=float(max(abs(s-ref[n:]))),relative_protein_error=float(abs((B.sum()+F)/total-1))))
    return rows


def old_reference_step(B,C,F,dt,on,off,volume):
    """Pinned October 29 formula, included ONLY to reproduce the tolerance bug."""
    total=F+B.sum();rate=dt*on/volume
    def bound(f):return (B+rate*f*C)/(1+dt*off+rate*f)
    def balance(f):return f+bound(f).sum()-total
    f=brentq(balance,0.,total,xtol=5e-15,rtol=1e-13) if balance(0.)<0 else 0.
    return bound(f),float(f)


def run():
    OUT.mkdir(parents=True,exist_ok=True)
    B=np.array([.02,.03,.04]);C=np.array([.1,.2,.3]);F=.1
    on=np.array([3.,6.,9.]);off=np.array([.03,.02,.01]);unit_rows=[]
    for q in (1e-24,1e-18,1e-12,1.,1e12,1e24):
        for name,fn in [('old_reference',old_reference_step),('dimensionless_reference',step)]:
            b,f=fn(q*B,q*C,q*F,.5,on,off,q)
            unit_rows.append(dict(solver=name,amount_and_volume_scale=q,scaled_free=f/q,
                relative_conservation_error=float(abs((b.sum()+f)/(q*(B.sum()+F))-1))))
    write_csv(OUT/'unit_scaling.csv',unit_rows)
    oracle=[r for alpha in (0.,.5,1.) for r in split_oracle(alpha)]
    write_csv(OUT/'independent_ode.csv',oracle)
    p=Pulse();delay=most_separated_delay(p.basal_rate,match_rising_trace(p,0.).basal_rate)
    t=np.linspace(0,30,601);protocols=[match_rising_trace(p,a) for a in (0.,.5,1.)]
    traces=[dict(time_min=float(x),**{f'alpha_{a.alpha:g}':float(a.values(x)) for a in protocols}) for x in t]
    write_csv(OUT/'matched_rise_release.csv',traces)
    checks=[]
    for alpha in (0.,1.):
        r=periodic(Parameters(cells=160,dt_min=.0125,alpha=alpha,fast=True))
        m=base.metrics(r);at45=next(z for z in m['profiles'] if z['time_min']==45.)
        checks.append(dict(alpha=alpha,contrast_pp=at45['occupancy_contrast_pp'],mass_error=r['mass_error'],
            load_error=r['load_budget_error'],periodic_error=r['periodic_error'],periodic_converged=r['periodic_converged']))
    summary=dict(date='2026-10-30',base_commit='339cfe1c89f153111d13c7d1acc8411491209e7d',
        model='existing finite-pool NAP/effective-load model; no new biological mechanism',
        unit_scaling=unit_rows,independent_ode=oracle,production_rerun=checks,
        pulse=dict(initial=p.initial,affinity=p.affinity,duration=p.duration,biased_rate=p.biased_rate,
            candidate_basal_rates={str(q.alpha):q.basal_rate for q in protocols},
            maximum_difference_delay_min=delay,maximum_difference_pp=100*float(p.values(p.duration+delay)-protocols[0].values(p.duration+delay)),
            rank_rise_only=int(np.linalg.matrix_rank(sensitivities(p,[.5,1,2,4]),tol=1e-12)),
            rank_rise_release=int(np.linalg.matrix_rank(sensitivities(p,[.5,1,2,4,8,12]),tol=1e-12))),
        limitations=['illustrative rates, not measured GapR kinetics','clamped free concentration and known affinity for exact identification',
                     'adaptive ODE checks a fixed-domain interval, not an independent whole-cycle solver',
                     'no Harju structural fit, no new MD, no hosted CI verification'],
        environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__))
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary

if __name__=='__main__':
    r=run();print(json.dumps(r,indent=2))
