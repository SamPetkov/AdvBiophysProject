"""Finite-pool replication/binding and effective-load dynamics on one model arm.

SOURCE MOTIVATION: Arias-Cartin 2017 (eviction/synthesis/inheritance), Guo
2018 (topology recognition and topoisomerase stimulation). ALL numerical
rates and constitutive laws below are illustrative. Not explicit DNA topology,
not a model of the structural observable, and not a fit to Harju.

B[i] is protein COUNT summed across available DNA copies. Capacity C[i]
doubles at replication; eviction transfers count to the shared free pool F.
The load s lives on the remaining parent arm. Material leaving that domain
is recorded in a transfer ledger, not claimed to disappear from DNA topology.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict, replace
from pathlib import Path
import csv, json
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq

ROOT=Path(__file__).resolve().parent

@dataclass(frozen=True)
class Parameters:
    cells:int=80
    length_kb:float=2000.
    speed_kb_min:float=25.
    dt_min:float=.025
    initial_total:float=.3
    kon:float=3.
    koff:float=.03
    affinity_gain:float=6.
    half_load:float=.02
    diffusivity:float=1000.
    basal_removal:float=.08
    feedback:float=.4
    source_per_kb:float=.02
    hopping:float=0.
    eviction:float=1.
    synthesis:bool=True
    def validate(self):
        if type(self.cells) is not int or self.cells<8: raise ValueError('cells>=8 integer')
        positive=(self.length_kb,self.speed_kb_min,self.dt_min,self.half_load)
        nonnegative=(self.initial_total,self.kon,self.koff,self.affinity_gain,self.diffusivity,
                     self.basal_removal,self.feedback,self.source_per_kb,self.hopping)
        if not np.isfinite(positive+nonnegative+(self.eviction,)).all() or min(positive)<=0 or min(nonnegative)<0 or not 0<=self.eviction<=1:
            raise ValueError('finite physical parameters required')
    @property
    def sphase(self): return self.length_kb/self.speed_kb_min
    @property
    def period(self): return self.sphase/.6
    @property
    def g1(self): return .3*self.period


def binding_step(B,C,F,dt,kon,koff,affinity,volume=1.,supply=0.):
    """Implicit saturating mass action; one monotone scalar root enforces balance.

    B'= [B + dt*kon*a*F'/V*C]/[1+dt*koff+dt*kon*a*F'/V].
    Solve F'+sum(B')=F+sum(B)+supply. No spatial redistribution rule imposed.
    """
    B=np.asarray(B,float);C=np.asarray(C,float);a=np.broadcast_to(np.asarray(affinity,float),B.shape)
    if B.ndim!=1 or C.shape!=B.shape or np.any(B<0) or np.any(B>C+1e-12) or np.any(C<=0) or np.any(a<=0): raise ValueError('invalid bound counts/capacity/affinity')
    if not np.isfinite(np.r_[B,C,a,F,dt,kon,koff,volume,supply]).all() or min(F,dt,kon,koff,supply)<0 or volume<=0:raise ValueError('invalid rates or pool')
    total=F+B.sum()+supply
    if total==0: return B.copy(),0.
    rate=dt*kon*a/volume
    def bound(f): return (B+rate*f*C)/(1+dt*koff+rate*f)
    def balance(f): return f+bound(f).sum()-total
    f=brentq(balance,0.,total,xtol=5e-15,rtol=1e-13) if balance(0.)<0 else 0.
    return bound(f),float(f)


def load_step(s,theta,dt,dx,p,inject=True):
    """Implicit FV diffusion/removal with reflecting boundaries and point influx.

    Optional exact uniform-mixing step conserves integrated load; a deliberately
    extreme nonlocal-transport control, NOT a fitted plectoneme jump kernel.
    Returns profile, injected integrated load, removed integrated load.
    """
    s=np.asarray(s,float);theta=np.asarray(theta,float)
    if len(s)==0:return s.copy(),0.,0.
    if s.shape!=theta.shape or min(dt,dx)<=0 or np.any(s<0) or np.any((theta<0)|(theta>1+1e-12)):raise ValueError('invalid load state')
    mixed=np.exp(-p.hopping*dt)*s+(-np.expm1(-p.hopping*dt))*s.mean()
    n=len(s);k=p.basal_removal+p.feedback*theta
    r=dt*p.diffusivity/dx**2
    degree=np.full(n,2.);degree[0]=degree[-1]=1.
    if n==1:degree[0]=0.
    ab=np.zeros((3,n));ab[1]=1+dt*k+r*degree
    if n>1:ab[0,1:]=-r;ab[2,:-1]=-r
    rhs=mixed.copy();J=p.source_per_kb*p.speed_kb_min if inject else 0.
    rhs[0]+=dt*J/dx
    new=solve_banded((1,1),ab,rhs,check_finite=False)
    return new,dt*J,float(dt*dx*np.dot(k,new))


def initial(p):
    cap=np.full(p.cells,1/p.cells)
    if p.koff==0:
        b=min(p.initial_total,1.)*cap;return b,max(0.,p.initial_total-1.)
    def eq(f): return f+np.sum(cap*p.kon*f/(p.kon*f+p.koff))-p.initial_total
    f=brentq(eq,0,p.initial_total) if p.initial_total>0 else 0.
    return cap*p.kon*f/(p.kon*f+p.koff),f


def cycle(p,B=None,F=None,record=True):
    p.validate();n=p.cells;dx=p.length_kb/n
    if B is None:B,F=initial(p)
    B=np.array(B,copy=True);F=float(F);birth=float(B.sum()+F)
    C=np.full(n,1/n);s=np.zeros(n);copied=0;t=0.;source=removed=transfer=0.
    samples=np.array([0.,10.,30.,45.,60.,75.]);samples=samples[samples<=p.sphase+1e-10]
    schedule=sorted(set([p.g1,p.g1+p.sphase,p.period]+[p.g1+float(x) for x in samples]+
                        [p.g1+(i+1)*dx/p.speed_kb_min for i in range(n)]))
    snapshots=[];masserr=loaderr=0.;steps=0
    supply_rate=birth/p.period if p.synthesis else 0.
    for target in schedule:
        while t<target-1e-11:
            dt=min(p.dt_min,target-t)
            theta=B/C
            new,inj,rem=load_step(s[copied:],theta[copied:],dt,dx,p,inject=(t>=p.g1-1e-10 and t<p.g1+p.sphase-1e-10))
            s[copied:]=new;source+=inj;removed+=rem
            aff=1+p.affinity_gain*s/(p.half_load+s)
            volume=2**((t+dt)/p.period)
            B,F=binding_step(B,C,F,dt,p.kon,p.koff,aff,volume,supply_rate*dt)
            t+=dt;steps+=1
            masserr=max(masserr,abs(B.sum()+F-(birth+supply_rate*t)))
            loaderr=max(loaderr,abs(dx*s.sum()+removed+transfer-source))
        expected=int(np.floor((target-p.g1)*p.speed_kb_min/dx+1e-8))
        expected=max(0,min(n,expected))
        while copied<expected:
            i=copied;released=p.eviction*B[i];B[i]-=released;F+=released;C[i]*=2
            transfer+=dx*s[i];s[i]=0.;copied+=1
        if record and np.any(np.isclose(target,p.g1+samples,rtol=0,atol=1e-8)):
            snapshots.append(dict(time_after_initiation=float(target-p.g1),fork_kb=copied*dx,
                                  x_kb=(np.arange(n)+.5)*dx,occupancy=B/C,bound=B.copy(),capacity=C.copy(),
                                  free=F,load=s.copy(),total=B.sum()+F))
    return dict(B=B,F=F,snapshots=snapshots,mass_error=masserr,load_budget_error=loaderr,
                injected_load=source,removed_load=removed,transferred_load=transfer,steps=steps)


def periodic(p,max_cycles=25,tol=2e-6):
    """Iterate complete cycles; equal division creates the next one-copy arm.

    Synthesis maintains a fixed birth total. Finite saturation/on/off rates are
    our extension, not the original instantaneous RE algorithm.
    """
    if not p.synthesis:raise ValueError('periodic comparison requires replacement synthesis')
    B,F=initial(p);history=[]
    for generation in range(max_cycles):
        r=cycle(p,B,F,record=False);Bn,Fn=r['B']/2,r['F']/2
        delta=max(float(np.max(abs(Bn-B))*p.cells),abs(Fn-F))
        history.append(delta);B,F=Bn,Fn
        if delta<tol:break
    r=cycle(p,B,F,record=True)
    r['cycle_iterations']=len(history);r['periodic_error']=history[-1];r['periodic_converged']=history[-1]<tol
    r['periodic_history']=history;r['parameters']=asdict(p)
    return r


def band_average(x,values,lo,hi):
    """Exact integral of a cellwise-constant field, with whole-band checks."""
    x=np.asarray(x);values=np.asarray(values);dx=x[1]-x[0]
    if hi<=lo:raise ValueError('ordered band required')
    if lo<x[0]-dx/2-1e-9 or hi>x[-1]+dx/2+1e-9:return None
    w=np.maximum(0,np.minimum(x+dx/2,hi)-np.maximum(x-dx/2,lo))
    return float(w@values/(hi-lo))


def metrics(r):
    values=[]
    for z in r['snapshots']:
        x=z['x_kb'];fork=z['fork_kb']
        def avg(a,lo,hi):return band_average(x,a,fork+lo,fork+hi)
        a,b=avg(z['occupancy'],30,100),avg(z['occupancy'],200,300)
        values.append(dict(time_min=z['time_after_initiation'],near_occupancy=a,far_occupancy=b,
                           occupancy_contrast_pp=100*(a-b) if a is not None and b is not None else None,
                           behind_occupancy=avg(z['occupancy'],-150,-30),near_load=avg(z['load'],30,100),far_load=avg(z['load'],200,300),
                           free=z['free'],total=z['total']))
    return dict(cycle_iterations=r['cycle_iterations'],periodic_error=r['periodic_error'],periodic_converged=r['periodic_converged'],
                max_protein_error=r['mass_error'],max_load_budget_error=r['load_budget_error'],
                injected_load=r['injected_load'],removed_load=r['removed_load'],transferred_load=r['transferred_load'],profiles=values)


def run(out=ROOT/'results'):
    base=Parameters();cases={
      'replication_only':replace(base,source_per_kb=0.,affinity_gain=0.,feedback=0.),
      'load_no_recognition':replace(base,affinity_gain=0.,feedback=0.),
      'recognition_no_feedback':replace(base,feedback=0.),
      'coupled':base,
      'coupled_nonlocal_transport':replace(base,hopping=.3),
      'coupled_faster_exchange':replace(base,kon=30.,koff=.3),
    }
    out.mkdir(exist_ok=True,parents=True);summary={};profiles=[]
    for name,p in cases.items():
        r=periodic(p);summary[name]=dict(parameters=asdict(p),**metrics(r))
        for s in r['snapshots']:
            for j,x in enumerate(s['x_kb']):
                profiles.append(dict(case=name,time_min=s['time_after_initiation'],x_kb=x,fork_kb=s['fork_kb'],
                                     occupancy=s['occupancy'][j],load=s['load'][j],free=s['free'],total=s['total']))
        print(name,'cycles',r['cycle_iterations'],'conv',r['periodic_error'],'45min',[q for q in summary[name]['profiles'] if q['time_min']==45],flush=True)
    (out/'kinetic_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    with (out/'kinetic_profiles.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(profiles[0]));w.writeheader();w.writerows(profiles)
    return summary

if __name__=='__main__':run()
