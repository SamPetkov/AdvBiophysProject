"""Matched-affinity kinetic controls for the chromosome NAP/load pilot.

Extension of analysis/chromosome_progress_20261028/kinetics.py, not a new
mechanical model. No chromosome geometry or explicit twist/writhe is fitted.
alpha=1 enhances association; alpha=0 slows dissociation. Both give the same
clamped-load equilibrium affinity. Rates and load law are illustrative.
"""
from dataclasses import dataclass, asdict
from pathlib import Path
import importlib.util
import sys
import numpy as np
from scipy.optimize import brentq

BASE_PATH = Path(__file__).resolve().parents[1] / 'chromosome_progress_20261028' / 'kinetics.py'
spec = importlib.util.spec_from_file_location('_harju_kinetics_20261028', BASE_PATH)
base = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = base
spec.loader.exec_module(base)

@dataclass(frozen=True)
class Parameters(base.Parameters):
    alpha: float = 1.
    fast: bool = False

    def validate(self):
        super().validate()
        if not np.isfinite(self.alpha) or not 0 <= self.alpha <= 1:
            raise ValueError('alpha must be in [0,1]')


def binding_rates(a, kon, koff, alpha):
    """K_plus=kon*a**alpha, K_minus=koff*a**(alpha-1)."""
    a = np.asarray(a, dtype=float)
    if not np.isfinite(a).all() or np.any(a <= 0) or not np.isfinite([kon,koff,alpha]).all():
        raise ValueError('finite positive affinity and finite rates required')
    if min(kon,koff) < 0 or not 0 <= alpha <= 1:
        raise ValueError('nonnegative rates and alpha in [0,1] required')
    return kon*a**alpha, koff*a**(alpha-1)


def step(B, C, F, dt, on, off, volume=1., supply=0.):
    """Backward Euler binding, one monotone scalar free-pool equation.

    On rates multiply free concentration F/volume. B and C are counts summed
    across DNA copies. The update preserves 0<=B<=C and total F+sum(B).
    """
    B,C = np.asarray(B,float),np.asarray(C,float)
    on,off = np.broadcast_to(np.asarray(on,float),B.shape),np.broadcast_to(np.asarray(off,float),B.shape)
    if B.ndim!=1 or C.shape!=B.shape or np.any(B<0) or np.any(B>C) or np.any(C<=0):
        raise ValueError('invalid counts/capacities')
    if not np.isfinite(np.r_[B,C,on,off,F,dt,volume,supply]).all() or min(F,dt,supply)<0 or volume<=0 or np.any(on<0) or np.any(off<0):
        raise ValueError('invalid rates/pool/time')
    total = float(F+B.sum()+supply)
    if not np.isfinite(total):
        raise ValueError('total protein overflows floating-point range')
    if dt == 0:
        return B.copy(), float(F+supply)
    if total == 0:
        return B.copy(), 0.
    # Solve for the dimensionless fraction x=F_new/total. Absolute tolerances
    # in protein units otherwise make results depend on the arbitrary unit.
    rate = dt*on/volume
    den0 = 1+dt*off
    rtotal = rate*total
    rcap = rate*C
    bfrac = B/total
    if not np.isfinite(np.r_[rate,den0,rtotal,rcap]).all():
        raise ValueError('binding coefficients overflow; rescale time/rate units')
    def fractions(x):
        return (bfrac+rcap*x)/(den0+rtotal*x)
    def balance(x):
        return x+fractions(x).sum()-1.
    if balance(0.) >= 0:
        x = 0.
    else:
        x = brentq(balance, 0., 1., xtol=4*np.finfo(float).eps,
                   rtol=4*np.finfo(float).eps)
    new_B = total*fractions(x)
    new_F = total*float(x)
    if abs((new_B.sum()+new_F)/total-1.) > 256*np.finfo(float).eps:
        raise RuntimeError('binding solve failed its relative conservation check')
    return new_B, new_F


def clamped_equilibrium(capacity, total, affinity, kon, koff, volume=1.):
    """Unique finite-pool equilibrium for positive on/off rates; no alpha."""
    C,a=np.asarray(capacity,float),np.asarray(affinity,float)
    if C.shape!=a.shape or C.ndim!=1 or np.any(C<=0) or np.any(a<=0) or total<0 or min(kon,koff,volume)<=0 or not np.isfinite(np.r_[C,a,total,kon,koff,volume]).all():
        raise ValueError('invalid equilibrium parameters')
    if total == 0:
        return np.zeros_like(C), 0.
    # An equilibrium solve needs the same dimensionless-root treatment.
    k = kon*a/(koff*volume)
    kc, kt = k*C, k*total
    if not np.isfinite(np.r_[k,kc,kt]).all():
        raise ValueError('equilibrium coefficients overflow')
    def fractions(x): return kc*x/(1+kt*x)
    x = brentq(lambda x: x+fractions(x).sum()-1., 0., 1.,
               xtol=4*np.finfo(float).eps, rtol=4*np.finfo(float).eps)
    return total*fractions(x), float(total*x)


def pulse_response(t, a=7., association=.015, dissociation=.03, alpha=1., exposure=4.):
    """Exact single-site pulse at CLAMPED free concentration, initially equilibrated.

    association is kon*c, a first-order rate. The affinity pulse lasts exposure;
    both channels return to the same basal rates after the pulse. No fitted data.
    """
    t=np.asarray(t,float)
    if np.any(t<0) or min(a,association,dissociation,exposure)<=0 or not np.isfinite(np.r_[t,a,association,dissociation,exposure]).all():
        raise ValueError('positive finite pulse parameters and nonnegative time required')
    on,off=binding_rates(a,association,dissociation,alpha)
    theta0=association/(association+dissociation)
    eq=on/(on+off); rate=on+off
    # Both exponents are non-positive; np.where would evaluate an overflowing
    # unused release branch when exposure is much greater than the sample time.
    on_time=np.minimum(t,exposure)
    off_time=np.maximum(t-exposure,0.)
    return theta0+(eq-theta0)*(-np.expm1(-rate*on_time))*np.exp(
        -(association+dissociation)*off_time)


def cycle(p, B=None, F=None, record=True):
    """Same event schedule/source/volume/reset as pinned pilot, extended rate split.

    Parent-domain load removed by replication is a transfer LEDGER, not an
    explicit daughter-DNA topology model. All state snapshots are copied.
    """
    p.validate(); n=p.cells; dx=p.length_kb/n
    if B is None: B,F=base.initial(p)
    B=np.array(B,float,copy=True); F=float(F)
    if B.shape!=(n,) or not np.isfinite(np.r_[B,F]).all() or F<0 or np.any((B<0)|(B>1/n+1e-12)):
        raise ValueError('invalid one-copy birth state')
    birth=float(B.sum()+F)
    C=np.full(n,1/n); s=np.zeros(n); copied=0; t=0.; source=removed=transfer=0.
    samples=np.array([0.,10.,30.,45.,60.,75.]); samples=samples[samples<=p.sphase+1e-10]
    schedule=sorted(set([p.g1,p.g1+p.sphase,p.period]+[p.g1+float(x) for x in samples]+
                        [p.g1+(i+1)*dx/p.speed_kb_min for i in range(n)]))
    snapshots=[]; masserr=loaderr=0.; steps=0
    supply_rate=birth/p.period if p.synthesis else 0.
    for target in schedule:
        while t<target-1e-11:
            dt=min(p.dt_min,target-t)
            inject=(t>=p.g1-1e-10 and t<p.g1+p.sphase-1e-10)
            volume=2**((t+dt)/p.period)
            if p.fast:
                from fast_step import advance
                B,F,s,inj,rem=advance(B,C,F,s,copied,dt,dx,volume,supply_rate*dt,
                    p.kon,p.koff,p.affinity_gain,p.half_load,p.diffusivity,
                    p.basal_removal,p.feedback,p.hopping,
                    p.source_per_kb*p.speed_kb_min if inject else 0.,p.alpha)
            else:
                new,inj,rem=base.load_step(s[copied:],(B/C)[copied:],dt,dx,p,inject=inject)
                s[copied:]=new
                a=1+p.affinity_gain*s/(p.half_load+s)
                on,off=binding_rates(a,p.kon,p.koff,p.alpha)
                B,F=step(B,C,F,dt,on,off,volume,supply_rate*dt)
            source+=inj; removed+=rem
            t+=dt; steps+=1
            masserr=max(masserr,abs(B.sum()+F-(birth+supply_rate*t)))
            loaderr=max(loaderr,abs(dx*s.sum()+removed+transfer-source))
        expected=max(0,min(n,int(np.floor((target-p.g1)*p.speed_kb_min/dx+1e-8))))
        while copied<expected:
            i=copied; released=p.eviction*B[i]; B[i]-=released; F+=released; C[i]*=2
            transfer+=dx*s[i]; s[i]=0.; copied+=1
        if record and np.any(np.isclose(target,p.g1+samples,rtol=0,atol=1e-8)):
            snapshots.append(dict(time_after_initiation=float(target-p.g1),fork_kb=copied*dx,
                x_kb=(np.arange(n)+.5)*dx,occupancy=(B/C).copy(),bound=B.copy(),capacity=C.copy(),
                free=F,load=s.copy(),total=B.sum()+F))
    return dict(B=B,F=F,snapshots=snapshots,mass_error=masserr,load_budget_error=loaderr,
        injected_load=source,removed_load=removed,transferred_load=transfer,steps=steps)


def periodic(p,max_cycles=25,tol=2e-6,require_converged=True):
    """Iterate inherited birth states; fail rather than silently use a transient."""
    if type(max_cycles) is not int or max_cycles < 1:
        raise ValueError("max_cycles must be a positive integer")
    if not np.isfinite(tol) or tol <= 0:
        raise ValueError("periodic tolerance must be finite and positive")
    if not p.synthesis: raise ValueError('periodic cycling requires replacement synthesis')
    B,F=base.initial(p); history=[]
    for _ in range(max_cycles):
        r=cycle(p,B,F,record=False); Bn,Fn=r['B']/2,r['F']/2
        delta=max(float(np.max(abs(Bn-B))*p.cells),abs(Fn-F))
        history.append(delta); B,F=Bn,Fn
        if delta<tol: break
    if require_converged and history[-1] >= tol:
        raise RuntimeError(f'Birth distribution did not converge after {max_cycles} cycles; residual={history[-1]:.6g}')
    r=cycle(p,B,F,record=True)
    r.update(cycle_iterations=len(history),periodic_error=history[-1],
        periodic_converged=history[-1]<tol,periodic_history=history,parameters=asdict(p),
        birth_B=B.copy(),birth_F=F)
    return r
