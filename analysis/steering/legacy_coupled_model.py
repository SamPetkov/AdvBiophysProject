"""Finite-pool NAP binding coupled to an effective fork-ahead torsional load.

Illustrative mechanism test, not a fit or a linking-number-resolving simulation.
Units: x in kb, time in min, protein/site capacities in normalized count units.
Free protein is globally mixed. Only the effective load diffuses along x.
"""
from dataclasses import dataclass, asdict
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve_banded

@dataclass(frozen=True)
class Params:
    length: float = 2025.0
    speed: float = 26.0
    n: int = 405
    dt: float = 0.025
    theta0: float = 0.5
    free_ratio: float = 0.3
    tau_bind: float = 10.0
    eviction: float = 1.0
    supply: float = 0.0
    diffusion: float = 2000.0
    injection: float = 26.0
    basal_removal: float = 0.1
    feedback_removal: float = 0.4
    affinity: float = 3.0
    tau_mech: float = 5.0
    occupancy_gain: float = 0.2
    load_gain: float = 0.05

    def validate(self):
        if self.n < 4 or int(self.n) != self.n:
            raise ValueError("n must be an integer >= 4")
        for name in ("length", "speed", "dt", "free_ratio", "tau_bind", "tau_mech"):
            if not np.isfinite(getattr(self, name)) or getattr(self, name) <= 0:
                raise ValueError(f"{name} must be finite and positive")
        if not 0 < self.theta0 < 1 or not 0 <= self.eviction <= 1:
            raise ValueError("Require 0 < theta0 < 1 and 0 <= eviction <= 1")
        for name in ("supply", "diffusion", "injection", "basal_removal", "feedback_removal", "affinity"):
            if not np.isfinite(getattr(self, name)) or getattr(self, name) < 0:
                raise ValueError(f"{name} must be finite and nonnegative")
        if not all(np.isfinite(v) for v in asdict(self).values()):
            raise ValueError("All parameters must be finite")


def binding_step(bound, sites, total, volume, on_rate, off_rate, dt):
    """Implicit global-pool reaction step; no clipping of invalid states.

    Solve V*c + sum_i (B_i + dt*a_i*c*S_i)/(1+dt*(koff+a_i*c)) = N.
    The left side increases strictly with c. Its unique nonnegative root
    gives 0 <= B_new <= S and protein conservation to root-solver tolerance.
    """
    if dt < 0 or volume <= 0 or total < 0 or off_rate < 0:
        raise ValueError("Invalid reaction parameters")
    if np.any(bound < 0) or np.any(bound > sites) or np.any(on_rate < 0):
        raise ValueError("Invalid occupancy or association rate")
    if bound.sum() > total + 1e-12:
        raise ValueError("Bound protein exceeds available protein")
    def update(c):
        return (bound + dt * on_rate * c * sites) / (1 + dt * (off_rate + on_rate * c))
    def balance(c):
        return volume * c + update(c).sum() - total
    c = brentq(balance, 0.0, total / volume, xtol=1e-14, rtol=1e-14) if total else 0.0
    return update(c), c


def load_step(load, occupancy, first, p, dt, dx):
    """Backward Euler diffusion/removal on unreplicated cells, no-flux ends.

    Injection is a boundary flux into the first unreplicated cell, not a
    prescribed spatial load profile. Fork passage removes that cell's load
    separately. The returned removed amount is the integrated bulk sink.
    """
    m = len(load) - first
    if m <= 0:
        return load.copy(), 0.0
    rate = p.basal_removal + p.feedback_removal * occupancy[first:]
    d = p.diffusion * dt / dx**2
    diag = 1 + dt * rate + 2*d
    diag[0] -= d
    diag[-1] -= d
    ab = np.zeros((3, m)); ab[1] = diag
    ab[0, 1:] = -d; ab[2, :-1] = -d
    rhs = load[first:].copy(); rhs[0] += p.injection * dt / dx
    new = load.copy(); new[first:] = solve_banded((1, 1), ab, rhs)
    return new, float(dt * dx * (rate @ new[first:]))


def average_window(x, values, lo, hi, dx):
    w = np.maximum(0., np.minimum(x+dx/2, hi)-np.maximum(x-dx/2, lo))
    if w.sum() <= 0:
        return float("nan")
    return float(w @ values / w.sum())


def simulate(p=Params(), times=(10., 30., 45., 60.)):
    """Event-aligned first-order split scheme, checked by dt/grid refinement.

    Capacity doubles at a cell-centre passage. Evicted bound protein is
    returned to the global pool. Effective load on a crossed cell is cleared
    and counted in a separate fork-loss ledger, not claimed conserved.
    Extension_proxy is a declared constitutive filter, NOT Harju's E_n.
    """
    p.validate(); times=np.asarray(times, dtype=float)
    if len(times)==0 or not np.all(np.isfinite(times)) or times[0] <= 0 or np.any(np.diff(times)<=0):
        raise ValueError("times must be finite, positive, strictly increasing")
    if times[-1]*p.speed >= p.length:
        raise ValueError("Stop before replication reaches the end of the arm")
    dx=p.length/p.n; x=(np.arange(p.n)+.5)*dx
    sites=np.full(p.n,1/p.n); bound=p.theta0*sites
    volume=p.free_ratio*p.theta0; total=volume+p.theta0
    initial_total=total; c=1.; load=np.zeros(p.n); e=np.zeros(p.n)
    occupancy_response=np.zeros(p.n); load_response=np.zeros(p.n)
    k_on=p.theta0/p.tau_bind; k_off=(1-p.theta0)/p.tau_bind
    first=0; t=0.; bulk_loss=0.; fork_loss=0.; injected=0.; supplied=0.
    max_protein_error=0.; max_load_error=0.; min_free=volume
    snapshots=[]; metrics=[]
    for target in times:
        while t < target-1e-11:
            event=x[first]/p.speed
            h=min(p.dt, target-t, event-t)
            if h > 1e-12:
                # Lie splitting; load/removal use the pre-reaction occupancy.
                load, loss=load_step(load,bound/sites,first,p,h,dx)
                bulk_loss+=loss; injected+=p.injection*h
                exponent=p.affinity*load
                if exponent.max()>600:
                    raise FloatingPointError("Affinity exponent exceeds safe range")
                bound,c=binding_step(bound,sites,total,volume,k_on*np.exp(exponent),k_off,h)
                decay=np.exp(-h/p.tau_mech)
                occupancy_response=decay*occupancy_response+(1-decay)*(1-bound/sites/p.theta0)
                load_response=decay*load_response+(1-decay)*load
                e=p.occupancy_gain*occupancy_response-p.load_gain*load_response
                t+=h
            if abs(t-event) < 1e-10:
                # Explicit protein-conserving event. No mechanical jump imposed.
                bound[first]*=1-p.eviction
                added=p.supply*p.theta0*sites[first]
                total+=added; supplied+=added; sites[first]*=2
                c=(total-bound.sum())/volume
                fork_loss+=load[first]*dx; load[first]=0.; first+=1
            max_protein_error=max(max_protein_error,abs(volume*c+bound.sum()-initial_total-supplied))
            max_load_error=max(max_load_error,abs(dx*load.sum()+bulk_loss+fork_loss-injected))
            min_free=min(min_free,volume*c)
            if min(bound.min(),(sites-bound).min(),load.min(),c)<-1e-10:
                raise FloatingPointError("Positivity/capacity violation")
        rel=bound/sites/p.theta0-1.; front=first*dx
        # Use the discrete interface for windows: otherwise a partly crossed
        # bin contaminates the ahead window with already-evicted DNA.
        ahead=average_window(x,rel,front,front+100,dx)
        background=average_window(x,rel,front+250,front+450,dx)
        behind=average_window(x,rel,front-100,front,dx)
        metrics.append(dict(time_min=float(t),front_grid_kb=front,front_exact_kb=p.speed*t,ahead_occupancy=ahead,background_occupancy=background,
            localized_excess=ahead-background,behind_occupancy=behind,
            ahead_load=average_window(x,load,front,front+100,dx),
            behind_load=average_window(x,load,front-100,front,dx),
            ahead_proxy=average_window(x,e,front,front+100,dx),
            behind_proxy=average_window(x,e,front-100,front,dx),
            ahead_occ_response=average_window(x,occupancy_response,front,front+100,dx),
            behind_occ_response=average_window(x,occupancy_response,front-100,front,dx),
            ahead_load_response=average_window(x,load_response,front,front+100,dx),
            behind_load_response=average_window(x,load_response,front-100,front,dx),
            free_concentration=c,
            total_protein=total,bulk_load_loss=bulk_loss,fork_load_loss=fork_loss,injected_load=injected))
        snapshots.append(dict(time_min=float(t),x_kb=x.copy(),relative_kb=x-front,
            occupancy=bound/sites,relative_occupancy=rel,load=load.copy(),extension_proxy=e.copy(),
            occupancy_response=occupancy_response.copy(),load_response=load_response.copy()))
    return dict(params=asdict(p),metrics=metrics,snapshots=snapshots,
        checks=dict(max_protein_error=max_protein_error,max_load_error=max_load_error,min_free=min_free))


def ahead_decay_length(diffusion, speed, removal):
    """D*s''+v*s'-k*s=0 on xi>0: s proportional to exp(-xi/ell)."""
    return 2*diffusion/(speed+np.sqrt(speed**2+4*diffusion*removal))
