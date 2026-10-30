"""Finite-pool tests of matched recruitment and explicit release protocols.

A measurement-design extension, NOT a fit to GapR kinetics or Harju geometry.
Normalized bound/free/exported protein amounts are evolved simultaneously.
Affinity reset, protein washout and combined reset are different interventions.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from typing import Literal
import numpy as np
from scipy.integrate import solve_ivp

Protocol = Literal['affinity_reset', 'protein_washout', 'combined_reset', 'affinity_decay', 'sustained']
PROTOCOLS = ('affinity_reset', 'protein_washout', 'combined_reset', 'affinity_decay', 'sustained')

@dataclass(frozen=True)
class Experiment:
    initial_occupancy: float = 1/3
    free_to_bound: float = 1.
    affinity: float = 7.
    duration_min: float = 4.
    end_min: float = 40.
    target_fraction: float = 1.
    basal_off_per_min: float = .03
    affinity_decay_min: float = 2.

    def validate(self) -> None:
        x=np.asarray(list(asdict(self).values()), dtype=float)
        if not np.isfinite(x).all():
            raise ValueError('All parameters must be finite')
        if not 0 < self.initial_occupancy < 1 or not 0 < self.target_fraction <= 1:
            raise ValueError('Require 0<initial_occupancy<1 and 0<target_fraction<=1')
        if min(self.free_to_bound, self.duration_min, self.basal_off_per_min, self.affinity_decay_min)<=0:
            raise ValueError('Pool ratio, times and basal off rate must be positive')
        if self.affinity<1 or self.end_min<=self.duration_min:
            raise ValueError('Require affinity>=1 and end_min>duration_min')

    @property
    def capacities(self) -> np.ndarray:
        self.validate()
        return np.array([1.]) if self.target_fraction==1 else np.array([self.target_fraction, 1-self.target_fraction])

    @property
    def free0(self) -> float:
        return self.free_to_bound*self.initial_occupancy

    @property
    def basal_on(self) -> float:
        # V=1; concentrations and amounts use the specified normalized units.
        return self.basal_off_per_min*self.initial_occupancy / (self.free0*(1-self.initial_occupancy))

    @property
    def initial_state(self) -> np.ndarray:
        # bound counts, free count, irreversibly exported count
        return np.r_[self.capacities*self.initial_occupancy, self.free0, 0.]


def matching_multiplier(affinity: float, alpha: float) -> float:
    """Match both target-site rates during the sustained affinity plateau."""
    if not np.isfinite([affinity,alpha]).all() or affinity<1 or not 0<=alpha<=1:
        raise ValueError('Require finite affinity>=1 and 0<=alpha<=1')
    return float(affinity**(1-alpha))


def rate_arrays(p: Experiment, alpha: float, target_affinity: float, multiplier: float | None=None):
    p.validate()
    if not np.isfinite([alpha,target_affinity]).all() or not 0<=alpha<=1 or target_affinity<1:
        raise ValueError('Invalid alpha or target affinity')
    q=matching_multiplier(p.affinity,alpha) if multiplier is None else float(multiplier)
    if not np.isfinite(q) or q<=0:
        raise ValueError('Multiplier must be positive and finite')
    a=np.ones(len(p.capacities)); a[0]=target_affinity
    return q*p.basal_on*a**alpha, q*p.basal_off_per_min*a**(alpha-1)


def rhs(state: np.ndarray, capacity: np.ndarray, on: np.ndarray, off: np.ndarray, washout: bool=False):
    """No clipping: numerical bounds and accounting are checked after integration."""
    bound=state[:-2]; free=state[-2]
    change= -off*bound if washout else on*free*(capacity-bound)-off*bound
    return np.r_[change, 0. if washout else -change.sum(), -change.sum() if washout else 0.]


def simulate(p: Experiment, alpha: float, protocol: Protocol,
             times: np.ndarray | None=None, *, method: str='DOP853',
             rtol: float=2e-10, atol: float=2e-12,
             multiplier: float | None=None) -> dict:
    """Integrate on and off phases separately, hitting the switch exactly.

    protein_washout: remove free protein but MAINTAIN high target affinity.
    affinity_reset: reset affinity but RETAIN the finite protein pool.
    combined_reset: remove free protein AND reset affinity.
    affinity_decay: retain pool; affinity returns exponentially, prescribed tau.
    sustained: no intervention at the nominal switch time.

    Washout records the free pool removed at the switch and all subsequent
    unbinding in an export ledger; detached proteins cannot rebind. This is an
    ideal flow-through/sink limit, not a closed chamber with free0 set to zero.
    """
    p.validate()
    if protocol not in PROTOCOLS:
        raise ValueError(f'Unknown protocol {protocol!r}')
    if not np.isfinite([rtol,atol]).all() or min(rtol,atol)<=0:
        raise ValueError('Positive finite tolerances required')
    t=np.linspace(0,p.end_min,401) if times is None else np.asarray(times,float)
    if t.ndim!=1 or t.size==0 or not np.isfinite(t).all() or np.any(t<0) or np.any(t>p.end_min) or np.any(np.diff(t)<0):
        raise ValueError('Sorted finite times must lie in [0,end_min]')
    cap=p.capacities
    on,off=rate_arrays(p,alpha,p.affinity,multiplier)
    first=solve_ivp(lambda t,y: rhs(y,cap,on,off), (0,p.duration_min), p.initial_state,
                    method=method,rtol=rtol,atol=atol,dense_output=True)
    if not first.success: raise RuntimeError(first.message)
    switch_before=first.sol(p.duration_min)
    switch_after=switch_before.copy()
    washed=protocol in ('protein_washout','combined_reset')
    if washed:
        switch_after[-1]+=switch_after[-2];switch_after[-2]=0.
    def after(t,y):
        if protocol in ('affinity_reset','combined_reset'): a=1.
        elif protocol=='affinity_decay': a=1+(p.affinity-1)*np.exp(-(t-p.duration_min)/p.affinity_decay_min)
        else: a=p.affinity
        on2,off2=rate_arrays(p,alpha,a,multiplier)
        return rhs(y,cap,on2,off2,washed)
    second=solve_ivp(after,(p.duration_min,p.end_min),switch_after,
                     method=method,rtol=rtol,atol=atol,dense_output=True)
    if not second.success: raise RuntimeError(second.message)
    state=np.empty((len(t),len(switch_before)))
    pre=t<p.duration_min
    if np.any(pre):state[pre]=first.sol(t[pre]).T
    if np.any(~pre):state[~pre]=second.sol(t[~pre]).T
    amount=p.initial_state.sum()
    budget=float(np.max(np.abs(state.sum(axis=1)-amount))/amount)
    lower=float(np.min(state)); upper=float(np.max(state[:,:-2]-cap))
    if lower < -100*atol or upper>100*atol or budget>1e-8:
        raise RuntimeError(f'Unphysical output: lower={lower}, upper={upper}, relative budget={budget}')
    return dict(times=t, occupancy=state[:,:-2]/cap, free=state[:,-2], exported=state[:,-1],
                state=state, switch_before=switch_before, switch_after=switch_after,
                max_relative_budget_error=budget, alpha=alpha, protocol=protocol,
                parameters=asdict(p), method=method, rtol=rtol, atol=atol,
                function_evaluations=first.nfev+second.nfev)


def homogeneous_exact(times, initial_bound: float, total: float, on: float, off: float):
    """Exact one-site-class closed-pool Riccati solution; unit site capacity, V=1."""
    t=np.asarray(times,float)
    if not np.isfinite(np.r_[t,initial_bound,total,on,off]).all() or np.any(t<0) or min(total,on,off)<=0 or not 0<=initial_bound<=min(1.,total):
        raise ValueError('Invalid exact closed-pool parameters')
    linear=on*(total+1)+off
    gap=np.sqrt(linear**2-4*on**2*total)
    low=2*on*total/(linear+gap)
    high=(linear+gap)/(2*on)
    w=(initial_bound-low)/(initial_bound-high)*np.exp(-gap*t)
    return (low-w*high)/(1-w)
