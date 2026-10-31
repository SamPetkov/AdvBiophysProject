"""Conditional fork-generated winding/clearance accounting.

This model is a FIXED representative control volume, not exact Lk conservation
for a replicating/branched chromosome. T measures excess turn-equivalents.

Do not identify its 'retained fraction' or clearance rate with experimental
estimates. The source speed and target 5% excess sigma are for scale comparisons.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import exp, expm1, isfinite
import numpy as np

BP_PER_TURN = 10.5


def turns_per_second(v_kb_min: float, bp_per_turn: float=BP_PER_TURN) -> float:
    if not (isfinite(v_kb_min) and v_kb_min >= 0 and bp_per_turn > 0):
        raise ValueError("Nonnegative fork speed and positive DNA helical repeat required")
    return 1000*v_kb_min/(60*bp_per_turn)


def stress_inventory(target_delta_sigma: float, domain_kb:float, bp_per_turn:float=BP_PER_TURN)->float:
    if not (isfinite(target_delta_sigma) and target_delta_sigma>=0 and isfinite(domain_kb) and domain_kb>0 and bp_per_turn>0):
        raise ValueError("Invalid target/domain/helical repeat")
    return target_delta_sigma*domain_kb*1000/bp_per_turn


def source_turns_per_min(v_kb_min:float, retained_fraction:float, bp_per_turn:float=BP_PER_TURN)->float:
    if not (isfinite(retained_fraction) and 0<=retained_fraction<=1):
        raise ValueError("Retained fraction must lie in [0,1]")
    return 60*retained_fraction*turns_per_second(v_kb_min,bp_per_turn)


def no_sink_build_seconds(target_delta_sigma:float,domain_kb:float,v_kb_min:float,retained_fraction:float)->float:
    source=source_turns_per_min(v_kb_min,retained_fraction)
    if source == 0:
        return float('inf') if target_delta_sigma else 0.
    return 60*stress_inventory(target_delta_sigma,domain_kb)/source


def steady_sigma(v_kb_min:float,domain_kb:float,retained_fraction:float,
                 k_topo_min:float,k_export_min:float=0.)->float:
    k=k_topo_min+k_export_min
    if not (isfinite(k_topo_min) and isfinite(k_export_min) and k_topo_min>=0 and k_export_min>=0):
        raise ValueError("Clearance rates must be nonnegative and finite")
    if k==0:
        return float('inf') if source_turns_per_min(v_kb_min,retained_fraction)>0 else 0.
    t=source_turns_per_min(v_kb_min,retained_fraction)/k
    return t*BP_PER_TURN/(domain_kb*1000)


def depletion_ratio(v_wt:float,v_dep:float,k_wt:float,k_dep:float)->float:
    if not (v_wt>0 and v_dep>0 and k_wt>0 and k_dep>0 and all(map(isfinite,(v_wt,v_dep,k_wt,k_dep)))):
        raise ValueError("Ratios require positive finite speeds and rates")
    return (v_dep/v_wt)/(k_dep/k_wt)


@dataclass(frozen=True)
class Interval:
    duration_min: float
    speed_kb_min: float
    retention: float
    k_topo_min: float
    k_export_min: float

    def validate(self):
        if not (isfinite(self.duration_min) and self.duration_min>=0):
            raise ValueError("Invalid interval duration")
        _=source_turns_per_min(self.speed_kb_min,self.retention)
        if not all(isfinite(z) and z>=0 for z in (self.k_topo_min,self.k_export_min)):
            raise ValueError("Invalid clearance")


def propagate(state:tuple[float,float,float,float], block:Interval)->tuple[float,float,float,float]:
    """Exact positive solution and exact cumulative routing over one constant-rate block.

    State = (stored_turns, topoisomerase_removed_turns,
             exported_turns, cumulative_generated_turns).
    """
    block.validate()
    T, R, X, P=state
    if not all(isfinite(z) and z>=0 for z in state):
        raise ValueError("Turn inventories must be nonnegative finite values")
    t=block.duration_min
    j=source_turns_per_min(block.speed_kb_min,block.retention)
    k=block.k_topo_min+block.k_export_min
    if k==0:
        remaining=T+j*t
        area=T*t+0.5*j*t*t
    else:
        x=-expm1(-k*t)  # stable for very small k*t
        remaining=T*(1-x)+j*x/k
        area=T*x/k+j*(t-x/k)/k
    a=(remaining,R+block.k_topo_min*area,X+block.k_export_min*area,P+j*t)
    if min(a)<-1e-8:
        raise AssertionError("Nonphysical inventory")
    return a


def trajectory(blocks:list[Interval],initial=(0.,0.,0.,0.)):
    states=[tuple(float(x) for x in initial)]
    for block in blocks:
        states.append(propagate(states[-1],block))
    return states


def normalized_structural_release(t_seconds,topological_tau_s:float,geometry_tau_s:float):
    """Exact 2-stage response after source removed at a pre-equilibrated state.

    This is an illustration of non-identifiability, NOT a chromosomal fit.
    Normalized extension follows the two-stage convolution with u(0)=e(0)=1.
    """
    if not (topological_tau_s>0 and geometry_tau_s>0):
        raise ValueError("Positive times required")
    t=np.asarray(t_seconds,float)
    if not np.isfinite(t).all() or (t<0).any():
        raise ValueError("Valid nonnegative time required")
    a=1/topological_tau_s; b=1/geometry_tau_s
    if abs(a-b)<1e-9*max(a,b):
        z=.5*(a+b)*t
        return (1+z)*np.exp(-z)
    return (a*np.exp(-b*t)-b*np.exp(-a*t))/(a-b)
