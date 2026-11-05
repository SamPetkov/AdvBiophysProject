"""Conservative, finite-parent-domain controls for fork-generated turn-equivalents.

This module is NOT a topology-resolved replication model. We use a uniform,
well-mixed unreplicated parent interval and a hypothetical stress inventory.
Two forks traverse its endpoints. Source, chemical removal, nonchemical export
and material sweep are each recorded. DNA twist, writhe, precatenanes and
individual topological barriers are not explicitly modeled.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import isfinite
import numpy as np
from scipy.integrate import solve_ivp

BP_PER_TURN = 10.5


@dataclass(frozen=True)
class Parameters:
    length0_kb: float = 4050.0
    speed_per_fork_kb_min: float = 25.0
    retained_fraction: float = 0.01
    k_topo_min: float = 0.05
    k_other_export_min: float = 0.0
    sweep_export_fraction: float = 1.0
    initial_excess_sigma: float = 0.0

    def check(self):
        p = vars(self)
        if not all(isfinite(x) for x in p.values()):
            raise ValueError('All parameters must be finite')
        if self.length0_kb <= 0 or self.speed_per_fork_kb_min < 0:
            raise ValueError('Length must be positive and speeds nonnegative')
        if not 0 <= self.retained_fraction <= 1 or not 0 <= self.sweep_export_fraction <= 1:
            raise ValueError('Fractions must lie in [0,1]')
        if min(self.k_topo_min, self.k_other_export_min, self.initial_excess_sigma) < 0:
            raise ValueError('Rates and initial excess density must be nonnegative')


def parent_length(t_min, p: Parameters):
    p.check()
    v = p.speed_per_fork_kb_min
    L = p.length0_kb - 2*v*np.asarray(t_min, float)
    if not np.isfinite(L).all() or np.any(L <= 0):
        raise ValueError('Parent interval exhausted: stop strictly before termination')
    return L


def termination_time(p: Parameters):
    p.check()
    if p.speed_per_fork_kb_min == 0:
        return float('inf')
    return p.length0_kb/(2*p.speed_per_fork_kb_min)


def source_turns_per_min(p: Parameters):
    p.check()
    return 2*p.retained_fraction*1000*p.speed_per_fork_kb_min/BP_PER_TURN


def initial_turns(p: Parameters):
    return p.initial_excess_sigma*p.length0_kb*1000/BP_PER_TURN


def density_from_turns(turns, length_kb):
    return np.asarray(turns)*BP_PER_TURN/(1000*np.asarray(length_kb))


def rhs(t, y, p: Parameters):
    """(T,R,X_chem,X_sweep,P): retained, chemically removed, exported, swept, produced.

    T+R+X_chem+X_sweep=P+T(0), with no sources/sinks hidden.
    """
    L=float(parent_length(t,p))
    v=p.speed_per_fork_kb_min
    T=y[0]
    swept_rate=p.sweep_export_fraction*(2*v/L)*T
    chemical=p.k_topo_min*T
    exported=p.k_other_export_min*T
    gen=source_turns_per_min(p)
    return np.array([gen-chemical-exported-swept_rate, chemical, exported, swept_rate, gen],float)


def solve(p: Parameters, times_min, *, rtol=1e-11, atol=1e-12):
    t=np.asarray(times_min,float)
    if t.ndim!=1 or t.size<2 or not np.isfinite(t).all() or t[0]<0 or np.any(np.diff(t)<=0):
        raise ValueError('Times must be a strictly increasing finite nonnegative vector')
    if t[0]!=0:
        raise ValueError('Start at zero to preserve initial-inventory provenance')
    parent_length(t,p)
    T0=initial_turns(p)
    sol=solve_ivp(lambda s,y:rhs(s,y,p),(0.,float(t[-1])),[T0,0.,0.,0.,0.],
                  t_eval=t,method='DOP853',rtol=rtol,atol=atol)
    if not sol.success:raise RuntimeError(sol.message)
    T,R,Xc,Xs,P=sol.y
    L=parent_length(t,p)
    sigma=density_from_turns(T,L)
    maxbudget=float(np.max(np.abs(T+R+Xc+Xs-(P+T0))))
    return dict(t=t,length=L,T=T,removed=R,exported=Xc,swept=Xs,produced=P,
                sigma=sigma,highest_budget_error_turns=maxbudget,initial_T=T0)


def analytic_no_sink_sigma(length_kb,p:Parameters):
    """Exact k_topo=k_other_export=0 solution for constant fork speed and eta."""
    p.check()
    if p.k_topo_min!=0 or p.k_other_export_min!=0:
        raise ValueError('Only zero chemical and other-export rates')
    L=np.asarray(length_kb,float)
    if not np.isfinite(L).all() or np.any(L<=0) or np.any(L>p.length0_kb):raise ValueError('Invalid length')
    # Stable complete-export limit: avoid subtraction of O(1/(1-eta)) terms.
    z = np.log1p((p.length0_kb-L)/L)
    q = 1-p.sweep_export_fraction
    if q == 0:
        return p.initial_excess_sigma+p.retained_fraction*z
    return p.initial_excess_sigma*np.exp(q*z)+p.retained_fraction*np.expm1(q*z)/q


def instantaneous_required_clearance(p: Parameters, t_min, target_sigma: float):
    """k_topo+k_other_export required for d(sigma)/dt=0 *at an instant*.

    This is a necessary instantaneous balance, not a trajectory calibration.
    """
    if not (isfinite(target_sigma) and target_sigma>0):raise ValueError('Need positive target')
    L=parent_length(t_min,p)
    v=p.speed_per_fork_kb_min
    return (2*v/L)*(p.retained_fraction/target_sigma+1-p.sweep_export_fraction)


def local_fixed_domain_sigma(t_min, p:Parameters, domain_kb=10., *, initial_sigma=0.):
    """Local, constant-length fork-window comparator, one source, fixed rates.

    Assumes a fresh representative topological domain of fixed length L; does
    not implement movement/reset of its sequence or an evolving chromosome.
    No sweep flux. Use ratios after standardising the same start time.
    """
    if not (isfinite(domain_kb) and domain_kb>0 and isfinite(initial_sigma) and initial_sigma>=0):
        raise ValueError('Positive domain and nonnegative initial excess required')
    t=np.asarray(t_min,float)
    if np.any(t<0) or not np.isfinite(t).all():raise ValueError('Invalid times')
    k=p.k_topo_min+p.k_other_export_min
    A=p.retained_fraction*p.speed_per_fork_kb_min/domain_kb
    if k==0:
        return initial_sigma+A*t
    return initial_sigma*np.exp(-k*t)+(A/k)*(-np.expm1(-k*t))


def sigma_rhs(t, sigma, p:Parameters):
    """Density ODE derived independently from moving-domain turn inventory."""
    L=float(parent_length(t,p))
    v=p.speed_per_fork_kb_min
    k=p.k_topo_min+p.k_other_export_min
    return (2*v/L)*(p.retained_fraction+(1-p.sweep_export_fraction)*sigma)-k*sigma
