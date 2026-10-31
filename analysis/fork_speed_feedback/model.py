"""Effective load ahead of a speed-regulated replication fork.

This is a conditional local transport model, not DNA linking-number dynamics.
Load is dimensionless (normalised by an unknown motor sensitivity scale),
x is in kb, and time in min. Parameters are illustrative, not fitted.
The original NAP recruitment model is not changed by this module.
"""
from __future__ import annotations
from dataclasses import dataclass, replace
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve_banded
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix

@dataclass(frozen=True)
class Parameters:
    diffusion: float = 2000.0
    removal: float = 0.1
    unloaded_speed: float = 26.0
    load_per_kb: float = 0.8
    transfer: float = 1.0
    motor: str = 'exponential'

    def __post_init__(self):
        values = [self.diffusion, self.removal, self.unloaded_speed,
                  self.load_per_kb, self.transfer]
        if not np.isfinite(values).all():
            raise ValueError('Parameters must be finite')
        if self.diffusion <= 0 or self.unloaded_speed <= 0:
            raise ValueError('Diffusion and unloaded speed must be positive')
        if self.removal < 0 or self.load_per_kb < 0 or not 0 <= self.transfer <= 1:
            raise ValueError('Removal/source must be nonnegative; transfer in [0,1]')
        if self.motor not in ('exponential', 'hyperbolic'):
            raise ValueError('Unknown motor response')


def speed(load: float, p: Parameters) -> float:
    """Hypothesised coarse speed, not a measured Caulobacter torque curve."""
    if not np.isfinite(load) or load < -1e-8:
        raise ValueError('Boundary load must be finite and nonnegative')
    s = max(float(load), 0.0)  # only roundoff-scale negative values accepted
    return p.unloaded_speed * (np.exp(-s) if p.motor == 'exponential' else 1/(1+s))


def length_scale(v: float, p: Parameters) -> float:
    if not np.isfinite(v) or v < 0:
        raise ValueError('Velocity must be finite and nonnegative')
    denominator = v + np.hypot(v, 2*np.sqrt(p.diffusion*p.removal))
    if denominator == 0:
        return np.inf
    return 2*p.diffusion/denominator


def boundary_load(v: float, p: Parameters) -> float:
    if p.load_per_kb == 0:
        return 0.0
    if v <= 0:
        return 0.0 if p.removal > 0 else np.nan
    denominator = p.removal*length_scale(v,p) + p.transfer*v
    return p.load_per_kb*v/denominator if denominator else np.inf


def analytic_equilibrium(p: Parameters, fixed_speed: float | None = None) -> dict:
    """Unique positive travelling state for kappa>0 or a positive export route."""
    if p.removal == 0 and p.transfer == 0 and p.load_per_kb > 0:
        raise ValueError('No finite positive-speed steady state without any load exit')
    if fixed_speed is not None:
        if not 0 < fixed_speed <= p.unloaded_speed:
            raise ValueError('Fixed speed must be in (0, unloaded_speed]')
        v = float(fixed_speed)
    elif p.load_per_kb == 0:
        v = p.unloaded_speed
    elif p.removal == 0:
        v = speed(p.load_per_kb/p.transfer,p)
    else:
        # Bracket in velocity fraction; the lower endpoint uses the kappa>0 limit.
        def residual(c):
            return c-speed(boundary_load(c*p.unloaded_speed,p),p)/p.unloaded_speed
        c = brentq(residual, 0.0, 1.0, xtol=1e-14, rtol=1e-14)
        v = c*p.unloaded_speed
    ell = length_scale(v,p)
    s0 = boundary_load(v,p)
    inventory = s0*ell
    injected = p.load_per_kb*v
    removed = p.removal*inventory
    transferred = p.transfer*v*s0
    return dict(speed=v,length_kb=ell,boundary_load=s0,inventory=inventory,
                source_rate=injected,removal_rate=removed,transfer_rate=transferred,
                budget_residual=injected-removed-transferred)


def grid(domain_kb: float, intervals: int):
    if not np.isfinite(domain_kb) or domain_kb <= 0 or intervals < 4:
        raise ValueError('Positive domain and at least four intervals required')
    x=np.linspace(0,domain_kb,intervals+1)
    weights=np.full(intervals+1,domain_kb/intervals)
    weights[[0,-1]] *= 0.5
    return x,weights


def bernoulli(z: float) -> float:
    """Stable B(z)=z/(exp(z)-1), including very small/large z."""
    if abs(z) < 1e-4:
        return 1-z/2+z*z/12-z**4/720
    if z > 50:
        return z*np.exp(-z)/(1-np.exp(-z))
    if z < -50:
        return -z/(1-np.exp(z))
    return z/np.expm1(z)


def fluxes(u: np.ndarray, v: float, p: Parameters, h: float):
    """Exponential-fit conservative flux: J=-D*u_x-v*u in fork coordinates."""
    pe=v*h/p.diffusion
    left=p.diffusion/h*bernoulli(pe)
    right=p.diffusion/h*bernoulli(-pe)
    return left*u[:-1]-right*u[1:]


def derivative(u: np.ndarray, p: Parameters, weights: np.ndarray,
               fixed_speed: float | None = None):
    """Reflecting far boundary; injected/swept rates explicit at the fork."""
    h=weights[1]
    v=speed(u[0],p) if fixed_speed is None else fixed_speed
    injection=p.load_per_kb*v
    transfer=p.transfer*v*u[0]
    face=np.empty(len(u)+1)
    face[0]=injection-transfer
    face[1:-1]=fluxes(u,v,p,h)
    face[-1]=0.0
    du=(face[:-1]-face[1:])/weights-p.removal*u
    removal=p.removal*np.dot(weights,u)
    return du, v, injection, transfer, removal


def fixed_velocity_discrete(p: Parameters, v: float, domain_kb: float, intervals: int):
    """Independent finite-volume steady boundary-value solve (tridiagonal)."""
    x,w=grid(domain_kb,intervals)
    h=x[1]-x[0]; n=len(x)
    left=p.diffusion/h*bernoulli(v*h/p.diffusion)
    right=p.diffusion/h*bernoulli(-v*h/p.diffusion)
    diagonal=np.full(n,left+right)+p.removal*w
    diagonal[0]=left+p.transfer*v+p.removal*w[0]
    diagonal[-1]=right+p.removal*w[-1]
    bands=np.zeros((3,n)); bands[1]=diagonal
    bands[0,1:]=-right; bands[2,:-1]=-left
    rhs=np.zeros(n);rhs[0]=p.load_per_kb*v
    if p.removal == 0 and p.transfer == 0:
        if p.load_per_kb == 0:
            return x,w,np.zeros(n)
        raise ValueError('Singular no-exit stationary problem')
    u=solve_banded((1,1),bands,rhs,check_finite=True)
    return x,w,u


def discrete_equilibrium(p: Parameters, domain_kb: float, intervals: int,
                         fixed_speed: float | None = None):
    if fixed_speed is None:
        if p.removal == 0 and p.transfer == 0 and p.load_per_kb > 0:
            raise ValueError('No finite no-exit steady state')
        def residual(c):
            if c==0:return -1.0
            _,_,u=fixed_velocity_discrete(p,c*p.unloaded_speed,domain_kb,intervals)
            return c-speed(u[0],p)/p.unloaded_speed
        c=brentq(residual,0,1,xtol=1e-13,rtol=1e-13)
        v=c*p.unloaded_speed
    else:v=fixed_speed
    x,w,u=fixed_velocity_discrete(p,v,domain_kb,intervals)
    return x,w,u,v


def simulate(p: Parameters, times: np.ndarray, domain_kb: float = 2000.,
             intervals: int = 256, initial: np.ndarray | None = None,
             method: str = 'BDF', rtol: float = 2e-8, atol: float = 1e-10,
             fixed_speed: float | None = None):
    """Fixed local moving window; no full finite chromosome or daughter geometry.

    Ledger states integrate replicated distance, production, transfer and removal.
    Transfer remains in a cumulative daughter-export ledger, not destroyed.
    """
    times=np.asarray(times,dtype=float)
    if len(times)<2 or not np.isfinite(times).all() or np.any(np.diff(times)<=0):
        raise ValueError('At least two strictly increasing finite times required')
    x,w=grid(domain_kb,intervals); n=len(x)
    u0=np.zeros(n) if initial is None else np.asarray(initial,dtype=float).copy()
    if u0.shape != (n,) or not np.isfinite(u0).all() or np.any(u0<0):
        raise ValueError('Invalid initial profile')
    if fixed_speed is not None and not 0 < fixed_speed <= p.unloaded_speed:
        raise ValueError('Invalid fixed speed')
    def rhs(t,y):
        du,v,inj,trans,rem=derivative(y[:n],p,w,fixed_speed)
        return np.r_[du,v,inj,trans,rem]
    sparsity=lil_matrix((n+4,n+4),dtype=int)
    for i in range(n):
        sparsity[i,max(0,i-1):min(n,i+2)]=1
    sparsity[:n,0]=1;sparsity[n:n+3,0]=1;sparsity[n+3,:n]=1
    options=dict(rtol=rtol,atol=atol,t_eval=times)
    if method in ('BDF','Radau'):options['jac_sparsity']=sparsity.tocsr()
    sol=solve_ivp(rhs,(times[0],times[-1]),np.r_[u0,np.zeros(4)],method=method,**options)
    if not sol.success:raise RuntimeError(sol.message)
    u=sol.y[:n].T
    if u.min() < -1e-8:raise RuntimeError('Negative load beyond solver tolerance')
    inventory=u@w;initial_inventory=np.dot(u0,w)
    cumulative=sol.y[n:].T
    residual=inventory-initial_inventory-cumulative[:,1]+cumulative[:,2]+cumulative[:,3]
    return dict(x=x,t=sol.t,u=u,speed=np.array([speed(z,p) for z in u[:,0]])
                if fixed_speed is None else np.full(len(times),fixed_speed),
                distance=cumulative[:,0],injected=cumulative[:,1],
                transferred=cumulative[:,2],removed=cumulative[:,3],
                inventory=inventory,budget_residual=residual,
                rhs_evaluations=sol.nfev)


def equivalent_profile_parameters(reference: Parameters, transfer: float) -> Parameters:
    """Exact snapshot ambiguity when D, removal and parent export are unknown.

    Preserve the whole steady parent profile and speed by changing both transport
    and removal. This is an algebraic family, not a parameter estimate.
    """
    if not 0 <= transfer <= 1:
        raise ValueError('Transfer must lie in [0,1]')
    a=analytic_equilibrium(reference)
    if a['boundary_load'] == 0:
        raise ValueError('A nonzero reference profile is required')
    k=a['speed']/a['length_kb']*(reference.load_per_kb/a['boundary_load']-transfer)
    if k < -1e-13:
        raise ValueError('Requested equivalent model needs negative removal')
    k=max(k,0.0)
    D=a['speed']*a['length_kb']+k*a['length_kb']**2
    return replace(reference,removal=k,diffusion=D,transfer=transfer)
