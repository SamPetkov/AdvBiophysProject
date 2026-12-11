"""Finite 3D Gaussian-chain bridge-eviction control, kBT=1.

This is an ideal-network test, not a chromosome simulation or GapR fit.
Distances are mean Euclidean segment lengths, not RMS or projected lengths.
Fixed endpoints provide the reaction forces. Optional transverse harmonic
confinement is a soft potential, not a hard cylindrical boundary.
"""
from __future__ import annotations
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from numpy.typing import ArrayLike
from scipy.linalg import cho_factor, cho_solve, eigh
from scipy.special import erf


@dataclass
class State:
    mean: np.ndarray       # full beads x 3
    cov: np.ndarray        # 3 x full beads x full beads
    hessian: np.ndarray    # 3 x free beads x free beads
    force: np.ndarray     # free beads x 3
    free: np.ndarray


def equilibrium(n_bonds: int = 80, separation: float = 20.,
                backbone: float = 3., bridge: tuple[int, int] = (28, 44),
                strength: float = .03, transverse: float = 0.,
                both_ends: bool = True) -> State:
    """Exact equilibrium of harmonic backbone + one zero-rest-length bridge.

    Endpoints are prescribed at +/-separation/2 on z. With both_ends=False,
    only bead 0 is fixed (at the origin); separation must then be zero.
    Coordinates, force and spring coefficients use declared reduced units.
    """
    if not isinstance(n_bonds, int) or n_bonds < 4:
        raise ValueError('n_bonds must be an integer >=4')
    if (not np.isfinite([separation,backbone,strength,transverse]).all()
            or backbone <= 0 or min(separation,strength,transverse) < 0):
        raise ValueError('finite nonnegative parameters and positive backbone required')
    p,q=bridge
    if not (0 < p < q < n_bonds):
        raise ValueError('bridge must join two distinct interior beads')
    if not both_ends and separation != 0:
        raise ValueError('one-ended control has zero prescribed separation')
    n=n_bonds+1
    B=np.diff(np.eye(n),axis=0)
    K=backbone*(B.T@B)
    b=np.zeros(n);b[p]=1;b[q]=-1
    K+=strength*np.outer(b,b)
    fixed=np.array([0,n_bonds] if both_ends else [0])
    free=np.setdiff1d(np.arange(n),fixed)
    mean=np.zeros((n,3));cov=np.zeros((3,n,n))
    if both_ends: mean[fixed,2]=[-separation/2,separation/2]
    H=np.stack([K[np.ix_(free,free)].copy() for _ in range(3)])
    f=np.zeros((len(free),3))
    for axis in range(3):
        if axis < 2: H[axis]+=transverse*np.eye(len(free))
        f[:,axis]=-K[np.ix_(free,fixed)]@mean[fixed,axis]
        cf=cho_factor(H[axis],lower=True)
        cov[axis][np.ix_(free,free)]=cho_solve(cf,np.eye(len(free)))
        mean[free,axis]=cho_solve(cf,f[:,axis])
    return State(mean,cov,H,f,free)


@lru_cache(maxsize=8)
def quadrature(order: int):
    x,w=np.polynomial.legendre.leggauss(order)
    return (x+1)/2,w/2


def mean_norm(mu: ArrayLike, variances: ArrayLike, order: int = 128) -> np.ndarray:
    """E|X| for independent Gaussian components, via a stable 1D integral.

    E sqrt(Q) = 1/sqrt(pi) integral_0^infty (1-E exp(-r^2 Q))/r^2 dr.
    A scale normalisation and r=z/(1-z) compactify the integration domain.
    This is deterministic quadrature, independently checked against exact
    isotropic formulas and Monte Carlo in the tests/execution record.
    """
    mu=np.asarray(mu,dtype=float);v=np.asarray(variances,dtype=float)
    if mu.shape != v.shape or mu.shape[-1] != 3 or np.any(v < -1e-12):
        raise ValueError('matching (...,3) arrays and nonnegative variances required')
    if not np.isfinite(mu).all() or not np.isfinite(v).all():
        raise ValueError('finite Gaussian parameters required')
    v=np.maximum(v,0)
    scale=np.sqrt(np.sum(mu*mu+v,axis=-1))
    safe=np.maximum(scale,1e-150)
    m=mu/safe[...,None]; vv=v/safe[...,None]**2
    z,w=quadrature(order);t=(z/(1-z))**2
    den=1+2*t[:,None]*vv[...,None,:]
    logmgf=-.5*np.log(den).sum(axis=-1)-(t[:,None]*m[...,None,:]**2/den).sum(axis=-1)
    integral=np.sum((-np.expm1(logmgf))/(z*z)*w,axis=-1)/np.sqrt(np.pi)
    return scale*integral


def isotropic_mean(mu_norm: ArrayLike, sigma: ArrayLike) -> np.ndarray:
    """Closed form for 3D noncentral chi mean, positive sigma."""
    m=np.abs(np.asarray(mu_norm,dtype=float));s=np.asarray(sigma,dtype=float)
    if np.any(s <= 0): raise ValueError('sigma must be positive')
    x=m/s; small=x<1e-4; den=np.maximum(x,1e-150)
    formula=s*(np.sqrt(2/np.pi)*np.exp(-x*x/2)+(x+1/den)*erf(x/np.sqrt(2)))
    series=s*np.sqrt(8/np.pi)*(1+x*x/6-x**4/120)
    return np.where(small,series,formula)


def segment_statistics(state: State, halfwidth: int = 8, order: int = 128):
    """The same statistic type as Harju Eq.3-4; not the same ensemble."""
    n=len(state.mean)-1
    if not isinstance(halfwidth,int) or not (0 < 2*halfwidth < n):
        raise ValueError('positive integer halfwidth with nonempty interior required')
    centers=np.arange(halfwidth,n-halfwidth+1)
    i,j=centers-halfwidth,centers+halfwidth
    mu=state.mean[j]-state.mean[i]
    var=np.array([C[i,i]+C[j,j]-2*C[i,j] for C in state.cov]).T
    d=mean_norm(mu,var,order)
    return dict(center=centers,mean_distance=d,mean_vector=mu,
                component_variance=var,centered_trace=var.sum(axis=1),
                distance_variance=np.sum(mu*mu+var,axis=1)-d*d)


def released_rank_one(before: State, bridge=(28,44), strength=.03) -> State:
    """Sherman-Morrison bridge removal, checked against fresh assembly."""
    b=np.zeros(len(before.free))
    for site,sgn in zip(bridge,[1.,-1.]):
        where=np.flatnonzero(before.free==site)
        if len(where)!=1: raise ValueError('bridge endpoints must be free')
        b[where[0]]=sgn
    result=State(before.mean.copy(),before.cov.copy(),before.hessian.copy(),
                 before.force.copy(),before.free.copy())
    ix=np.ix_(before.free,before.free)
    for axis in range(3):
        C=before.cov[axis][ix];u=C@b;den=1-strength*(b@u)
        if den <= 0: raise ValueError('released Hessian is not positive definite')
        Cnew=C+strength*np.outer(u,u)/den
        result.cov[axis][ix]=Cnew
        result.mean[before.free,axis]=Cnew@before.force[:,axis]
        result.hessian[axis]-=strength*np.outer(b,b)
    return result


def force_control(before: State, amplitude: float, bridge=(28,44)) -> State:
    """Balanced pair forces: -amplitude at p, +amplitude at q on z."""
    result=State(before.mean.copy(),before.cov.copy(),before.hessian.copy(),
                 before.force.copy(),before.free.copy())
    b=np.zeros(len(before.mean));b[bridge[0]]=-1;b[bridge[1]]=1
    result.mean[:,2]+=amplitude*(before.cov[2]@b)
    result.force[:,2]+=amplitude*b[before.free]
    return result


def quench(initial: State, target: State, time: float) -> State:
    """Exact Ornstein-Uhlenbeck moments after a constant-H quench, mobility=1.

    Time is reduced and is NOT calibrated to biological minutes.
    """
    if time < 0 or not np.isfinite(time): raise ValueError('nonnegative finite time required')
    if not np.array_equal(initial.free,target.free): raise ValueError('same free coordinates required')
    free=target.free; ix=np.ix_(free,free)
    state=State(target.mean.copy(),target.cov.copy(),target.hessian.copy(),
                target.force.copy(),free.copy())
    for a in range(3):
        lam,V=eigh(target.hessian[a]);P=(V*np.exp(-lam*time))@V.T
        state.mean[free,a]+=P@(initial.mean[free,a]-target.mean[free,a])
        state.cov[a][ix]+=P@(initial.cov[a][ix]-target.cov[a][ix])@P.T
    return state


def analytic_unconfined(n_bonds=80,separation=20.,backbone=3.,bridge=(28,44),strength=.03,halfwidth=8):
    """Independent Brownian-bridge formula; no Hessian assembly or inversion.

    For d=r_j-r_i and b=r_p-r_q, their unbridged component covariance is
    [-overlap([i,j],[p,q])+(j-i)(q-p)/N]/backbone. Conditioning with the
    extra spring gives the displayed rank-one reduction.
    """
    N=n_bonds;p,q=bridge;ell=q-p;m=2*halfwidth
    if N<=m or backbone<=0 or strength<0 or not (0<p<q<N):raise ValueError('invalid chain')
    centers=np.arange(halfwidth,N-halfwidth+1);i=centers-halfwidth;j=centers+halfwidth
    overlap=np.maximum(0,np.minimum(j,q)-np.maximum(i,p))
    a=ell*(1-ell/N)/backbone
    u=(-overlap+m*ell/N)/backbone
    free_mean=m*separation/N; free_var=m*(1-m/N)/backbone
    bound_mean=free_mean+strength*u*ell*separation/N/(1+strength*a)
    bound_var=free_var-strength*u*u/(1+strength*a)
    before=isotropic_mean(bound_mean,np.sqrt(bound_var))
    after=np.full_like(before,float(isotropic_mean(free_mean,np.sqrt(free_var))))
    return dict(center=centers,before=before,after=after,relative_extension=after/before-1)
