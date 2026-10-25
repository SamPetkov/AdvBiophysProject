"""Finite Gaussian-network control with exact 3D mean-distance observations.

Thermal harmonic model, fixed one-arm backbone, prescribed bridge strength
per bound-density input. Not an explicit supercoiling/replication simulation.
Units: kBT=1 and backbone spring coefficient=1 unless specified.
"""
from __future__ import annotations
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from numpy.typing import ArrayLike
from scipy.linalg import eigh, cho_factor, cho_solve
from numpy.polynomial.legendre import leggauss


@dataclass(frozen=True)
class Network:
    n: int = 81
    backbone: float = 1.
    radial: float = .04
    axial: float = .002
    anchor: float = 10.
    endpoint_separation: float = 12.
    bridge_span: int = 6
    bridge_stride: int = 3
    bridge_strength: float = .3

    def validate(self):
        if self.n < 5 or not 1 <= self.bridge_span < self.n:
            raise ValueError('Need n>=5 and a valid bridge span')
        if min(self.backbone,self.anchor) <= 0 or min(self.radial,self.axial,self.bridge_strength)<0:
            raise ValueError('Invalid stiffness')
        if self.bridge_stride < 1 or self.endpoint_separation < 0:
            raise ValueError('Invalid geometry')


def edge_matrix(n: int, edges: ArrayLike, weights: ArrayLike) -> np.ndarray:
    edges=np.asarray(edges,int).reshape(-1,2);weights=np.broadcast_to(np.asarray(weights,float),(len(edges),))
    if np.any(weights<0) or np.any(edges<0) or np.any(edges>=n):raise ValueError('Bad edges/weights')
    H=np.zeros((n,n))
    for (i,j),w in zip(edges,weights):
        H[i,i]+=w;H[j,j]+=w;H[i,j]-=w;H[j,i]-=w
    return H


def bridge_edges(p:Network):
    p.validate(); left=np.arange(0,p.n-p.bridge_span,p.bridge_stride)
    return np.column_stack([left,left+p.bridge_span])


def assemble(p:Network, density:ArrayLike=1., backbone_factor:float=1.):
    """Return three precision matrices and force vectors. No target strain used."""
    p.validate()
    if backbone_factor<=0:raise ValueError('backbone_factor must be positive')
    n=p.n; edges=bridge_edges(p);w=p.bridge_strength*np.broadcast_to(np.asarray(density,float),(len(edges),))
    H=edge_matrix(n,np.column_stack([np.arange(n-1),np.arange(1,n)]),p.backbone*backbone_factor)
    H+=edge_matrix(n,edges,w)
    H[0,0]+=p.anchor;H[-1,-1]+=p.anchor
    axes=np.array([H+np.eye(n)*p.radial,H+np.eye(n)*p.radial,H+np.eye(n)*p.axial])
    force=np.zeros((3,n)); force[2,0]=-p.anchor*p.endpoint_separation/2;force[2,-1]=p.anchor*p.endpoint_separation/2
    return axes,force


def equilibrium(H:ArrayLike, force:ArrayLike, temperature:float=1.):
    H=np.asarray(H,float);force=np.asarray(force,float)
    if temperature<=0:raise ValueError('temperature must be positive')
    means=[];covs=[]
    for a,f in zip(H,force):
        fac=cho_factor(a,lower=True);means.append(cho_solve(fac,f));covs.append(temperature*cho_solve(fac,np.eye(len(a))))
    return np.asarray(means),np.asarray(covs)


def propagate(H:ArrayLike, force:ArrayLike, mean:ArrayLike,cov:ArrayLike,dt:float,mobility:float=1.,temperature:float=1.):
    """Exact OU update for piecewise-constant coefficients, no Euler noise bias."""
    if dt<0 or mobility<=0 or temperature<=0:raise ValueError('Invalid timestep or physical parameter')
    H=np.asarray(H,float);force=np.asarray(force,float);mean=np.asarray(mean,float);cov=np.asarray(cov,float)
    out_m=[];out_c=[]
    for a,f,m,c in zip(H,force,mean,cov):
        lam,Q=eigh(a,check_finite=False)
        if lam[0]<=0:raise ValueError('H must be positive definite')
        decay=np.exp(-mobility*dt*lam)
        meq=Q@((Q.T@f)/lam)
        out_m.append(meq+Q@(decay*(Q.T@(m-meq))))
        ct=Q.T@c@Q; variance=temperature/lam
        new=ct*decay[:,None]*decay[None,:]
        new[np.diag_indices_from(new)]+=variance*(-np.expm1(-2*mobility*dt*lam))
        cnew=Q@new@Q.T;out_c.append((cnew+cnew.T)/2)
    return np.asarray(out_m),np.asarray(out_c)


@lru_cache(maxsize=16)
def quadrature(order:int):
    x,w=leggauss(order);return (x+1)/2,w/2


def mean_norm(mean:ArrayLike,variance:ArrayLike,order:int=96):
    """E|X| for diagonal Gaussian X using Laplace-transform quadrature.

    Includes arbitrary mean and anisotropic covariance. This is NOT RMS.
    Independent Cartesian coordinates are exact for this separable model.
    """
    mu=np.asarray(mean,float);var=np.asarray(variance,float)
    if mu.shape[-1]!=3 or mu.shape!=var.shape or np.min(var)<-1e-10:
        raise ValueError('Need matching (...,3) mean and nonnegative variances')
    var=np.maximum(var,0);scale=np.sqrt(np.sum(mu*mu+var,axis=-1))
    safe=np.maximum(scale,1e-100);m=mu/safe[...,None];v=var/safe[...,None]**2
    x,w=quadrature(order);t=(x/(1-x))**2
    den=1+2*t[:,None]*v[...,None,:]
    log_lap=-.5*np.log(den).sum(axis=-1)-(t[:,None]*m[...,None,:]**2/den).sum(axis=-1)
    integral=np.sum(w*(-np.expm1(log_lap))/x**2,axis=-1)/np.sqrt(np.pi)
    return scale*integral


def distances(mean:ArrayLike,cov:ArrayLike,halfwidth:int=4,order:int=96):
    mean=np.asarray(mean);cov=np.asarray(cov);n=mean.shape[1]
    if halfwidth<1 or 2*halfwidth>=n:raise ValueError('Invalid segment halfwidth')
    centers=np.arange(halfwidth,n-halfwidth);i=centers-halfwidth;j=centers+halfwidth
    mu=(mean[:,j]-mean[:,i]).T
    var=np.array([a[i,i]+a[j,j]-2*a[i,j] for a in cov]).T
    return centers,mean_norm(mu,var,order),mu,var


def re_periodic(x:ArrayLike,g1=.3,sphase=.6,g2=.1):
    x=np.asarray(x,float)
    if np.any((x<0)|(x>1)) or not np.isclose(g1+sphase+g2,1):raise ValueError('Invalid coordinate or phases')
    C=(g1+sphase+g2/2)/(1-np.log(2))
    return C*np.log(2/(1+x))+g2/2


def re_deposition(r:ArrayLike,g1=.3,sphase=.6,g2=.1):
    """Exact cumulative deposition during S for the periodic RE profile."""
    r=np.asarray(r,float)
    if np.any((r<0)|(r>1)):raise ValueError('0<=r<=1 required')
    C=(1-g2/2)/(1-np.log(2)); c=C*np.log(2)+g2/2
    # Integral of (b0(s)+g1+sphase)/(1+s)^2, then multiply by 1+r.
    return (c+g1+sphase-C)*r+C*np.log1p(r)


def re_density(x:ArrayLike,t:float,g1=.3,sphase=.6,g2=.1):
    """Per-copy density on a chosen daughter/unreplicated arm, 0<=t<=1.

    All protein bound, unsaturated immediate uniform rebinding, full eviction,
    constant synthesis doubles total protein. Density is not an occupancy
    probability. Spatial map to bridges is an explicit new hypothesis.
    """
    if not 0<=t<=1:raise ValueError('One-cycle t in [0,1] required')
    x=np.asarray(x,float);b0=re_periodic(x,g1,sphase,g2)
    if t<=g1:return b0+t
    r=min(1.,(t-g1)/sphase); A=re_deposition(r,g1,sphase,g2)
    # At exact replication the local density is reset to zero.
    tol=16*np.finfo(float).eps*(1+abs(r))
    b=np.where(x<=r+tol,np.maximum(0.,A-re_deposition(x,g1,sphase,g2)),b0+g1+A)
    return b+max(0.,t-g1-sphase)/2
