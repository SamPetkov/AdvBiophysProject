"""Protein-budget controls for the actual mean segment-distance readout.

Unconfined, no applied force, excluded volume, bridges or explicit topology.
The local-property model transfers bulk nicked-tether parameters to occupied
footprints as a DECLARED hypothesis. It is not a calibration of bound GapR.
A separate fully flexible hinge is an architectural control, NOT a GapR model.

The stochastic chain uses small rotations about independent uniform 3D axes.
Their first angular moments are exactly rho=exp[-(ds_i/p_i+ds_j/p_j)/2].
This converges to rotational diffusion as step -> 0; its finite-step angular
kernel is not the exact WLC heat kernel. Mean |R| is sampled directly, with
an exact discrete second-moment control variate and an explicit refinement.
"""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import math
import numpy as np
from numba import njit

@dataclass(frozen=True)
class Material:
    bare_lp_nm: float = 39.44096023540474
    occupied_lp_nm: float = 71.6007967061024
    contour_ratio: float = 3.005177152 / 3.290942747142857
    nm_per_bp: float = .34
    footprint_bp: float = 10.

    def validate(self):
        values = tuple(self.__dict__.values())
        if not np.isfinite(values).all() or min(values) <= 0:
            raise ValueError("Positive finite material parameters required")

def coverage_budget(complexes, footprint_bp=10., target_bp=200000., share=1.):
    """All chosen complexes distributed over a specified DNA target length."""
    vals=np.asarray([complexes,footprint_bp,target_bp,share],float)
    if not np.isfinite(vals).all() or complexes<0 or min(footprint_bp,target_bp)<=0 or not 0<=share<=1:
        raise ValueError("Invalid copy number, footprint, target length or share")
    return min(1.,complexes*footprint_bp*share/target_bp)

def physical_counts(bound, free, multiplicity, dx_bp, total_complexes):
    """Convert normalized B_i (summed over copies) to complexes and coverage.

    This is an observation adapter. It does not recalibrate kinetic rates or
    identify their capacity with a physical ten-base-pair binding-site density.
    """
    B=np.asarray(bound,float); m=np.asarray(multiplicity,float)
    if B.ndim!=1 or m.shape!=B.shape or not np.isfinite(np.r_[B,m,free,dx_bp,total_complexes]).all():
        raise ValueError("Invalid arrays")
    if np.any(B<0) or np.any(m<=0) or free<0 or dx_bp<=0 or total_complexes<0:
        raise ValueError("Invalid counts/geometry")
    total=B.sum()+free
    if total<=0:
        if total_complexes!=0: raise ValueError("Cannot rescale an empty pool")
        return np.zeros_like(B),0.,np.zeros_like(B)
    scale=total_complexes/total
    counts=B*scale
    per_copy_density=counts/(m*dx_bp)
    return counts,free*scale,per_copy_density

def slot_mask(segment_bp=40000., footprint_bp=10., count=100, placement="dispersed", seed=17):
    ratio=segment_bp/footprint_bp
    n=round(ratio)
    if abs(ratio-n)>1e-10 or n<2 or type(count) is not int or not 0<=count<=n:
        raise ValueError("Integral number of footprint slots and admissible count required")
    mask=np.zeros(n,dtype=np.bool_)
    if count==0:return mask
    if placement=="dispersed":
        idx=np.floor((np.arange(count)+.5)*n/count).astype(int)
    elif placement=="clustered":
        first=(n-count)//2;idx=np.arange(first,first+count)
    elif placement=="random":
        idx=np.random.default_rng(seed).choice(n,count,replace=False)
    else:raise ValueError("Unknown placement")
    mask[idx]=True
    return mask

def chain(mask, step_bp=10., material=Material(), action="local"):
    """Return contour link lengths, adjacent correlations and reset flags."""
    material.validate()
    mask=np.asarray(mask)
    if mask.ndim!=1 or mask.dtype!=np.bool_ or mask.size<2:
        raise ValueError("Boolean footprint mask required")
    factor=material.footprint_bp/step_bp
    repeat=round(factor)
    if repeat<1 or abs(factor-repeat)>1e-10 or step_bp<=0:
        raise ValueError("Step must subdivide each footprint exactly")
    occupied=np.repeat(mask,repeat)
    ds=np.full(occupied.size,step_bp*material.nm_per_bp)
    lp=np.full(occupied.size,material.bare_lp_nm)
    if action in ("local","shortening"):
        ds[occupied]*=material.contour_ratio
    if action in ("local","stiffening"):
        lp[occupied]=material.occupied_lp_nm
    if action not in ("local","shortening","stiffening","hinge","bare"):
        raise ValueError("Unknown action")
    rho=np.exp(-.5*(ds[:-1]/lp[:-1]+ds[1:]/lp[1:]))
    resets=np.zeros(rho.size,dtype=np.bool_)
    if action=="hinge":
        # One decorrelating point at the END of each occupied footprint.
        edges=(np.flatnonzero(mask)+1)*repeat-1
        edges=edges[edges<rho.size]
        rho[edges]=0.;resets[edges]=True
    if np.any(rho[~resets]<1/3):
        raise ValueError("Step too large for this small-rotation discretization")
    return ds,rho,resets

def second_moment(ds,rho):
    """Exact E|sum(ds_i*t_i)|^2 for this isotropic Markov chain, O(n)."""
    ds=np.asarray(ds,float);rho=np.asarray(rho,float)
    if ds.ndim!=1 or rho.shape!=(max(0,len(ds)-1),) or len(ds)==0:
        raise ValueError("Lengths and correlation arrays mismatch")
    if not np.isfinite(np.r_[ds,rho]).all() or np.any(ds<0) or np.any(abs(rho)>1):
        raise ValueError("Invalid length or angular moment")
    memory=float(ds[0]);answer=memory**2
    for i in range(1,len(ds)):
        memory*=rho[i-1]
        answer+=ds[i]**2+2*ds[i]*memory
        memory+=ds[i]
    return float(answer)

def continuous_second_moment(lengths, persistences):
    """Exact continuous free WLC second moment for piecewise-constant lp."""
    l=np.asarray(lengths,float);p=np.broadcast_to(np.asarray(persistences,float),l.shape)
    if l.ndim!=1 or len(l)==0 or not np.isfinite(np.r_[l,p]).all() or np.any(l<0) or np.any(p<=0):
        raise ValueError("Invalid contour pieces")
    memory=0.;answer=0.
    for li,pi in zip(l,p):
        a=-np.expm1(-li/pi)
        # li - pi*(1-exp(-li/pi)), stable also for short pieces
        z=li/pi
        b=(z*z/2-z**3/6+z**4/24-z**5/120) if z<1e-3 else z-a
        answer+=2*pi*pi*b+2*memory*pi*a
        memory=memory*np.exp(-z)+pi*a
    return float(answer)

@njit(cache=False)
def _sample(ds,cs,ss,resets,n_samples,seed):
    """Common global rotations make paired comparisons substantially less noisy."""
    np.random.seed(seed)
    models,links=ds.shape
    norms=np.empty((n_samples,models))
    for sample in range(n_samples):
        tx=np.zeros(models);ty=np.zeros(models);tz=np.ones(models)
        rx=np.zeros(models);ry=np.zeros(models);rz=np.zeros(models)
        for j in range(links):
            for m in range(models):
                rx[m]+=ds[m,j]*tx[m]
                ry[m]+=ds[m,j]*ty[m]
                rz[m]+=ds[m,j]*tz[m]
            if j==links-1:break
            az=2*np.random.random()-1.
            phi=2*np.pi*np.random.random()
            r=np.sqrt(max(0.,1-az*az));ax=r*np.cos(phi);ay=r*np.sin(phi)
            for m in range(models):
                if resets[m,j]:
                    tx[m]=ax;ty[m]=ay;tz[m]=az
                else:
                    c=cs[m,j];s=ss[m,j];dot=ax*tx[m]+ay*ty[m]+az*tz[m]
                    nx=c*tx[m]+s*(ay*tz[m]-az*ty[m])+(1-c)*dot*ax
                    ny=c*ty[m]+s*(az*tx[m]-ax*tz[m])+(1-c)*dot*ay
                    nz=c*tz[m]+s*(ax*ty[m]-ay*tx[m])+(1-c)*dot*az
                    # Counter accumulation of roundoff, not model projection.
                    inv=1/np.sqrt(nx*nx+ny*ny+nz*nz)
                    tx[m]=nx*inv;ty[m]=ny*inv;tz[m]=nz*inv
        for m in range(models):
            norms[sample,m]=np.sqrt(rx[m]**2+ry[m]**2+rz[m]**2)
    return norms

def sample(chains,n_samples=20000,seed=1030):
    if type(n_samples)is not int or n_samples<2 or type(seed)is not int:
        raise ValueError("Integer sample count>=2 and integer seed required")
    ds=np.vstack([c[0] for c in chains])
    rho=np.vstack([c[1] for c in chains])
    resets=np.vstack([c[2] for c in chains])
    if np.any(rho[~resets]<1/3) or np.any(rho>1):
        raise ValueError("Invalid small-step correlations")
    cs=(3*rho-1)/2
    ss=np.sqrt(np.maximum(0.,1-cs*cs))
    return _sample(ds,cs,ss,resets,n_samples,seed)

def summarize(norms, chains, names):
    """Direct mean norms plus exact-second-moment control variate.

    The deterministic coefficient is a Gaussian-limit approximation; correctness
    of the mean correction depends only on the EXACT known second moment.
    Reported errors are sampling SE, not biological parameter uncertainty.
    """
    r=np.asarray(norms,float)
    if r.ndim!=2 or r.shape[1]!=len(chains) or len(names)!=len(chains):
        raise ValueError("Dimensions mismatch")
    n=len(r)
    exact=np.array([second_moment(c[0],c[1]) for c in chains])
    cgauss=np.sqrt(8/(3*np.pi))
    beta=cgauss/(2*np.sqrt(exact))
    cv=r-(r*r-exact)*beta
    base=cv[:,0];bm=base.mean()
    out=[]
    for i,name in enumerate(names):
        dif=cv[:,i]-base;dmean=dif.mean();ratio=dmean/bm
        residual=dif-ratio*base
        out.append(dict(case=name,samples=n,mean_distance_nm=float(cv[:,i].mean()),
            mean_distance_sampling_se_nm=float(cv[:,i].std(ddof=1)/np.sqrt(n)),
            raw_mean_distance_nm=float(r[:,i].mean()),
            relative_change_percent=float(100*ratio),
            change_sampling_se_percent=float(100*residual.std(ddof=1)/np.sqrt(n)/bm),
            exact_second_moment_nm2=float(exact[i]),
            sampled_second_moment_nm2=float(np.mean(r[:,i]**2)),
            sampled_second_moment_se_nm2=float((r[:,i]**2).std(ddof=1)/np.sqrt(n)),
            raw_relative_change_percent=float(100*(r[:,i].mean()/r[:,0].mean()-1)),
            gaussian_moment_change_percent=float(100*(np.sqrt(exact[i]/exact[0])-1))))
    return out
