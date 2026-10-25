"""Assumption checks for the Harju presentation; no fit to chromosome data.

The finite WLC has free tangent endpoints, no torsion, no excluded volume,
no stretch modulus and an applied axial force. Its output is mean projected
extension, NOT mean Euclidean distance in an unforced cell.

The Gaussian control is an explicitly stipulated 3D segment distribution.
It compares identical mean norms without assigning a molecular identity.
"""
from __future__ import annotations
import numpy as np
from scipy.linalg import eigh
from scipy.special import erf
from scipy.optimize import brentq


def _positive(name: str, x: float) -> float:
    x=float(x)
    if not np.isfinite(x) or x<=0:
        raise ValueError(f'{name} must be finite and positive')
    return x


def wlc_observables(force_pN: float, persistence_nm: float, contour_nm: float,
                    kbt_pN_nm: float=4.114, modes: int=40) -> tuple[float,float]:
    """Return (mean axial extension [nm], log partition function).

    A_l,l=-l(l+1)/2; A_l,l+1=h(l+1)/sqrt((2l+1)(2l+3));
    h=f*lp/kBT, t=L/lp. Free tangent endpoints give Z=<0|exp(t*A)|0>.
    Exact spectral Frechet derivative, to the stated angular truncation.
    A largest-eigenvalue shift prevents overflow. Z(0)=1.
    """
    lp=_positive('persistence_nm',persistence_nm)
    L=_positive('contour_nm',contour_nm)
    kt=_positive('kbt_pN_nm',kbt_pN_nm)
    f=float(force_pN)
    if not np.isfinite(f):
        raise ValueError('force must be finite')
    if not isinstance(modes,(int,np.integer)) or modes<4:
        raise ValueError('modes must be an integer >=4')
    l=np.arange(modes,dtype=float)
    c=(l[:-1]+1)/np.sqrt((2*l[:-1]+1)*(2*l[:-1]+3))
    C=np.diag(c,1)+np.diag(c,-1)
    A=np.diag(-l*(l+1)/2)+(f*lp/kt)*C
    vals,V=eigh(A,check_finite=False)
    t=L/lp
    expv=np.exp(t*(vals-vals[-1]))
    w=V[0,:]
    Z=float(np.dot(w*w,expv))
    gap=vals[:,None]-vals[None,:]
    numerator=expv[:,None]-expv[None,:]
    divided=np.zeros_like(gap)
    np.divide(numerator,gap,out=divided,where=np.abs(gap)>1e-12)
    np.fill_diagonal(divided,t*expv)
    dZ=float(w@((V.T@C@V)*divided)@w)
    fraction=dZ/(t*Z)
    return L*fraction,float(t*vals[-1]+np.log(Z))


def long_wlc_fraction(force_pN: float, persistence_nm: float,
                      kbt_pN_nm: float=4.114,modes: int=40) -> float:
    """Infinite-contour WLC axial extension per contour length."""
    lp=_positive('persistence_nm',persistence_nm)
    kt=_positive('kbt_pN_nm',kbt_pN_nm)
    if not np.isfinite(force_pN) or modes<4: raise ValueError('invalid inputs')
    l=np.arange(modes,dtype=float)
    c=(l[:-1]+1)/np.sqrt((2*l[:-1]+1)*(2*l[:-1]+3))
    C=np.diag(c,1)+np.diag(c,-1)
    _,V=eigh(np.diag(-l*(l+1)/2)+force_pN*lp/kt*C,check_finite=False)
    return float(V[:,-1]@C@V[:,-1])


def zero_force_msd(persistence_nm: float, contour_nm: float) -> float:
    lp=_positive('persistence_nm',persistence_nm)
    L=_positive('contour_nm',contour_nm)
    return 2*lp*L-2*lp**2*(-np.expm1(-L/lp))


def projected_ratio(force_pN: float, baseline: tuple[float,float],
                    modified: tuple[float,float],modes: int=40) -> float:
    if force_pN<=0: raise ValueError('ratio requires positive force')
    z0,_=wlc_observables(force_pN,*baseline,modes=modes)
    z1,_=wlc_observables(force_pN,*modified,modes=modes)
    return z1/z0


def crossover(baseline: tuple[float,float],modified: tuple[float,float],
              bounds: tuple[float,float]=(.01,5.5),modes: int=40) -> float:
    """Root of equal projected extensions; existence is not assumed generally."""
    return float(brentq(lambda f: projected_ratio(f,baseline,modified,modes)-1,
                       *bounds,xtol=1e-12))


def gaussian_mean_norm(mean_magnitude: float, sigma: float) -> float:
    """E|N(mu e_z,sigma^2 I_3)|, exactly; sigma is per-coordinate SD."""
    s=_positive('sigma',sigma)
    m=abs(float(mean_magnitude))
    if not np.isfinite(m): raise ValueError('mean must be finite')
    x=m/s
    if x<1e-5:
        return float(s*2*np.sqrt(2/np.pi)*(1+x*x/6-x**4/120))
    return float(s*np.sqrt(2/np.pi)*np.exp(-x*x/2)+(m+s*s/m)*erf(x/np.sqrt(2)))


def matched_mean_gaussians(ratio: float=1.10) -> dict:
    """Match a stipulated target mean norm with an axial mean shift or variance change.

    Both hypotheses are conditional Gaussian controls, not fits or cell models.
    A deterministic mean shift keeps the centered vector covariance fixed.
    Isotropic softening increases sigma at zero mean. Radial variances differ
    much less than centered vector variances for this small target change.
    """
    ratio=float(ratio)
    if not np.isfinite(ratio) or ratio<=1: raise ValueError('ratio must exceed one')
    baseline=gaussian_mean_norm(0.,1.)
    target=ratio*baseline
    mu=float(brentq(lambda m:gaussian_mean_norm(m,1)-target,0.,10*ratio))
    vf=3+mu*mu-target*target
    vs=3*ratio**2-target**2
    return dict(target_mean_ratio=ratio,force_mean_mu_in_sigma0=mu,
                matched_mean_norm=target,force_centered_vector_variance=1.,
                softening_centered_vector_variance=ratio**2,
                force_radial_variance=vf,softening_radial_variance=vs,
                radial_variance_ratio=vs/vf)
