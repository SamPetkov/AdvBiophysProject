"""Conservative recruitment sensitivity control for the retained RE/bridge model.

Not a fitted biochemical law or a full torsion dynamics model. A declared
fraction of the all-bound pool is repartitioned by an ahead preference;
copy-number-weighted protein is conserved. No strain profile is prescribed.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bridge_mechanics'))
from model import Network, bridge_edges, assemble, equilibrium, distances, re_density


def redistribute(density, multiplicity, preference, mobile=1., weights=None):
    """Mix inherited density with a normalised preference-weighted pool.

    At each site b is density PER DNA COPY; measure is copy number times
    genomic quadrature weight. This is a finite allocation experiment, not
    a kinetic rebinding model. Each molecule stays within the bound pool.
    """
    b=np.asarray(density, float); m=np.asarray(multiplicity, float)
    a=np.asarray(preference, float)
    if b.ndim != 1 or b.shape != m.shape or b.shape != a.shape:
        raise ValueError('matching one-dimensional arrays required')
    w=np.ones_like(b) if weights is None else np.asarray(weights, float)
    if (w.shape != b.shape or not all(np.isfinite(z).all() for z in (b,m,a,w))
        or np.any(b<0) or np.any(m<=0) or np.any(a<=0) or np.any(w<=0)
        or not np.isfinite(mobile) or not 0 <= mobile <= 1):
        raise ValueError('invalid pool, preference, measure or mobile fraction')
    total=np.dot(w*m,b)
    if total == 0 or mobile == 0 or np.all(a == a[0]): return b.copy()
    # Dividing by max preference prevents overflow and leaves allocation invariant.
    a=a/a.max(); tilted=b*a
    selected=total*tilted/np.dot(w*m,tilted)
    return (1-mobile)*b+mobile*selected


def drive(r=.5, width=.05, bias=1., mobile=.5, cells=1600, capture='ahead'):
    """Snapshot of the source-style cycle, then a hypothetical redistribution.

    x is an arm fraction, width is NOT in kb, bias is log preference, and
    mobile is a fraction of total bound protein. All parameters illustrative.
    """
    if (not 0<r<1 or width<=0 or not np.isfinite(width)
        or not np.isfinite(bias) or not 0<=bias<=20 or cells<10
        or capture not in ('ahead','uniform')):
        raise ValueError('invalid snapshot or capture parameters')
    x=(np.arange(cells)+.5)/cells
    b=re_density(x,.3+.6*r)
    m=np.where(x<=r,2.,1.)
    load=np.where(x>r,np.exp(-np.maximum(x-r,0)/width),0.)
    if capture == 'uniform': load=np.ones_like(x)
    preference=np.exp(bias*load)
    new=redistribute(b,m,preference,mobile)
    return dict(x=x, baseline=b, recruited=new, multiplicity=m,
                preference=preference, effective_load=load)


def mechanical_profile(p=None, r=.5, width=.05, bias=1., mobile=.5,
                       cells=1600, halfwidth=4, capture='ahead'):
    p=Network(bridge_strength=.03) if p is None else p
    d=drive(r,width,bias,mobile,cells,capture)
    loc=bridge_edges(p).mean(1)/(p.n-1)
    b_ref=re_density(loc,.3)
    m0,c0=equilibrium(*assemble(p,b_ref))
    centers,ref,_,_=distances(m0,c0,halfwidth)
    def observe(b):
        m,c=equilibrium(*assemble(p,np.interp(loc,d['x'],b)))
        _,val,_,_=distances(m,c,halfwidth)
        return val/ref-1
    old=observe(d['baseline']); new=observe(d['recruited'])
    return d,dict(x=centers/(p.n-1),before=old,after=new)


def band_statistics(profile,r=.5):
    x=profile['x'];e=profile['after']
    def av(lo,hi):
        use=(x>lo+1e-12)&(x<hi-1e-12)
        if not use.any(): raise ValueError('band has no observed segment centres')
        return float(e[use].mean())
    behind=av(r-.15,r);ahead=av(r,r+.15);far=av(r+.2,r+.35)
    return dict(behind=behind,ahead=ahead,far_ahead=far,
                localisation_contrast=ahead-far)
