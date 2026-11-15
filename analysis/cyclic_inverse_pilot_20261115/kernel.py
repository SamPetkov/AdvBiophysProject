"""Separate stationary local/cyclic composition; physical model is unchanged."""
import numpy as np
from numba import njit

from common import FIELDS
from fast_closed_domain import _components,_proposal,_observables
from localized_domain import _bending,_twist_parameters,chord_profiles


@njit(cache=True,nogil=True)
def advance(p,a,c,natural,starts,spans,angles,logu,shifts,cyclic_logu,hybrid):
    p=p.copy()
    wr,_,L,_=_components(p,1.,False)
    factor,delta,_,_=_twist_parameters(p,c,natural,2,True,L)
    bend=_bending(p,a); energy=bend+factor*(delta-wr)**2
    counters=np.zeros(4,dtype=np.int64)
    cy=0
    for i in range(len(starts)):
        q,safe=_proposal(p,starts[i],spans[i],angles[i],.0015,6,L)
        if not safe: counters[1]+=1
        else:
            qw,_,_,_=_components(q,1.,False)
            qb=_bending(q,a); qe=qb+factor*(delta-qw)**2
            if logu[i]<min(0.,energy-qe):
                p=q; wr=qw; bend=qb; energy=qe; counters[0]+=1
        if hybrid and (i+1)%4==0:
            q=np.empty_like(p); k=shifts[cy]
            for j in range(len(p)): q[j]=p[(j+k)%len(p)]
            qb=_bending(q,a)
            counters[2]+=1
            if cyclic_logu[cy]<min(0.,bend-qb):
                p=q; bend=qb; energy=bend+factor*(delta-wr)**2; counters[3]+=1
            cy+=1
    return p,np.array([wr,energy,bend]),counters


def draw(p,scalars):
    profiles=chord_profiles(p)
    rg,_=_observables(p)
    q,h=profiles['quarter'],profiles['half']
    return np.r_[scalars,rg,q.mean(),h.mean(),q[0],q[len(p)//2]],q,h


def randoms(local_rng,cyclic_rng,n,hybrid,count=100):
    from run_sampling_campaign import proposals
    if count%4: raise ValueError('Use complete four-crankshaft macrocycles')
    arrays=proposals(local_rng,n,count)
    shifts=cyclic_rng.integers(0,n,count//4) if hybrid else np.zeros(count//4,dtype=np.int64)
    logu=np.log(np.maximum(cyclic_rng.random(count//4),np.finfo(float).tiny)) if hybrid else np.zeros(count//4)
    return (*arrays,shifts,logu,hybrid)
