"""Closed polygon geometry and homogeneous, fast-twist equilibrium energy.

Gauss convention: (dx cross dy) dot (x-y) / |x-y|**3. Each unordered
self-pair contributes twice. These functions describe a closed domain,
not the crossing-permitting effective chromosome beads in the source model.
"""
from __future__ import annotations
import numpy as np
from numpy.polynomial.legendre import leggauss


def polygon(vertices):
    p=np.asarray(vertices,dtype=float)
    if p.ndim!=2 or p.shape[1]!=3 or len(p)<4 or not np.isfinite(p).all():
        raise ValueError('Require >=4 finite 3D vertices, without a repeated last vertex')
    edges=np.roll(p,-1,axis=0)-p
    lengths=np.linalg.norm(edges,axis=1)
    if np.any(lengths<=1e-13*max(lengths.max(),1e-300)):
        raise ValueError('Zero or unresolved edge')
    return p,edges,lengths


def self_pairs(n):
    i,j=np.triu_indices(n,2)
    keep=~((i==0)&(j==n-1))
    return i[keep],j[keep]


def segment_distances(p,u,q,v):
    """Exact constrained quadratic minimum, vectorised over segment pairs."""
    w=p-q
    a=np.sum(u*u,axis=-1);b=np.sum(u*v,axis=-1);c=np.sum(v*v,axis=-1)
    d=np.sum(u*w,axis=-1);e=np.sum(v*w,axis=-1)
    candidates=[]
    for s in [0.,1.]:
        t=np.clip((e+b*s)/c,0,1)
        candidates.append(np.sum((w+s*u-t[...,None]*v)**2,axis=-1))
    for t in [0.,1.]:
        s=np.clip((b*t-d)/a,0,1)
        candidates.append(np.sum((w+s[...,None]*u-t*v)**2,axis=-1))
    normal=np.cross(u,v)
    determinant=np.sum(normal*normal,axis=-1)
    safe=determinant>np.finfo(float).tiny*a*c
    denominator=np.where(safe,determinant,1.)
    s=np.sum(np.cross(v,w)*normal,axis=-1)/denominator
    t=np.sum(np.cross(u,w)*normal,axis=-1)/denominator
    interior=np.sum((w+s[...,None]*u-t[...,None]*v)**2,axis=-1)
    interior=np.where(safe&(s>=0)&(s<=1)&(t>=0)&(t<=1),interior,np.inf)
    return np.sqrt(np.maximum(np.minimum.reduce([*candidates,interior]),0.))


def minimum_clearance(vertices):
    p,u,_=polygon(vertices);i,j=self_pairs(len(p))
    return float(np.min(segment_distances(p[i],u[i],p[j],u[j])))


def _solid_triangle(a,b,c):
    a=a/np.linalg.norm(a,axis=-1)[...,None]
    b=b/np.linalg.norm(b,axis=-1)[...,None]
    c=c/np.linalg.norm(c,axis=-1)[...,None]
    numerator=np.sum(a*np.cross(b,c),axis=-1)
    denominator=1+np.sum(a*b+b*c+c*a,axis=-1)
    return 2*np.arctan2(numerator,denominator)


def segment_gauss(p,u,q,v):
    """Unnormalised Gauss integral of nonintersecting straight segment pairs.

    Radial projection of x(s)-y(t) has the opposite orientation to
    (dx cross dy); hence the minus sign. Split the spherical quadrilateral
    into two triangles. Its signed area lies in [-2*pi,2*pi].
    """
    a=p-q;b=a+u;c=a+u-v;d=a-v
    triple=np.sum(np.cross(u,v)*a,axis=-1)
    scale=np.linalg.norm(u,axis=-1)*np.linalg.norm(v,axis=-1)*np.linalg.norm(a,axis=-1)
    planar=np.abs(triple)<=32*np.finfo(float).eps*scale
    area=_solid_triangle(a,b,c)+_solid_triangle(a,c,d)
    area=(area+2*np.pi)%(4*np.pi)-2*np.pi
    # Coplanar disjoint segments have an identically zero Gauss integrand.
    # Avoid signed-zero/atan2 branch artefacts in exactly planar references.
    return np.where(planar,0.,-area)


def writhe(vertices,check_clearance=True):
    p,u,lengths=polygon(vertices);i,j=self_pairs(len(p))
    if check_clearance and np.min(segment_distances(p[i],u[i],p[j],u[j]))<=1e-11*lengths.max():
        raise ValueError('Intersecting or numerically unresolved nonadjacent segments')
    return float(np.sum(segment_gauss(p[i],u[i],p[j],u[j]))/(2*np.pi))


def linking(first,second):
    p,u,lengths=polygon(first);q,v,other_lengths=polygon(second)
    i,j=np.indices((len(p),len(q)));i=i.ravel();j=j.ravel()
    if np.min(segment_distances(p[i],u[i],q[j],v[j]))<=1e-11*max(lengths.max(),other_lengths.max()):
        raise ValueError('Curves intersect or are numerically unresolved')
    return float(np.sum(segment_gauss(p[i],u[i],q[j],v[j]))/(4*np.pi))


def quadrature_writhe(vertices,order=16):
    """Independent tensor Gauss-Legendre integral, without solid angles.

    Not an adaptive singular-integral solver: convergence must be checked,
    especially for close approaches. Exact adjacent-pair contribution is zero.
    """
    p,u,_=polygon(vertices);i,j=self_pairs(len(p));nodes,weights=leggauss(order)
    nodes=(nodes+1)/2;weights=weights/2;total=0.
    cross=np.cross(u[i],u[j])
    for s,ws in zip(nodes,weights):
        for t,wt in zip(nodes,weights):
            r=p[i]+s*u[i]-p[j]-t*u[j]
            total+=ws*wt*np.sum(np.sum(cross*r,axis=1)/np.linalg.norm(r,axis=1)**3)
    return float(total/(2*np.pi))


def bending_energy_kbt(vertices,A):
    """WLC tangent-difference discretisation, not the full DER constitutive law.

    E/kBT = A * sum((1-cos(theta_i))/ell_bar_i). It converges to
    A/2 integral(kappa**2 ds). A and all coordinates use the same length unit.
    """
    if not np.isfinite(A) or A<=0:raise ValueError('A must be positive')
    _,u,lengths=polygon(vertices);t=u/lengths[:,None]
    cos=np.clip(np.sum(np.roll(t,1,axis=0)*t,axis=1),-1,1)
    return float(A*np.sum((1-cos)/((lengths+np.roll(lengths,1))/2)))


def twist_energy_kbt(L,C,delta_lk,wr,natural_shift_turns=0.):
    """Uniform twist minimised at fixed TOTAL linking, in units of kBT.

    delta_lk=N-Lk0 for the declared unperturbed natural reference. Changing
    natural_shift changes the reference/stress, never the topological N.
    """
    values=np.asarray([L,C,delta_lk,wr,natural_shift_turns],float)
    if not np.isfinite(values).all() or L<=0 or C<=0:raise ValueError('Invalid elastic parameters')
    residual=delta_lk-wr-natural_shift_turns
    return float(2*np.pi**2*C/L*residual**2)


def torque_over_kbt(L,C,delta_lk,wr,natural_shift_turns=0.):
    # d(E/kBT)/d(delta_lk) = 2*pi*(torque/kBT), since linking is in turns.
    twist_energy_kbt(L,C,delta_lk,wr,natural_shift_turns)
    return float(2*np.pi*C/L*(delta_lk-wr-natural_shift_turns))


def parallel_transport_twist(vertices,normals):
    """Material-frame cross-check using vertex tangent bisectors.

    This smooth-curve approximation is refined against ribbon linking;
    equality Lk=Tw+Wr is not asserted exactly at finite polygon spacing.
    Each local relative rotation must be resolved within (-pi,pi).
    """
    p,edges,lengths=polygon(vertices);t=edges/lengths[:,None]
    t=t+np.roll(t,1,axis=0);size=np.linalg.norm(t,axis=1)
    if np.any(size<1e-10):raise ValueError('Antiparallel tangent ambiguity')
    t=t/size[:,None];u=np.asarray(normals,float)
    if u.shape!=p.shape or not np.isfinite(u).all():raise ValueError('Invalid normals')
    u=u-np.sum(u*t,axis=1)[:,None]*t;size=np.linalg.norm(u,axis=1)
    if np.any(size<1e-10):raise ValueError('Normal parallel to tangent')
    u=u/size[:,None];other=np.roll(t,-1,axis=0)
    axis=np.cross(t,other);cos=np.sum(t*other,axis=1)
    if np.any(1+cos<1e-10):raise ValueError('Antiparallel transport ambiguity')
    transported=u+np.cross(axis,u)+np.cross(axis,np.cross(axis,u))/(1+cos)[:,None]
    target=np.roll(u,-1,axis=0)
    angle=np.arctan2(np.sum(other*np.cross(transported,target),axis=1),np.sum(transported*target,axis=1))
    return float(angle.sum()/(2*np.pi))


def crankshaft_proposal(vertices,i,j,angle,radius):
    """A reversible, conservative continuous-sweep crossing screen.

    Rotate the interior arc i+1,...,j-1 rigidly about the chord i--j.
    For a segment with radial extent R, displacement at every intermediate
    angle is at most d=2*R*sin(abs(angle)/2), for abs(angle)<pi.
    Segment distance is Lipschitz in endpoint displacements. Hence either
    endpoint clearance > 2*radius+d certifies the whole sweep. The symmetric
    max(start,end) rule gives the same decision for the reverse proposal.
    Adjacent segments are exempt; this is a polygon with hard nonadjacent
    segment clearance, not an exact smooth tube curvature constraint.
    """
    p,edges,lengths=polygon(vertices);n=len(p)
    if not (0<=i<j<n and j-i>=2 and abs(angle)<np.pi and radius>=0):
        raise ValueError('Invalid crankshaft proposal')
    chord=p[j]-p[i];size=np.linalg.norm(chord)
    if size<1e-12*lengths.sum():return None
    axis=chord/size;relative=p-p[i]
    radial=relative-np.sum(relative*axis,axis=1)[:,None]*axis
    move=np.zeros(n,bool);move[i+1:j]=True
    result=p.copy();part=relative[move]
    result[move]=p[i]+part*np.cos(angle)+np.cross(axis,part)*np.sin(angle)+np.sum(part*axis,axis=1)[:,None]*axis*(1-np.cos(angle))
    rotates=move|np.roll(move,-1)
    a,b=self_pairs(n);crossing=rotates[a]!=rotates[b];a=a[crossing];b=b[crossing]
    start=segment_distances(p[a],edges[a],p[b],edges[b])
    new_edges=np.roll(result,-1,axis=0)-result
    end=segment_distances(result[a],new_edges[a],result[b],new_edges[b])
    r=np.linalg.norm(radial,axis=1)
    swept=2*np.maximum(r,np.roll(r,-1))*np.sin(abs(angle)/2)*rotates
    # Only one member of each crossing pair rotates; their bounds add.
    margin=np.maximum(start,end)-swept[a]-swept[b]-2*radius
    if np.any(margin<=1e-12*lengths.sum()):return None
    return result
