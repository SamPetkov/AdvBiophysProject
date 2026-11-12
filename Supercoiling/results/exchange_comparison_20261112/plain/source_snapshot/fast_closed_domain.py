"""Compiled, reversible closed-polygon sampling kernels.

The scalar Gauss/clearance calculations are checked against closed_domain.py
and its independent quadrature.  No fastmath or random generator is used.
The caller supplies state-independent cyclic arcs, symmetric angles and log
uniform variates.  Adaptive clearance tests are conservative and symmetric
under path reversal in exact arithmetic; unresolved intervals are rejected.

The target is the discrete fixed-bond tangent measure conditioned on closure,
with bending plus homogeneous fast-equilibrated twist energy and hard
nonadjacent-segment clearance, restricted to the component reachable from
the initial polygon.  This is not an arbitrary Cartesian constraint-surface
measure, a smooth tube model, or a proof of mixing/topological exactness in
floating-point arithmetic. Monte Carlo proposals have no physical duration.
"""
from __future__ import annotations

import numpy as np
from numba import njit

_EPS = np.finfo(np.float64).eps
_TINY = np.finfo(np.float64).tiny


@njit(cache=True)
def _dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


@njit(cache=True)
def _cross(a, b):
    return np.array((a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],
                     a[0]*b[1]-a[1]*b[0]))


@njit(cache=True)
def _norm(a):
    return np.sqrt(_dot(a, a))


@njit(cache=True)
def _clamp01(x):
    return min(1.0, max(0.0, x))


@njit(cache=True, inline="always")
def _distance_sq(wx,wy,wz,ux,uy,uz,vx,vy,vz,s,t):
    x=wx+s*ux-t*vx; y=wy+s*uy-t*vy; z=wz+s*uz-t*vz
    return x*x+y*y+z*z


@njit(cache=True, inline="always")
def _segment_distance(p,p1,q,q1):
    """Complete constrained quadratic minimum, without per-pair arrays."""
    ux=p1[0]-p[0];uy=p1[1]-p[1];uz=p1[2]-p[2]
    vx=q1[0]-q[0];vy=q1[1]-q[1];vz=q1[2]-q[2]
    wx=p[0]-q[0];wy=p[1]-q[1];wz=p[2]-q[2]
    a=ux*ux+uy*uy+uz*uz;b=ux*vx+uy*vy+uz*vz;c=vx*vx+vy*vy+vz*vz
    d=ux*wx+uy*wy+uz*wz;e=vx*wx+vy*wy+vz*wz
    best=_distance_sq(wx,wy,wz,ux,uy,uz,vx,vy,vz,0.0,_clamp01(e/c))
    best=min(best,_distance_sq(wx,wy,wz,ux,uy,uz,vx,vy,vz,1.0,_clamp01((e+b)/c)))
    best=min(best,_distance_sq(wx,wy,wz,ux,uy,uz,vx,vy,vz,_clamp01(-d/a),0.0))
    best=min(best,_distance_sq(wx,wy,wz,ux,uy,uz,vx,vy,vz,_clamp01((b-d)/a),1.0))
    nx=uy*vz-uz*vy;ny=uz*vx-ux*vz;nz=ux*vy-uy*vx
    determinant=nx*nx+ny*ny+nz*nz
    if determinant>_TINY*a*c:
        s=((vy*wz-vz*wy)*nx+(vz*wx-vx*wz)*ny+(vx*wy-vy*wx)*nz)/determinant
        t=((uy*wz-uz*wy)*nx+(uz*wx-ux*wz)*ny+(ux*wy-uy*wx)*nz)/determinant
        if 0.0<=s<=1.0 and 0.0<=t<=1.0:
            best=min(best,_distance_sq(wx,wy,wz,ux,uy,uz,vx,vy,vz,s,t))
    return np.sqrt(max(0.0,best))


@njit(cache=True, inline="always")
def _solid_triangle_xyz(ax,ay,az,bx,by,bz,cx,cy,cz):
    an=np.sqrt(ax*ax+ay*ay+az*az)
    bn=np.sqrt(bx*bx+by*by+bz*bz)
    cn=np.sqrt(cx*cx+cy*cy+cz*cz)
    ax/=an;ay/=an;az/=an;bx/=bn;by/=bn;bz/=bn;cx/=cn;cy/=cn;cz/=cn
    numerator=ax*(by*cz-bz*cy)+ay*(bz*cx-bx*cz)+az*(bx*cy-by*cx)
    denominator=1.0+ax*bx+ay*by+az*bz+bx*cx+by*cy+bz*cz+cx*ax+cy*ay+cz*az
    return 2.0*np.arctan2(numerator,denominator)


@njit(cache=True, inline="always")
def _segment_gauss(p,p1,q,q1):
    ux=p1[0]-p[0];uy=p1[1]-p[1];uz=p1[2]-p[2]
    vx=q1[0]-q[0];vy=q1[1]-q[1];vz=q1[2]-q[2]
    ax=p[0]-q[0];ay=p[1]-q[1];az=p[2]-q[2]
    triple=(uy*vz-uz*vy)*ax+(uz*vx-ux*vz)*ay+(ux*vy-uy*vx)*az
    scale=np.sqrt(ux*ux+uy*uy+uz*uz)*np.sqrt(vx*vx+vy*vy+vz*vz)*np.sqrt(ax*ax+ay*ay+az*az)
    if abs(triple)<=32.0*_EPS*scale:
        return 0.0
    bx=ax+ux;by=ay+uy;bz=az+uz
    cx=bx-vx;cy=by-vy;cz=bz-vz
    dx=ax-vx;dy=ay-vy;dz=az-vz
    area=_solid_triangle_xyz(ax,ay,az,bx,by,bz,cx,cy,cz)+_solid_triangle_xyz(ax,ay,az,cx,cy,cz,dx,dy,dz)
    area=(area+2.0*np.pi)%(4.0*np.pi)-2.0*np.pi
    return -area


@njit(cache=True)
def _components(p,A,with_clearance):
    n = len(p); contour = 0.0; bending = 0.0; gauss = 0.0
    clearance = np.inf
    lengths = np.empty(n)
    for i in range(n):
        lengths[i] = _norm(p[(i+1)%n]-p[i]); contour += lengths[i]
    for i in range(n):
        previous = (i-1)%n
        cosine = _dot(p[i]-p[previous],p[(i+1)%n]-p[i])/(lengths[previous]*lengths[i])
        cosine = min(1.0,max(-1.0,cosine))
        bending += A*(1.0-cosine)/(0.5*(lengths[previous]+lengths[i]))
        for j in range(i+2,n):
            if i == 0 and j == n-1:
                continue
            gauss += _segment_gauss(p[i],p[(i+1)%n],p[j],p[(j+1)%n])
            if with_clearance:
                clearance = min(clearance,_segment_distance(p[i],p[(i+1)%n],p[j],p[(j+1)%n]))
    return gauss/(2.0*np.pi), bending, contour, clearance


@njit(cache=True)
def _rotate_point(point,origin,axis,angle):
    part = point-origin; cs = np.cos(angle); sn = np.sin(angle)
    return origin+part*cs+_cross(axis,part)*sn+axis*_dot(part,axis)*(1.0-cs)


@njit(cache=True)
def _pair_sweep(p0,p1,q0,q1,end0,end1,origin,axis,angle,radial,
                threshold,max_depth,lo,hi,dlo,dhi,depth):
    """Depth-first dyadic screening, sharing scratch arrays between pairs."""
    start_distance = _segment_distance(p0,p1,q0,q1)
    end_distance = _segment_distance(end0,end1,q0,q1)
    if min(start_distance,end_distance) <= threshold:
        return False
    lo[0] = 0.0; hi[0] = angle
    dlo[0] = start_distance; dhi[0] = end_distance; depth[0] = 0
    count = 1
    while count:
        count -= 1
        a = lo[count]; b = hi[count]
        da = dlo[count]; db = dhi[count]; level = depth[count]
        displacement = 2.0*radial*np.sin(abs(b-a)/2.0)
        if max(da,db)-displacement > threshold:
            continue
        if level >= max_depth:
            return False
        mid = 0.5*(a+b)
        dm = _segment_distance(_rotate_point(p0,origin,axis,mid),
                               _rotate_point(p1,origin,axis,mid),q0,q1)
        if dm <= threshold:
            return False
        lo[count] = a; hi[count] = mid
        dlo[count] = da; dhi[count] = dm; depth[count] = level+1
        count += 1
        lo[count] = mid; hi[count] = b
        dlo[count] = dm; dhi[count] = db; depth[count] = level+1
        count += 1
    return True


@njit(cache=True)
def _proposal(p,start,span,angle,radius,max_depth,L):
    n = len(p); end = (start+span)%n
    origin = p[start]; chord = p[end]-origin; length = _norm(chord)
    if length <= 1e-12*L:
        return p.copy(),False
    axis = chord/length; q = p.copy()
    radii = np.zeros(n)
    for offset in range(1,span):
        index = (start+offset)%n
        q[index] = _rotate_point(p[index],origin,axis,angle)
        relative = p[index]-origin
        radial = relative-axis*_dot(relative,axis)
        radii[index] = _norm(radial)
    # Arc endpoints are on the axis and have exactly zero sweep radius.
    lo=np.empty(max_depth+2); hi=np.empty(max_depth+2)
    dlo=np.empty(max_depth+2); dhi=np.empty(max_depth+2)
    depth=np.empty(max_depth+2,np.int64)
    threshold = 2.0*radius+1e-12*L
    for i in range(n):
        moving_i = (i-start)%n < span
        for j in range(i+2,n):
            if i == 0 and j == n-1:
                continue
            moving_j = (j-start)%n < span
            if moving_i == moving_j:
                continue
            moving = i if moving_i else j
            fixed = j if moving_i else i
            radial = max(radii[moving],radii[(moving+1)%n])
            if not _pair_sweep(p[moving],p[(moving+1)%n],
                               p[fixed],p[(fixed+1)%n],q[moving],q[(moving+1)%n],
                               origin,axis,angle,radial,threshold,max_depth,
                               lo,hi,dlo,dhi,depth):
                return q,False
    return q,True


@njit(cache=True)
def _observables(p):
    n=len(p); center=np.zeros(3)
    for i in range(n):
        center += p[i]
    center /= n
    rg2=0.0; chord=0.0; offset=n//4
    for i in range(n):
        r=p[i]-center; rg2 += _dot(r,r)
        chord += _norm(p[(i+offset)%n]-p[i])
    return np.sqrt(rg2/n),chord/n


@njit(cache=True, nogil=True)
def _advance(p,A,C,effective_delta,radius,starts,spans,angles,log_uniforms,
             record_stride,max_depth):
    p=p.copy(); wr,eb,L,_ = _components(p,A,False)
    factor=2.0*np.pi**2*C/L
    energy=eb+factor*(effective_delta-wr)**2
    draws=np.empty((len(starts)//record_stride,5))
    accepted=0; rejected=0; draw=0
    for step in range(len(starts)):
        q,safe=_proposal(p,starts[step],spans[step],angles[step],radius,max_depth,L)
        if not safe:
            rejected += 1
        else:
            trial_wr,trial_eb,_,_=_components(q,A,False)
            trial_energy=trial_eb+factor*(effective_delta-trial_wr)**2
            if log_uniforms[step] < min(0.0,energy-trial_energy):
                p=q;wr=trial_wr;eb=trial_eb;energy=trial_energy;accepted += 1
        # Record proposal time, not accepted-move time; rejection states count.
        if (step+1)%record_stride == 0:
            rg,chord=_observables(p)
            draws[draw,0]=wr;draws[draw,1]=energy;draws[draw,2]=eb
            draws[draw,3]=rg;draws[draw,4]=chord;draw += 1
    return p,draws,np.array([accepted,rejected],dtype=np.int64)


def _polygon(vertices):
    p=np.ascontiguousarray(vertices,dtype=np.float64)
    if p.ndim != 2 or p.shape[1] != 3 or len(p)<4 or not np.isfinite(p).all():
        raise ValueError('Expected at least four finite 3D vertices')
    lengths=np.linalg.norm(np.roll(p,-1,axis=0)-p,axis=1)
    if np.any(lengths <= 1e-13*max(float(lengths.max()),1e-300)):
        raise ValueError('Zero or unresolved polygon edge')
    return p,lengths


def geometric_components(vertices,A):
    """Return (writhe, bending_energy_kbt, contour_length, min_clearance)."""
    p,_=_polygon(vertices)
    if not np.isfinite(A) or A<=0:
        raise ValueError('A must be finite and positive')
    return tuple(float(x) for x in _components(p,float(A),True))


def propose(vertices,start,span,angle,radius,max_depth=6):
    """Return a screened cyclic crankshaft polygon, or None on rejection.

    The moved interior indices are (start+1)...(start+span-1) modulo n.
    Every bond length is preserved. Disjoint endpoints do not by themselves
    certify the move: every rotating/fixed segment pair must pass the sweep.
    """
    p,lengths=_polygon(vertices);n=len(p)
    if (isinstance(start,bool) or isinstance(span,bool) or
        int(start)!=start or int(span)!=span or not 0<=start<n or not 2<=span<=n-2 or
        not np.isfinite(angle) or not abs(angle)<np.pi or
        not np.isfinite(radius) or radius<0 or int(max_depth)!=max_depth or not 0<=max_depth<=12):
        raise ValueError('Invalid cyclic crankshaft parameters')
    initial=_components(p,1.0,True)
    if initial[3] <= 2*radius+1e-12*initial[2]:
        return None
    q,okay=_proposal(p,int(start),int(span),float(angle),float(radius),int(max_depth),float(lengths.sum()))
    return q if okay else None


def advance(vertices,A,C,effective_delta,radius,starts,spans,angles,log_uniforms,
            record_stride=50,max_depth=6):
    """Advance a fixed Hamiltonian using pre-generated proposal randomness.

    Returns (final_vertices,draws,counters). Columns of draws are writhe,
    total E/kBT, bending E/kBT, radius of gyration, and mean L/4 chord.
    Counters are accepted and rejected_by_sweep. Draws occur after proposals
    record_stride, 2*record_stride, ... including both kinds of rejection.
    Initial bonds must be equilateral and n divisible by four; the chord is
    then precisely the mean Euclidean endpoint distance at contour L/4.
    """
    p,lengths=_polygon(vertices);n=len(p)
    params=np.asarray([A,C,effective_delta,radius],float)
    if not np.isfinite(params).all() or A<=0 or C<=0 or radius<0:
        raise ValueError('Invalid elastic parameters')
    if n%4 or np.max(abs(lengths-lengths.mean())) > 1e-9*lengths.mean():
        raise ValueError('Quarter-contour readout requires an equilateral polygon and n divisible by four')
    if int(record_stride)!=record_stride or record_stride<1 or int(max_depth)!=max_depth or not 0<=max_depth<=12:
        raise ValueError('Invalid recording stride or sweep depth')
    raw_starts=np.asarray(starts);raw_spans=np.asarray(spans)
    starts=np.ascontiguousarray(raw_starts,dtype=np.int64)
    spans=np.ascontiguousarray(raw_spans,dtype=np.int64)
    angles=np.ascontiguousarray(angles,dtype=np.float64)
    log_uniforms=np.ascontiguousarray(log_uniforms,dtype=np.float64)
    arrays=(starts,spans,angles,log_uniforms)
    if any(a.ndim!=1 or len(a)!=len(starts) for a in arrays):
        raise ValueError('Proposal arrays must be equally sized vectors')
    if (not np.array_equal(raw_starts,starts) or not np.array_equal(raw_spans,spans) or
        np.any(starts<0) or np.any(starts>=n) or np.any(spans<2) or np.any(spans>n-2) or
        not np.isfinite(angles).all() or np.any(abs(angles)>=np.pi) or
        not np.isfinite(log_uniforms).all() or np.any(log_uniforms>0)):
        raise ValueError('Invalid proposal array entries')
    initial=_components(p,float(A),True)
    if initial[3] <= 2*radius+1e-12*initial[2]:
        raise ValueError('Initial polygon violates segment clearance')
    return _advance(p,float(A),float(C),float(effective_delta),float(radius),
                    starts,spans,angles,log_uniforms,int(record_stride),int(max_depth))
