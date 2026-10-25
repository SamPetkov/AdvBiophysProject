"""Moving-force null for fork-associated strain: exact, illustrative, not fitted.

Genomic coordinate s [kb], t [min]. u is displacement in a declared physical
length unit; D [kb^2/min], k [1/min], v [kb/min], J [u*kb/min].
The aligned, monotone baseline is x0(s)=c*s, with c [u/kb].
There is no explicit chromosome topology, NAP binding, branching or confinement.
"""
from dataclasses import dataclass
import numpy as np
from scipy.linalg import solve_banded

@dataclass(frozen=True)
class Parameters:
    D: float = 2000.0
    k: float = 0.3
    v: float = 26.0
    J: float = 1.0

    def validate(self):
        if any(not np.isfinite(z) for z in (self.D, self.k, self.v, self.J)):
            raise ValueError('Parameters must be finite')
        if self.D <= 0 or self.k <= 0 or self.v <= 0 or self.J <= 0:
            raise ValueError('D, k, v and J must be strictly positive')

    @property
    def q(self):
        self.validate()
        return float(np.sqrt(self.v**2 + 4*self.D*self.k))

    @property
    def lengths(self):
        q = self.q
        return 2*self.D/(q+self.v), (q+self.v)/(2*self.k)


def displacement(xi, p=Parameters()):
    """Infinite-line stationary solution of D U'' + v U' - k U = -J delta."""
    xi = np.asarray(xi, dtype=float)
    a, b = p.lengths
    exponent = np.where(xi >= 0, -xi/a, xi/b)
    return p.J/p.q * np.exp(exponent)


def segment_strain(xi, halfwidth, p=Parameters(), c=1.):
    """Exact relative segment distance in the 1D monotone embedding.

    Not Harju's full 3D ensemble observable. Exact equality to the 1D distance
    requires c > U(0)/ell_a, checked here. No absolute force calibration used.
    """
    if halfwidth <= 0 or c <= 0:
        raise ValueError('halfwidth and c must be positive')
    a, _ = p.lengths
    if c <= (p.J/p.q)/a:
        raise ValueError('Embedding may fold; signed difference is not distance')
    xi = np.asarray(xi, dtype=float)
    return (displacement(xi+halfwidth, p)-displacement(xi-halfwidth, p))/(2*halfwidth*c)


def zero_crossing(halfwidth, p=Parameters()):
    return -halfwidth*p.v/p.q


def extended_displacement(xi, offsets, weights, p=Parameters()):
    """Finite positive source distribution; weights sum to one."""
    offsets, weights = np.asarray(offsets, float), np.asarray(weights, float)
    if offsets.ndim != 1 or offsets.shape != weights.shape or not len(offsets):
        raise ValueError('Source arrays must be nonempty, equally sized vectors')
    if np.any(weights < 0) or not np.isclose(weights.sum(), 1):
        raise ValueError('Source weights must be nonnegative and sum to one')
    return sum(w*displacement(np.asarray(xi)-z, p) for z, w in zip(offsets, weights))


def extended_zero_prediction(halfwidth, offsets, weights, p=Parameters()):
    """Prediction is valid only when both sampled endpoints lie outside source.

    Does not use source strength, baseline c or geometric gain. For an unknown
    source, the intercept is a nuisance parameter calibrated at one halfwidth.
    """
    a, b = p.lengths
    offsets, weights = np.asarray(offsets, float), np.asarray(weights, float)
    Aa = np.dot(weights, np.exp(offsets/a))
    Ab = np.dot(weights, np.exp(-offsets/b))
    pred = halfwidth*(a-b)/(a+b) + a*b/(a+b)*np.log(Aa/Ab)
    if not (pred+halfwidth > offsets.max() and pred-halfwidth < offsets.min()):
        raise ValueError('Endpoints do not straddle the whole source')
    return float(pred)


def memory_response(xi, tau, p=Parameters()):
    """Positive local first-order readout tau*y_t+y=u, steady in moving frame.

    This is a separate observation-model control, not the displacement gradient.
    Forward exponential decay length is unchanged; backward tail can be longer.
    """
    if tau <= 0:
        raise ValueError('tau must be positive')
    xi=np.asarray(xi, float); a,b=p.lengths; m=p.v*tau
    val=np.empty_like(xi)
    front=xi>=0
    val[front]=a/(a+m)*np.exp(-xi[front]/a)
    z=xi[~front]
    if np.isclose(m,b,rtol=1e-10,atol=1e-12):
        val[~front]=np.exp(z/b)*(-z/b+a/(a+b))
    else:
        val[~front]=b/(b-m)*np.exp(z/b)+(a/(a+m)-b/(b-m))*np.exp(z/m)
    return p.J/p.q*val


def finite_difference_solution(p=Parameters(), dx=1., radius=3000.):
    """Independent centered-difference BVP with zero far boundaries.

    No use of the analytical solution in assembly. Positive point source at 0.
    Monotonic discretization is required: |v|*dx < 2D.
    """
    p.validate()
    if dx<=0 or radius<=0 or p.v*dx>=2*p.D:
        raise ValueError('Invalid spacing/domain or non-monotone stencil')
    n=int(round(2*radius/dx))+1
    if n%2==0 or not np.isclose((n-1)*dx, 2*radius):
        raise ValueError('Grid must contain origin exactly')
    x=np.linspace(-radius,radius,n)
    ab=np.zeros((3,n)); ab[1]=-2*p.D/dx**2-p.k
    ab[0,1:]=p.D/dx**2+p.v/(2*dx)
    ab[2,:-1]=p.D/dx**2-p.v/(2*dx)
    ab[1,0]=ab[1,-1]=1.; ab[0,1]=0.; ab[2,-2]=0.
    rhs=np.zeros(n); rhs[n//2]=-p.J/dx
    return x, solve_banded((1,1),ab,rhs)
