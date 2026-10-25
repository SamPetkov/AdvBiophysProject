"""Observation and reaction-balance checks for a moving-force chromosome null.

These are mathematical controls, not parameters fitted to a bacterial organism.
Orientation average uses a fixed segment length and a von Mises--Fisher polar
angle distribution. A displacement independent of a centrally symmetric segment
cannot reduce its mean norm (convexity plus symmetry); polar order matters.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from model import Parameters, displacement


def isotropic_mean_norm(radius: float, shift: float) -> float:
    """Exact <|R+shift*ez|>, R uniform on a sphere of fixed radius in 3D."""
    if not np.isfinite(radius) or radius <= 0 or not np.isfinite(shift):
        raise ValueError('Finite positive radius and finite shift required')
    a = abs(shift)
    return radius + a*a/(3*radius) if a <= radius else a + radius*radius/(3*a)


def polar_mean_norm(radius: float, shift: float, concentration: float) -> float:
    """Independent deterministic axial shift; vMF polar order beta >= 0.

    Integrates the mean norm, NOT a norm of the mean or RMS distance.
    beta is an illustrative orientation parameter, not estimated from Harju.
    """
    if not all(np.isfinite(z) for z in (radius, shift, concentration)):
        raise ValueError('Inputs must be finite')
    if radius <= 0 or concentration < 0:
        raise ValueError('Require radius > 0 and concentration >= 0')
    beta = concentration
    if beta == 0:
        density = lambda mu: .5
    else:
        norm = beta / (-np.expm1(-2*beta))
        density = lambda mu: norm*np.exp(beta*(mu-1))
    fun = lambda mu: density(mu)*np.sqrt(max(0.,radius**2+shift**2+2*radius*shift*mu))
    value, error = quad(fun, -1., 1., epsabs=2e-12, epsrel=2e-12, limit=150)
    if error > 1e-8*max(1., abs(value)):
        raise ArithmeticError('Quadrature did not meet requested precision')
    return float(value)


def affine_axial_mean_norm(radius: float, strain: float) -> float:
    """Isotropic fixed-radius segment under Rz -> (1+strain)*Rz.

    Unlike an independent shift, this deformation is correlated with R and
    can compress a centrally symmetric distribution. It is a control against
    incorrectly promoting the independent-shift theorem to all mechanics.
    """
    if not all(np.isfinite(z) for z in (radius, strain)) or radius <= 0 or strain <= -1:
        raise ValueError('Require positive radius and a non-inverting axial strain > -1')
    value, error = quad(lambda mu: .5*radius*np.sqrt(1+(2*strain+strain**2)*mu**2),
                        -1., 1., epsabs=2e-12, epsrel=2e-12)
    if error > 1e-8*max(1., abs(value)):
        raise ArithmeticError('Quadrature did not meet requested precision')
    return float(value)


def polarisation(concentration: float) -> float:
    beta = float(concentration)
    if not np.isfinite(beta) or beta < 0:
        raise ValueError('beta must be finite and nonnegative')
    if beta < 1e-3:
        return beta/3-beta**3/45+2*beta**5/945
    return float(1/np.tanh(beta)-1/beta)


def signed_source_tails(offsets, strengths, p=Parameters()):
    """Exponential tail amplitudes for a finite sum of point forces.

    Strengths may have either sign: internal equal/opposite forces are allowed.
    The multiplicative p.J is retained and has the units declared in model.py.
    """
    z, w = np.asarray(offsets, float), np.asarray(strengths, float)
    if z.ndim != 1 or z.shape != w.shape or not len(z):
        raise ValueError('Nonempty equally sized source vectors required')
    if not np.all(np.isfinite(z)) or not np.all(np.isfinite(w)):
        raise ValueError('Source vectors must be finite')
    a,b = p.lengths
    return (float(p.J/p.q*np.dot(w, np.exp(z/a))),
            float(p.J/p.q*np.dot(w, np.exp(-z/b))))


def signed_source_displacement(x, offsets, strengths, p=Parameters()):
    signed_source_tails(offsets, strengths, p)  # validates the source
    return sum(w*displacement(np.asarray(x)-z,p) for z,w in zip(offsets,strengths))


def crossing_from_tails(halfwidth, Aa, Ab, support, p=Parameters()):
    """Conditional zero formula: same-sign nonzero tails and straddling endpoints."""
    if not all(np.isfinite(z) for z in (halfwidth,Aa,Ab,*support)) or halfwidth <= 0:
        raise ValueError('Finite inputs and positive halfwidth required')
    if Aa*Ab <= 0:
        raise ValueError('Opposite-sign or zero tails: no straddling zero follows')
    left,right = support
    if left > right:
        raise ValueError('Invalid support interval')
    a,b = p.lengths
    root = halfwidth*(a-b)/(a+b)+a*b/(a+b)*np.log(Aa/Ab)
    if not (root-halfwidth < left and root+halfwidth > right):
        raise ValueError('Predicted endpoints do not straddle source support')
    return float(root)


def absolute_segment_change(x, halfwidth, p=Parameters()):
    if not np.isfinite(halfwidth) or halfwidth <= 0:
        raise ValueError('Positive finite halfwidth required')
    return displacement(np.asarray(x)+halfwidth,p)-displacement(np.asarray(x)-halfwidth,p)


def run(out=None):
    out = Path(out) if out else Path(__file__).parent/'literature_results'
    out.mkdir(parents=True, exist_ok=True)
    rows=[]
    for beta in (0., .25, 1., 4.):
        rows.append({'orientation_concentration':beta,'polarisation':polarisation(beta),
                     'mean_distance_change_for_shift_minus_0p1':polar_mean_norm(1.,-.1,beta)-1.,
                     'mean_distance_change_for_shift_plus_0p1':polar_mean_norm(1.,.1,beta)-1.})
    p=Parameters(); z=np.array([-5.,5.]); w=np.array([1.,-1.])
    Aa,Ab=signed_source_tails(z,w,p)
    payload={'status':'Analytical observation/source controls; no biological fitting.',
             'orientation_examples':rows,
             'force_dipole':{'offsets_kb':z.tolist(),'relative_strengths':w.tolist(),
                             'net_force':float(w.sum()),'ahead_amplitude':Aa,'behind_amplitude':Ab,
                             'same_sign_tail_condition':bool(Aa*Ab>0)},
             'no_bulk_restoring_term':'A decaying two-sided stationary solution requires zero net force when kappa=0.',
             'isotropic_example':{'relative_shift':.1,'relative_extension':isotropic_mean_norm(1.,.1)-1.},
             'correlated_affine_control':{'axial_strain':-.1,'mean_distance_change':affine_axial_mean_norm(1.,-.1)-1.},
             'interpretation':'Polarisation is not fitted. The independent-shift restriction does not cover correlated affine strain, which can compress an isotropic segment ensemble.'}
    (out/'literature_checks.json').write_text(json.dumps(payload,indent=2)+'\n')
    print(json.dumps(payload,indent=2))
    return payload

if __name__=='__main__':
    run()
