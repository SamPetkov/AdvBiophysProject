"""Optional calibration for a free, open, three-dimensional discrete WLC.

The energy is E/kBT = kappa * sum(1 - t_i dot t_{i+1}), with equal
bond length a and product sphere measure product dOmega(t_i).  Its exact
open-chain correlation is <t_i dot t_{i+m}> = Langevin(kappa)**m.
This module changes no simulation Hamiltonian and has no ring/topology fit.
All lengths must use one common unit; kappa is dimensionless.
"""
import math


def _nonnegative_finite(value, name):
    value = float(value)
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"{name} must be finite and nonnegative")
    return value


def _bond_length(value):
    value = _nonnegative_finite(value, "bond_length")
    if value == 0:
        raise ValueError("bond_length must be positive")
    return value


def _small_langevin(k):
    x = k * k
    return k * (1/3 + x * (-1/45 + x * (2/945 + x * (-1/4725 + x * 2/93555))))


def _log_correlation(k):
    if k == 0:
        return -math.inf
    if k < 0.05:
        x = k*k
        factor = 1/3 + x * (-1/45 + x * (2/945 + x * (-1/4725 + x * 2/93555)))
        return math.log(k) + math.log(factor)
    # Work with the deficit 1-c, avoiding cancellation as c approaches one.
    e = math.exp(-2*k)
    deficit = 1/k - 2*e/(-math.expm1(-2*k))
    return math.log1p(-deficit)


def tangent_correlation(kappa):
    """Return coth(kappa)-1/kappa, continuously extended to zero at kappa=0.

For extreme stiffness the result can round to one; the persistence function
uses the accurate logarithmic deficit internally and does not lose that scale.
"""
    k = _nonnegative_finite(kappa, "kappa")
    if k < 0.05:
        return _small_langevin(k)
    return math.exp(_log_correlation(k))


def effective_persistence_length(bond_length, kappa):
    """Return the exponential tangent-decay length -a/log(Langevin(kappa)).

At kappa=0 distinct bonds are uncorrelated and this decay length is zero.
It is not the alternative integrated-correlation or half-Kuhn-length convention.
"""
    a = _bond_length(bond_length)
    k = _nonnegative_finite(kappa, "kappa")
    return 0.0 if k == 0 else -a / _log_correlation(k)


def coupling_for_persistence_length(bond_length, persistence_length):
    """Invert the open-chain decay length, returning dimensionless kappa.

Use expm1 for stiff chains and an inverse-Langevin series for very flexible
chains. A positive target below the representable coupling range raises
OverflowError; it is never silently represented by zero stiffness.
"""
    a = _bond_length(bond_length)
    lp = _nonnegative_finite(persistence_length, "persistence_length")
    if lp == 0:
        return 0.0
    alpha = a/lp
    if not math.isfinite(alpha) or alpha == 0:
        raise OverflowError("bond_length/persistence_length is outside floating-point range")
    if alpha >= 5:
        c = math.exp(-alpha)
        if c == 0:
            raise OverflowError("required positive coupling is below floating-point range")
        z = c*c
        return c * (3 + z * (9/5 + z * (297/175 + z * 1539/875)))
    # L(k) > 1-1/k guarantees that 1/(1-target_c) is an upper bound.
    lo, hi = 0.0, 1/(-math.expm1(-alpha))
    if not math.isfinite(hi):
        raise OverflowError("required coupling is above floating-point range")
    for _ in range(120):
        mid = lo + (hi-lo)/2
        if mid == lo or mid == hi:
            break
        if _log_correlation(mid) < -alpha:
            lo = mid
        else:
            hi = mid
    return lo + (hi-lo)/2
