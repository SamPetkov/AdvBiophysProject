"""Count-aware Gaussian DNA-crosslink control; NOT a topology/GapR model.

For one Cartesian coordinate, free-chain increment variance is proportional to
contour length. Harmonic crosslinks penalize interval sums. The low-rank Gaussian
conditioning formula is exact for each specified crosslink graph. Protein counts
and independent uniform loop positions are stipulated, not measured.
"""
from __future__ import annotations
from math import isfinite
import numpy as np
from scipy.stats import poisson, binom


def _positive(x, name):
    if not (isfinite(x) and x > 0):
        raise ValueError(f'{name} must be finite and positive')


def effective_length(span, starts, ends, compliance=0.0):
    """Exact conditional coordinate variance in contour-length units.

    starts/ends: (..., nloops). compliance: nonnegative scalar, same units as
    span; zero is a hard contact. Redundant hard constraints use a pseudoinverse.
    Global translation is irrelevant; there is no confinement or endpoint force.
    """
    _positive(span, 'span')
    if not (isfinite(compliance) and compliance >= 0):
        raise ValueError('Nonnegative finite compliance required')
    a, b = np.asarray(starts, float), np.asarray(ends, float)
    if a.shape != b.shape or a.ndim < 1:
        raise ValueError('Matching arrays with final loop axis required')
    if not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('Finite coordinates required')
    if np.any(a < 0) or np.any(b > span) or np.any(b <= a):
        raise ValueError('Loops must lie strictly ordered within the segment')
    n = a.shape[-1]
    if n == 0:
        return np.full(a.shape[:-1], span)
    overlap = np.maximum(0., np.minimum(b[..., :, None], b[..., None, :])
                              - np.maximum(a[..., :, None], a[..., None, :]))
    C = overlap + compliance*np.eye(n)
    ell = b-a
    # Direct solve for generic graphs; pseudoinverse for redundant hard contacts.
    try:
        sol = np.linalg.solve(C, ell[..., None])[..., 0]
        reduction = np.sum(ell*sol, axis=-1)
    except np.linalg.LinAlgError:
        if compliance > 0:
            raise

        w, V = np.linalg.eigh(C)
        scale = np.maximum(w[..., -1:], np.finfo(float).tiny)
        good = w > 64*np.finfo(float).eps*n*scale
        coeff = np.einsum('...ij,...i->...j', V, ell)
        inv = np.zeros_like(w)
        np.divide(1., w, out=inv, where=good)
        reduction = np.sum(coeff*coeff*inv, axis=-1)
    value = span-reduction
    tolerance = 2e-9*span
    if np.any(value < -tolerance) or np.any(value > span+tolerance):
        raise FloatingPointError('Conditional variance violates positivity')
    # Only remove floating roundoff after testing; never repair a negative model.
    return np.clip(value, 0., span)


def discrete_laplacian_length(span, starts, ends, compliance):
    """Independent graph-Laplacian calculation for positive-compliance links."""
    _positive(span, 'span'); _positive(compliance, 'compliance')
    a, b = np.asarray(starts, float), np.asarray(ends, float)
    effective_length(span, a, b, compliance)  # validation only
    nodes = np.unique(np.r_[0., a, b, span])
    H = np.zeros((len(nodes), len(nodes)))
    for i, dx in enumerate(np.diff(nodes)):
        w = 1/dx
        H[i, i] += w; H[i+1, i+1] += w
        H[i, i+1] -= w; H[i+1, i] -= w
    for lo, hi in zip(a, b):
        i, j = np.searchsorted(nodes, [lo, hi]); w = 1/compliance
        H[i, i] += w; H[j, j] += w
        H[i, j] -= w; H[j, i] -= w
    # Ground first node; inverse diagonal equals endpoint resistance.
    e = np.zeros(len(nodes)-1); e[-1] = 1.
    return float(np.linalg.solve(H[1:, 1:], e)[-1])


def count_weights(mu, nmax, family='poisson', total=500):
    mu = np.asarray(mu, float)
    if not np.isfinite(mu).all() or np.any(mu < 0) or nmax < 0:
        raise ValueError('Finite nonnegative means and nmax required')
    n = np.arange(nmax+1)
    if family == 'poisson':
        w = poisson.pmf(n, mu[..., None]); tail = poisson.sf(nmax, mu)
    elif family == 'binomial':
        if int(total) != total or total <= 0 or np.any(mu > total):
            raise ValueError('Invalid finite-count distribution')
        w = binom.pmf(n, int(total), mu[..., None]/total)
        tail = binom.sf(nmax, int(total), mu/total)
    else:
        raise ValueError('Choose poisson or binomial')
    return w, tail


def mixture(mu, conditional_norms, span=40., family='poisson', total=500):
    """Mean norm up to common Maxwell prefactor, and an explicit tail bound.

    Do not renormalize a truncated count distribution: every omitted term lies
    in [0, sqrt(span)]. conditional_norms may have leading independent-batch axes.
    """
    _positive(span, 'span')
    r = np.asarray(conditional_norms, float)
    if r.ndim < 1 or not np.isfinite(r).all() or np.any(r < 0) or np.any(r > np.sqrt(span)*(1+1e-10)):
        raise ValueError('Invalid conditional mean norms')
    w, tail = count_weights(mu, r.shape[-1]-1, family, total)
    return np.einsum('...n,bn->b...', w, r.reshape((-1, r.shape[-1]))), np.sqrt(span)*tail


def relative_distance(mu0, mu1, conditional_norms, span=40., family='poisson', total=500):
    a, ta = mixture(mu0, conditional_norms, span, family, total)
    b, tb = mixture(mu1, conditional_norms, span, family, total)
    if np.any(a <= 0):
        raise ValueError('Positive baseline mean required')
    nominal = b/a-1
    lower = b/(a+ta)-1
    upper = (b+tb)/a-1
    return nominal, lower, upper


def invalid_linear_probability(mu, action, span=40., family='poisson', total=500):
    """Probability that the old V=L-action*N prescription is nonpositive."""
    _positive(span, 'span')
    if not (isfinite(action) and action >= 0):
        raise ValueError('Nonnegative finite action required')
    mu = np.asarray(mu, float)
    if not np.isfinite(mu).all() or np.any(mu < 0):
        raise ValueError('Invalid means')
    if action == 0:
        return np.zeros_like(mu)
    first_bad = int(np.ceil(span/action))
    if family == 'poisson':
        return poisson.sf(first_bad-1, mu)
    if family == 'binomial' and total > 0 and np.all(mu <= total):
        return binom.sf(first_bad-1, total, mu/total)
    raise ValueError('Invalid distribution')


def conditional_samples(span, loop_span, *, compliance=.05, nmax=22,
                        per_batch=4096, seeds=(1761, 2761, 3761, 4761)):
    _positive(loop_span, 'loop_span'); _positive(span, 'span')
    if loop_span >= span or per_batch < 2 or nmax < 1:
        raise ValueError('Need loop_span < span and nontrivial sampling')
    means, seconds = [], []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        all_a = rng.uniform(0., span-loop_span, size=(per_batch, nmax))
        row, row2 = [np.sqrt(span)], [span]
        for n in range(1, nmax+1):
            a = all_a[:, :n]; r = effective_length(span, a, a+loop_span, compliance)
            row.append(float(np.sqrt(r).mean())); row2.append(float(r.mean()))
        means.append(row); seconds.append(row2)
    return np.array(means), np.array(seconds)
