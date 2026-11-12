"""Rotation-invariant adjacent-chord observables; no simulation kernel changes.

The isotropic counterfactual preserves each pair's lengths. It is not a
realizable closed-ring ensemble and does not remove length correlations.
"""
from __future__ import annotations

import numpy as np

FIELDS = ['half_chord', 'orientation_null', 'paired_difference',
          'adjacent_dot', 'quarter_chord']
UNITS = ['L', 'L', 'L', 'L^2', 'L']


def isotropic_distance_mean(a, b):
    """E||R1+R2|| for fixed lengths and a uniform relative cosine in 3D.

    The normalized sphere measure gives dc/2. Integrating the Euclidean
    norm yields M + m^2/(3M), including the continuous zero-length limits.
    The evaluation order below avoids squaring very small/large lengths.
    """
    a, b = np.broadcast_arrays(np.asarray(a, dtype=float), np.asarray(b, dtype=float))
    if not np.isfinite(a).all() or not np.isfinite(b).all() or np.any(a < 0) or np.any(b < 0):
        raise ValueError('Lengths must be finite and nonnegative')
    large, small = np.maximum(a, b), np.minimum(a, b)
    ratio = np.divide(small, large, out=np.zeros_like(large), where=large > 0)
    return large + small * ratio / 3


def frame_observables(frames):
    """Return one row per polygon, averaging all cyclic origins within it.

    Only numerical shape/indexing is checked here. Physical support is
    authenticated and checked separately by the analysis driver.
    """
    p = np.asarray(frames, dtype=float)
    if p.ndim != 3 or p.shape[2] != 3 or p.shape[1] < 4 or p.shape[1] % 4 or not np.isfinite(p).all():
        raise ValueError('Expected finite [frame, n, 3] polygons, n divisible by four')
    q = p.shape[1] // 4
    middle = np.roll(p, -q, axis=1)
    end = np.roll(p, -2*q, axis=1)
    first, second = middle-p, end-middle
    a, b = np.linalg.norm(first, axis=2), np.linalg.norm(second, axis=2)
    actual = np.linalg.norm(end-p, axis=2).mean(axis=1)
    null = isotropic_distance_mean(a, b).mean(axis=1)
    dot = np.sum(first*second, axis=2).mean(axis=1)
    return np.column_stack([actual, null, actual-null, dot, a.mean(axis=1)])


def closed_gaussian_reference(increment_variance=1.0):
    """Exact four-increment Gaussian bridge, a separate non-steric model.

    Start with Z_i ~ N(0, variance I_3) and set Y_i=Z_i-mean_j Z_j.
    The covariance returned is for one Cartesian component. Independently
    sampling increments from the same marginal also changes length-pair
    correlations; its sqrt(2) ratio is not the joint-length-preserving null.
    """
    variance = float(increment_variance)
    if not np.isfinite(variance) or variance <= 0:
        raise ValueError('Increment variance must be finite and positive')
    covariance = variance * (np.eye(4)-np.ones((4, 4))/4)
    prefactor = 2*np.sqrt(2/np.pi)
    return dict(component_covariance=covariance.tolist(),
                adjacent_component_correlation=-1/3,
                quarter_mean=prefactor*np.sqrt(3*variance/4),
                half_mean=prefactor*np.sqrt(variance),
                half_to_quarter_ratio=np.sqrt(4/3),
                independent_gaussian_ratio=np.sqrt(2),
                units='variance has length^2 units; means have length units',
                limitation='The independent-Gaussian comparator is not the joint-length-preserving orientation null.')
