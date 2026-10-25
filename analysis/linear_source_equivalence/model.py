"""Force/rest-strain equivalence in a declared finite harmonic network.

Our analytic control, not a chromosome fit or an implementation of a cited paper.
q are small displacements about a common reference; a are preferred link shifts.
A fixed graph, linear elasticity, identical mobility/noise and boundary conditions
are essential. A 3D version uses a block incidence matrix without changing the proof.
"""
from __future__ import annotations
import numpy as np
from numpy.typing import ArrayLike


def incidence(n: int) -> np.ndarray:
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 2:
        raise ValueError('n must be an integer >= 2')
    b = np.zeros((n - 1, n))
    j = np.arange(n - 1)
    b[j, j] = -1.
    b[j, j + 1] = 1.
    return b


def operators(weights: ArrayLike, pinning: ArrayLike) -> tuple[np.ndarray, np.ndarray]:
    w = np.asarray(weights, dtype=float)
    p = np.asarray(pinning, dtype=float)
    if w.ndim != 1 or p.ndim != 1 or len(p) != len(w) + 1:
        raise ValueError('weights must have length n-1 and pinning length n')
    if not np.all(np.isfinite(w)) or not np.all(np.isfinite(p)):
        raise ValueError('parameters must be finite')
    if np.any(w <= 0) or np.any(p < 0) or not np.any(p > 0):
        raise ValueError('positive links and at least one positive anchor required')
    b = incidence(len(p))
    h = b.T @ (w[:, None] * b) + np.diag(p)
    np.linalg.cholesky(h)
    return b, h


def source(weights: ArrayLike, rest_shift: ArrayLike) -> np.ndarray:
    w = np.asarray(weights, dtype=float)
    a = np.asarray(rest_shift, dtype=float)
    if w.ndim != 1 or a.shape != w.shape or np.any(w <= 0):
        raise ValueError('matching vectors of positive weights required')
    if not np.all(np.isfinite(w)) or not np.all(np.isfinite(a)):
        raise ValueError('arguments must be finite')
    return incidence(len(w)+1).T @ (w * a)


def equilibrium(weights: ArrayLike, pinning: ArrayLike, *,
                rest_shift: ArrayLike | None = None,
                force: ArrayLike | None = None, kbt: float = 1.) -> tuple[np.ndarray, np.ndarray]:
    b, h = operators(weights, pinning)
    n = h.shape[0]
    if not np.isfinite(kbt) or kbt <= 0:
        raise ValueError('kbt must be finite and positive')
    a = np.zeros(n-1) if rest_shift is None else np.asarray(rest_shift, dtype=float)
    f = np.zeros(n) if force is None else np.asarray(force, dtype=float)
    if a.shape != (n-1,) or f.shape != (n,) or not np.all(np.isfinite(f)):
        raise ValueError('source vectors have invalid shape or values')
    rhs = source(weights, a) + f
    return np.linalg.solve(h, rhs), kbt * np.linalg.solve(h, np.eye(n))


def energy(q: ArrayLike, weights: ArrayLike, pinning: ArrayLike,
           rest_shift: ArrayLike, force: ArrayLike) -> float:
    b, _ = operators(weights, pinning)
    q = np.asarray(q, dtype=float)
    a = np.asarray(rest_shift, dtype=float)
    f = np.asarray(force, dtype=float)
    d = b @ q - a
    return float(.5 * np.dot(weights, d*d) + .5 * np.dot(pinning, q*q) - f @ q)
