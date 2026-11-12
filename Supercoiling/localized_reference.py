"""Independent NumPy reference for prescribed material profiles.

Angles are radians, linking/writhe turns, lengths share one unit, energy is
in kBT. actual_link=None releases the global twist constraint. Positive C
is retained in that ensemble; shape-independent twist constants are omitted.
"""
import numpy as np

from closed_domain import polygon, writhe, minimum_clearance


def observe(vertices, A_edges, C_edges, theta0, actual_link, radius=.0015):
    p, edges, lengths = polygon(vertices)
    n = len(p)
    a, c, natural = [np.asarray(x, dtype=float) for x in (A_edges, C_edges, theta0)]
    if n % 4 or any(x.shape != (n,) or not np.isfinite(x).all() for x in (a, c, natural)):
        raise ValueError('One finite material value per edge and n divisible by four required')
    if np.any(a <= 0) or np.any(c <= 0) or np.max(abs(lengths-lengths.mean())) > 1e-9*lengths.mean():
        raise ValueError('Positive material coefficients and fixed equilateral bonds required')
    if actual_link is not None and (isinstance(actual_link, (bool, np.bool_)) or
                                    not np.isfinite(actual_link) or int(actual_link) != actual_link):
        raise ValueError('Use an integer actual link or None for torque relaxation')
    L = float(lengths.sum())
    if not np.isfinite(radius) or radius < 0:
        raise ValueError('Invalid radius')
    clearance = minimum_clearance(p)
    if clearance <= 2*radius+1e-12*L:
        raise ValueError('Polygon violates nonadjacent clearance')
    tangents = edges/lengths[:, None]
    # Tangent differences give an algebraically independent bending route.
    differences = tangents-np.roll(tangents, 1, axis=0)
    local = .5*(a+np.roll(a, 1))*np.sum(differences*differences, axis=1)/(lengths+np.roll(lengths, 1))
    bend = float(local.sum())
    w = writhe(p)
    S = float(np.sum(lengths/c))
    H = float(natural.sum()/(2*np.pi))
    if not np.isfinite(S) or S <= 0 or not np.isfinite(H):
        raise ValueError('Unresolved torsional compliance/reference')
    residual = 0. if actual_link is None else actual_link-w-H
    twist = 0. if actual_link is None else float(2*np.pi**2*residual**2/S)
    torque = 0. if actual_link is None else float(2*np.pi*residual/S)
    rg = float(np.sqrt(np.mean(np.sum((p-p.mean(axis=0))**2, axis=1))))
    quarter = np.linalg.norm(np.roll(p, -n//4, axis=0)-p, axis=1)
    half = np.linalg.norm(np.roll(p, -n//2, axis=0)-p, axis=1)
    return dict(scalars=np.array([w, bend+twist, bend, rg, quarter.mean()]),
                twist_energy=twist, torque_over_kbt=torque, local_bending=local,
                quarter_chords=quarter, half_chords=half, contour=L,
                compliance=S, natural_turns=H, clearance=clearance)
