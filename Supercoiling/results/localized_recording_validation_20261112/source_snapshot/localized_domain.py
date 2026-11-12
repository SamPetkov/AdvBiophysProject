"""Separate heterogeneous rod prototype using the frozen screened proposals.

The target measure is the inherited fixed-bond direction measure conditioned
on closure and the reachable noncrossing component. Materials are prescribed
and fixed in material coordinates. No binding dynamics or twist-bend coupling.
"""
import numpy as np
from numba import njit

from fast_closed_domain import _polygon, _components, _norm, _dot, _proposal, _observables

FIELDS = ['writhe', 'energy_kbt', 'bending_energy_kbt', 'rg', 'mean_chord_quarter']
PATCH_FACTOR = 1.6626188030963334


def material_profile(n, patched=False, patch_factor=PATCH_FACTOR):
    if isinstance(n, bool) or int(n) != n or n < 8 or n % 4:
        raise ValueError('Expected n>=8 divisible by four')
    if not np.isfinite(patch_factor) or patch_factor <= 0:
        raise ValueError('Patch factor must be positive')
    n = int(n)
    a = np.full(n, .1)
    if patched:
        a[:n//4] *= patch_factor
    return a, np.full(n, .2), np.zeros(n)


def _validated_material(p, A_edges, C_edges, theta0, actual_link):
    n = len(p)
    arrays = tuple(np.ascontiguousarray(x, dtype=float) for x in (A_edges, C_edges, theta0))
    if n % 4 or any(x.shape != (n,) or not np.isfinite(x).all() for x in arrays):
        raise ValueError('One finite value per edge and n divisible by four required')
    a, c, natural = arrays
    if np.any(a <= 0) or np.any(c <= 0):
        raise ValueError('Physical A and C must remain positive')
    if actual_link is not None and (isinstance(actual_link, (bool, np.bool_)) or
                                    not np.isfinite(actual_link) or int(actual_link) != actual_link):
        raise ValueError('Use integer actual linking or None for torque relaxation')
    return arrays


@njit(cache=True)
def _bending(p, a):
    n = len(p)
    lengths = np.empty(n)
    for i in range(n):
        lengths[i] = _norm(p[(i+1) % n]-p[i])
    value = 0.
    for i in range(n):
        previous = (i-1) % n
        cosine = _dot(p[i]-p[previous], p[(i+1) % n]-p[i])/(lengths[previous]*lengths[i])
        cosine = min(1., max(-1., cosine))
        vertex_a = .5*(a[previous]+a[i])
        value += vertex_a*(1.-cosine)/(.5*(lengths[previous]+lengths[i]))
    return value


@njit(cache=True)
def _twist_parameters(p, c, natural, actual_link, constrained, L):
    S = 0.
    H = 0.
    uniform = True
    for i in range(len(p)):
        S += _norm(p[(i+1) % len(p)]-p[i])/c[i]
        H += natural[i]
        uniform = uniform and c[i] == c[0]
    H /= 2*np.pi
    if not np.isfinite(S) or S <= 0 or not np.isfinite(H):
        raise ValueError('Unresolved torsional compliance/reference')
    if not constrained:
        return 0., 0., S, H
    # Same arithmetic as the frozen homogeneous kernel in its exact limit.
    factor = 2*np.pi**2*c[0]/L if uniform else 2*np.pi**2/S
    return factor, actual_link-H, S, H


def _validate_state(vertices, a, c, natural, actual_link, radius):
    p, lengths = _polygon(vertices)
    a, c, natural = _validated_material(p, a, c, natural, actual_link)
    if np.max(abs(lengths-lengths.mean())) > 1e-9*lengths.mean():
        raise ValueError('Equilateral fixed bonds required')
    if not np.isfinite(radius) or radius < 0:
        raise ValueError('Invalid radius')
    initial = _components(p, 1., True)
    if initial[3] <= 2*radius+1e-12*initial[2]:
        raise ValueError('Initial polygon violates segment clearance')
    return p, a, c, natural, initial


def chord_profiles(vertices):
    p = np.asarray(vertices, dtype=float)
    if p.ndim != 2 or p.shape[1] != 3 or len(p) < 4 or len(p) % 4 or not np.isfinite(p).all():
        raise ValueError('Expected a finite [n,3] polygon, n divisible by four')
    n = len(p)
    return dict(quarter=np.linalg.norm(np.roll(p, -n//4, axis=0)-p, axis=1),
                half=np.linalg.norm(np.roll(p, -n//2, axis=0)-p, axis=1),
                quarter_centres=((np.arange(n)+n/8) % n)/n,
                half_centres=((np.arange(n)+n/4) % n)/n)


def observe(vertices, A_edges, C_edges, theta0, actual_link, radius=.0015):
    p, a, c, natural, initial = _validate_state(vertices, A_edges, C_edges, theta0, actual_link, radius)
    wr, _, L, clearance = initial
    factor, delta, S, H = _twist_parameters(p, c, natural, 0 if actual_link is None else actual_link,
                                         actual_link is not None, L)
    bend = float(_bending(p, a))
    twist = float(factor*(delta-wr)**2)
    rg, chord = _observables(p)
    scalar = np.array([wr, bend+twist, bend, rg, chord])
    if not np.isfinite(scalar).all():
        raise ValueError('Nonfinite rod energy/observables')
    return dict(scalars=scalar, twist_energy=twist,
                torque_over_kbt=0. if actual_link is None else float(2*np.pi*(delta-wr)/S),
                contour=float(L), compliance=float(S), natural_turns=float(H),
                clearance=float(clearance), **chord_profiles(p))


@njit(cache=True, nogil=True)
def _advance_localized(p, a, c, natural, actual_link, constrained, radius,
                       starts, spans, angles, logu, stride, save_stride, max_depth):
    p = p.copy()
    wr, _, L, _ = _components(p, 1., False)
    bend = _bending(p, a)
    factor, delta, _, _ = _twist_parameters(p, c, natural, actual_link, constrained, L)
    energy = bend+factor*(delta-wr)**2
    if not np.isfinite(energy):
        raise ValueError('Nonfinite initial energy')
    draws = np.empty((len(starts)//stride, 5))
    frames = np.empty((len(starts)//save_stride, len(p), 3))
    accepted = 0
    swept_rejected = 0
    row = 0
    saved = 0
    for step in range(len(starts)):
        q, safe = _proposal(p, starts[step], spans[step], angles[step], radius, max_depth, L)
        if not safe:
            swept_rejected += 1
        else:
            trial_wr, _, _, _ = _components(q, 1., False)
            trial_bend = _bending(q, a)
            trial_energy = trial_bend+factor*(delta-trial_wr)**2
            if not np.isfinite(trial_energy):
                raise ValueError('Nonfinite trial energy')
            if logu[step] < min(0., energy-trial_energy):
                p = q
                wr = trial_wr
                bend = trial_bend
                energy = trial_energy
                accepted += 1
        if (step+1) % stride == 0:
            rg, chord = _observables(p)
            draws[row, 0] = wr
            draws[row, 1] = energy
            draws[row, 2] = bend
            draws[row, 3] = rg
            draws[row, 4] = chord
            row += 1
        if (step+1) % save_stride == 0:
            frames[saved] = p
            saved += 1
    return p, draws, frames, np.array([accepted, swept_rejected], dtype=np.int64)


def advance(vertices, A_edges, C_edges, theta0, actual_link, radius,
            starts, spans, angles, log_uniforms, record_stride=50, save_stride=1000, max_depth=6):
    p, a, c, natural, _ = _validate_state(vertices, A_edges, C_edges, theta0, actual_link, radius)
    for name, value in [('record_stride', record_stride), ('save_stride', save_stride), ('max_depth', max_depth)]:
        if isinstance(value, bool) or int(value) != value:
            raise ValueError('Expected integer '+name)
    if record_stride < 1 or save_stride < 1 or save_stride % record_stride or not 0 <= max_depth <= 12:
        raise ValueError('Invalid recording/sweep schedule')
    raw_start, raw_span = np.asarray(starts), np.asarray(spans)
    starts, spans = np.ascontiguousarray(raw_start, dtype=np.int64), np.ascontiguousarray(raw_span, dtype=np.int64)
    angles, logu = np.ascontiguousarray(angles, dtype=float), np.ascontiguousarray(log_uniforms, dtype=float)
    if any(x.ndim != 1 or len(x) != len(starts) for x in (starts, spans, angles, logu)):
        raise ValueError('Proposal arrays must be equally sized vectors')
    if (not np.array_equal(starts, raw_start) or not np.array_equal(spans, raw_span) or
        np.any(starts < 0) or np.any(starts >= len(p)) or np.any(spans < 2) or np.any(spans > len(p)-2) or
        not np.isfinite(angles).all() or np.any(abs(angles) >= np.pi) or
        not np.isfinite(logu).all() or np.any(logu > 0)):
        raise ValueError('Invalid proposal entries')
    state, draws, frames, counters = _advance_localized(
        p, a, c, natural, 0 if actual_link is None else actual_link, actual_link is not None,
        float(radius), starts, spans, angles, logu, int(record_stride), int(save_stride), int(max_depth))
    profiles = [chord_profiles(q) for q in frames]
    return dict(state=state, draws=draws, frames=frames, counters=counters,
                steps=np.arange(record_stride, len(starts)+1, record_stride, dtype=np.int64),
                frame_steps=np.arange(save_stride, len(starts)+1, save_stride, dtype=np.int64),
                quarter_chords=np.asarray([x['quarter'] for x in profiles]).reshape((-1, len(p))),
                half_chords=np.asarray([x['half'] for x in profiles]).reshape((-1, len(p))))
