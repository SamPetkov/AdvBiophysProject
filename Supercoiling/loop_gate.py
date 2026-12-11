"""Passive torsional-domain test, NOT an established bacterial SMC law.

Two fixed-length DNA domains exchange linking difference down a torque
gradient. A closed gate prevents exchange; an open one dissipates energy.
This tests a proposed torsional-boundary role separately from active motor
work, which is absent. GapR changes the domain material, never adds bridges.
Optional continuous positive-torque relaxation is a coarse catalytic
control, not a simulation of quantized type-II strand passages or gyrase's
ATP-driven negative-supercoiling setpoint.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite, pi

from scipy.optimize import brentq

try:
    from .two_phase import Material, equilibrium
except ImportError:  # Direct execution from Supercoiling/.
    from two_phase import Material, equilibrium


def _state(n: float, m: Material, force_pn: float):
    return equilibrium(n, m, force_pn)


def _validate_step(dt_min: float, mobility: float) -> None:
    if not all(isfinite(v) and v >= 0 for v in (dt_min, mobility)):
        raise ValueError("Timestep and mobility must be finite and nonnegative")


@dataclass(frozen=True)
class Exchange:
    left_turns: float
    right_turns: float
    transferred_left_to_right: float
    energy_before_pnnm: float
    energy_after_pnnm: float
    dissipation_bound_pnnm: float
    residual_turns: float


def exchange_step(
    left_turns: float,
    right_turns: float,
    left: Material,
    right: Material,
    force_pn: float,
    dt_min: float,
    mobility: float,
) -> Exchange:
    """Implicit Euler on Ndot_left=-mobility*(mu_left-mu_right).

    mu=dF/dN=2*pi*torque; mobility has units turn^2/(pN nm min).
    Strictly convex proximal minimization makes energy decrease for any dt.
    Both domains use the same fixed bare-DNA reference. All transfers are
    signed, and their sum is exactly conserved up to floating-point roundoff.
    """
    _validate_step(dt_min, mobility)
    s0 = _state(left_turns, left, force_pn)
    t0 = _state(right_turns, right, force_pn)
    before = s0.free_energy_pnnm + t0.free_energy_pnnm
    if dt_min == 0 or mobility == 0:
        return Exchange(left_turns, right_turns, 0.0, before, before, 0.0, 0.0)
    total = left_turns + right_turns
    h = dt_min * mobility
    if not isfinite(h) or not isfinite(total):
        raise ValueError("Timestep-mobility product and total turns must be finite")
    if h == 0:  # Floating-point underflow of a nonzero product.
        return Exchange(left_turns, right_turns, 0.0, before, before, 0.0, 0.0)

    def residual(x: float) -> float:
        s = _state(x, left, force_pn)
        t = _state(total-x, right, force_pn)
        return x-left_turns + h*2*pi*(s.torque_pnnm-t.torque_pnnm)

    # The unconstrained energy minimum has both signed residual linking
    # numbers of the sign of total - (shift_left+shift_right). Therefore
    # these relaxed reference points, together with the old state, bracket
    # the proximal minimum. This avoids arbitrary enormous root brackets.
    lo = min(left_turns, left.relaxed_shift_turns, total-right.relaxed_shift_turns)
    hi = max(left_turns, left.relaxed_shift_turns, total-right.relaxed_shift_turns)
    if lo == hi:
        x = lo
    else:
        x = brentq(residual, lo, hi, xtol=1e-12, rtol=1e-14)
    y = total-x
    s1, t1 = _state(x, left, force_pn), _state(y, right, force_pn)
    after = s1.free_energy_pnnm+t1.free_energy_pnnm
    transfer = left_turns-x
    return Exchange(x, y, transfer, before, after, transfer*transfer/h,
                    residual(x))


@dataclass(frozen=True)
class Relaxation:
    final_turns: float
    removed_turns: float
    energy_before_pnnm: float
    energy_after_pnnm: float
    dissipation_bound_pnnm: float
    residual_turns: float


def positive_relaxation_step(
    delta_lk_bare: float,
    material: Material,
    force_pn: float,
    dt_min: float,
    mobility: float,
) -> Relaxation:
    """Positive-stress clearance toward the protein-dependent natural Lk.

    Ndot=-mobility*max(dF/dN,0). Negative stress is deliberately untouched;
    this is not a complete TopoIV/gyrase/TopoI kinetic model. At fixed
    material the update cannot cross the shifted relaxed state.
    """
    _validate_step(dt_min, mobility)
    s0 = _state(delta_lk_bare, material, force_pn)
    if dt_min == 0 or mobility == 0 or s0.excess_turns <= 0:
        return Relaxation(delta_lk_bare, 0.0, s0.free_energy_pnnm,
                          s0.free_energy_pnnm, 0.0, 0.0)
    h = dt_min*mobility
    if not isfinite(h):
        raise ValueError("Timestep-mobility product must be finite")
    if h == 0:
        return Relaxation(delta_lk_bare, 0.0, s0.free_energy_pnnm,
                          s0.free_energy_pnnm, 0.0, 0.0)

    def residual(x: float) -> float:
        return x-delta_lk_bare+h*2*pi*_state(x, material, force_pn).torque_pnnm

    x = brentq(residual, material.relaxed_shift_turns, delta_lk_bare,
               xtol=1e-12, rtol=1e-14)
    s1 = _state(x, material, force_pn)
    removed = delta_lk_bare-x
    return Relaxation(x, removed, s0.free_energy_pnnm, s1.free_energy_pnnm,
                      removed*removed/h, residual(x))
