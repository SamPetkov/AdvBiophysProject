"""Fork-response null models and amplitude/background-free shape tests.

Original reduced-model calculations, not a fit to Harju et al. Units are kb
and min for the illustrative example. No molecular identity is assigned to
this scalar field. These functions distinguish model implications from
mechanistic identification.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np


def lengths(diffusion: float, removal: float, speed: float) -> tuple[float, float]:
    """Ahead and behind tails of one moving reaction-diffusion source."""
    if not all(np.isfinite(x) and x > 0 for x in (diffusion, removal, speed)):
        raise ValueError("D, kappa and v must be finite and positive")
    disc = np.sqrt(speed**2 + 4 * diffusion * removal)
    return 2 * diffusion / (disc + speed), (disc + speed) / (2 * removal)


def green(x, diffusion: float, removal: float, speed: float, injection: float = 1.):
    """Solution of D*s''+v*s'-k*s=-J*delta(x), vanishing at both infinities."""
    if not np.isfinite(injection) or injection < 0:
        raise ValueError("Injection must be finite and nonnegative")
    x = np.asarray(x, dtype=float)
    a, b = lengths(diffusion, removal, speed)
    disc = np.sqrt(speed**2 + 4 * diffusion * removal)
    return injection / disc * np.exp(-np.maximum(x, 0) / a + np.minimum(x, 0) / b)


def delayed_unit_profile(x, ahead: float, behind: float, lag_length: float):
    """Causal exponential mechanical filtering of the Green profile with s(0)=1.

    lag_length=v*tau. This solves -lag_length*e'+e=s. For xi<0 the
    tail is a sum of exponentials; its asymptotic length is max(behind,lag_length).
    The readout has positive gain, so it remains nonnegative.
    """
    if not all(np.isfinite(z) and z > 0 for z in (ahead, behind, lag_length)):
        raise ValueError("All lengths must be finite and positive")
    x = np.asarray(x, dtype=float)
    a, b, c = ahead, behind, lag_length
    xp, xm = np.maximum(x, 0), np.minimum(x, 0)
    front = a / (a + c) * np.exp(-xp / a)
    if np.isclose(c, b, rtol=1e-10, atol=0):
        rear = np.exp(xm / b) * (a / (a + b) - xm / b)
    else:
        rear = b / (c - b) * (np.exp(xm / c) - np.exp(xm / b))
        rear += a / (a + c) * np.exp(xm / c)
    return np.where(x >= 0, front, rear)


def remove_global_scale(relative_extension, reference_relative_extension):
    """Double ratio, exact if the reference carries only common multiplicative scaling.

    A nonzero local response in the reference is not removed correctly by this
    operation. Reference-band sensitivity must therefore be tested on real data.
    """
    e = np.asarray(relative_extension, dtype=float)
    r = np.asarray(reference_relative_extension, dtype=float)
    if np.any(~np.isfinite(e)) or np.any(~np.isfinite(r)) or np.any(1 + r <= 0):
        raise ValueError("Finite extensions and a positive reference ratio are required")
    return (1 + e) / (1 + r) - 1


def window_means(background: float, amplitude: float, decay_length: float,
                 width: float, count: int = 5, start: float = 0.):
    """Adjacent equal-width averages of B+A*exp(-x/ell), not cumulative averages."""
    if decay_length <= 0 or width <= 0 or count < 3 or start < 0:
        raise ValueError("Positive lengths, >=3 windows and nonnegative start required")
    j = np.arange(count)
    factor = decay_length / width * (-np.expm1(-width / decay_length))
    return background + amplitude * factor * np.exp(-(start + j * width) / decay_length)


def recover_length(means, width: float):
    """Eliminate unknown B and A from three adjacent window means.

    Not a noisy-data estimator: it is a noiseless identity/diagnostic. Near
    flat profiles or ratios close to 0/1 it is ill-conditioned; real-data
    fitting requires correlated errors and a held-out check.
    """
    m = np.asarray(means, dtype=float)
    if len(m) < 3 or width <= 0 or not np.all(np.isfinite(m)):
        raise ValueError("Three finite means and positive width required")
    d0, d1 = m[1] - m[0], m[2] - m[1]
    if abs(d0) <= 1e-13 * max(1., float(np.max(np.abs(m)))):
        raise ValueError("Flat/unresolved profile: no identifiable length")
    ratio = d1 / d0
    if not 0 < ratio < 1:
        raise ValueError("These noiseless means do not fit a decaying exponential")
    return float(-width / np.log(ratio))


def adjacent_from_cumulative(cumulative_means):
    """Cumulative widths w,2w,... -> adjacent width-w means, exactly."""
    c = np.asarray(cumulative_means, dtype=float)
    n = np.arange(1, len(c) + 1)
    return np.diff(np.r_[0., n * c])
