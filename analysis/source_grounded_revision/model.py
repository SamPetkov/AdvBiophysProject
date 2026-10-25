"""First-moment replication-eviction control with inherited occupancy.

Independent discretisation of Arias-Cartin et al. (2017), main pp.12-13,16.
Not the authors' Code EV2, not a chromosome-deformation simulation.
Unlimited sites; immediate uniform rebinding to every extant DNA copy;
constant synthesis doubles total protein per cell cycle. Time is in cycles.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np


@dataclass
class CycleResult:
    daughter: np.ndarray
    midcycle_density: np.ndarray
    midcycle_copies: np.ndarray
    max_ledger_error: float


def relax(b, copies, dt, supply, exchange=0.0):
    """Exact interval evolution: uniform supply and global rebinding exchange."""
    b = np.asarray(b, dtype=float)
    m = np.asarray(copies, dtype=float)
    if b.ndim != 1 or b.shape != m.shape or not np.all(np.isfinite(b)):
        raise ValueError('Finite equally sized vectors required')
    if np.any(b < 0) or np.any(m <= 0) or not np.all(np.isfinite(m)):
        raise ValueError('Nonnegative density and positive copy weights required')
    if any(not np.isfinite(x) or x < 0 for x in (dt, supply, exchange)):
        raise ValueError('Finite nonnegative time and rates required')
    mean = float(m @ b / m.sum())
    return mean + supply * dt / m.sum() + (b - mean) * np.exp(-exchange * dt)


def cycle(birth, exchange=0.0, snapshot=0.6):
    """Replicate one arm during t=0.3..0.9; inherit one expected daughter.

    A bin event evicts its proteins, creates its second copy, then distributes
    the evicted pool uniformly over all extant copies. Bin-midpoint event times
    converge as bin count increases. Division halves molecule number, not
    per-copy density. Initial total sets the synthesis rate over a unit cycle.
    """
    b = np.asarray(birth, dtype=float).copy()
    if b.ndim != 1 or len(b) < 4 or np.any(b < 0) or not np.all(np.isfinite(b)):
        raise ValueError('At least four nonnegative finite birth densities required')
    if not 0 < snapshot < 1 or exchange < 0 or not np.isfinite(exchange):
        raise ValueError('Invalid snapshot or exchange rate')
    n = len(b); m = np.ones(n); initial = float(b.sum())
    if initial <= 0:
        raise ValueError('Positive protein amount required')
    events = [(0.3 + 0.6*(i + 0.5)/n, i) for i in range(n)]
    events += [(snapshot, -1), (1., -2)]
    events.sort()
    t = 0.; error = 0.; mid = None; mid_m = None
    for next_t, i in events:
        b = relax(b, m, next_t-t, initial, exchange)
        t = next_t
        if i >= 0:
            evicted = m[i] * b[i]
            b[i] = 0.; m[i] = 2.
            b += evicted / m.sum()
        elif i == -1:
            mid = b.copy(); mid_m = m.copy()
        error = max(error, abs(float(m @ b)-initial*(1+t)))
    return CycleResult(b, mid, mid_m, error)


def series(nbins=400, generations=5, exchange=0.0, erase_history=False):
    if nbins < 4 or generations < 1:
        raise ValueError('Positive generation count and >=4 bins required')
    b = np.full(nbins, 1000./nbins)
    out = []
    for generation in range(1, generations+1):
        if erase_history:
            b[:] = b.mean()
        result = cycle(b, exchange)
        base = b.mean()
        out.append({'generation': generation, 'birth': b.copy(),
                    'mid': result.midcycle_density.copy(),
                    'copies': result.midcycle_copies.copy(),
                    'contrast': float((result.midcycle_density[int(.5*nbins):int(.6*nbins)].mean()
                                       -result.midcycle_density[int(.8*nbins):int(.9*nbins)].mean())/base),
                    'ledger_error': result.max_ledger_error})
        b = result.daughter
    return out


def long_chain_ratio(lp0, length0, lp1, length1):
    """Gaussian long-chain mean-distance limit sqrt(lp1*L1/(lp0*L0)).

    Ratios of population means are plug-in scenarios, not paired estimates or
    predictions for a confined, protein-crosslinked chromosome.
    """
    if any(not np.isfinite(x) or x <= 0 for x in (lp0, length0, lp1, length1)):
        raise ValueError('Positive finite lengths required')
    return float(np.sqrt(lp1*length1/(lp0*length0)))
