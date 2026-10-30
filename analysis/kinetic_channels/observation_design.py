"""Pulse/release identification within the stipulated two-state binding model.

This is an exact synthetic measurement-design calculation, not a GapR assay
fit. It assumes clamped free concentration, known affinity factor a>1 and
calibrated occupancy. It is NOT an inverse formula for the evolving finite pool.
"""
from __future__ import annotations
from dataclasses import dataclass, replace
import numpy as np

@dataclass(frozen=True)
class Pulse:
    initial: float = 1/3
    affinity: float = 7.
    basal_rate: float = .045
    alpha: float = 1.
    duration: float = 4.

    def validate(self):
        vals=(self.initial,self.affinity,self.basal_rate,self.alpha,self.duration)
        if not np.isfinite(vals).all() or not 0<self.initial<1 or self.affinity<=1 or self.basal_rate<=0 or not 0<=self.alpha<=1 or self.duration<=0:
            raise ValueError('Need 0<p<1, a>1, positive rates/duration, 0<=alpha<=1')

    @property
    def biased_equilibrium(self):
        self.validate()
        return self.affinity*self.initial/(1+(self.affinity-1)*self.initial)

    @property
    def biased_rate(self):
        self.validate()
        return self.basal_rate*self.affinity**(self.alpha-1)*(1+(self.affinity-1)*self.initial)

    def values(self, times):
        t=np.asarray(times,float)
        self.validate()
        if np.any(t<0) or not np.isfinite(t).all():
            raise ValueError('Times must be finite and nonnegative')
        delta=self.biased_equilibrium-self.initial
        rise=-np.expm1(-self.biased_rate*np.minimum(t,self.duration))
        return self.initial+delta*rise*np.exp(-self.basal_rate*np.maximum(t-self.duration,0.))


def match_rising_trace(reference: Pulse, alpha: float) -> Pulse:
    """Fit the entire on-phase exactly by changing the unknown basal rate."""
    reference.validate()
    if not np.isfinite(alpha) or not 0<=alpha<=1:
        raise ValueError('alpha must be in [0,1]')
    h=reference.affinity**(alpha-1)*(1+(reference.affinity-1)*reference.initial)
    return replace(reference,alpha=float(alpha),basal_rate=reference.biased_rate/h)


def infer_alpha(initial: float, affinity: float, biased_rate: float, basal_rate: float) -> float:
    """Algebraic inference; incompatible input is rejected, never clipped."""
    Pulse(initial,affinity,basal_rate).validate()
    if not np.isfinite(biased_rate) or biased_rate<=0:
        raise ValueError('biased rate must be positive and finite')
    alpha=1+(np.log(biased_rate/basal_rate)-np.log1p((affinity-1)*initial))/np.log(affinity)
    if alpha < -1e-12 or alpha > 1+1e-12:
        raise ValueError('Measured rates are incompatible with the stipulated channel family')
    return float(alpha)


def most_separated_delay(rate1: float, rate2: float) -> float:
    """Time after pulse end maximising separation for equal initial excess.

    This optimises absolute signal difference for TWO specified noiseless
    predictions, not Fisher information or a universal experimental design.
    """
    if not np.isfinite([rate1,rate2]).all() or min(rate1,rate2)<=0 or rate1==rate2:
        raise ValueError('Need distinct positive finite rates')
    low,high=sorted((rate1,rate2))
    return float(np.log1p((high-low)/low)/(high-low))


def sensitivities(pulse: Pulse, times) -> np.ndarray:
    """Derivatives with respect to (log basal_rate, alpha), other inputs fixed."""
    t=np.atleast_1d(np.asarray(times,float))
    pulse.values(t)  # validation
    lam=pulse.biased_rate;u=np.maximum(t-pulse.duration,0.);z=np.minimum(t,pulse.duration)
    growth=-np.expm1(-lam*z);r=lam*z*np.exp(-lam*z)
    pref=(pulse.biased_equilibrium-pulse.initial)*np.exp(-pulse.basal_rate*u)
    return np.column_stack((pref*(r-pulse.basal_rate*u*growth),pref*r*np.log(pulse.affinity)))
