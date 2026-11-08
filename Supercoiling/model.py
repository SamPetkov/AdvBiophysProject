"""Finite-volume test of fork-generated torsion and an SMC pushing hypothesis.

Scientific status: MODEL HYPOTHESIS, not a topology-resolved chromosome MD.

The domain is a fixed-length, fork-comoving, *parental* DNA window. ``q`` is
excess *turn-equivalents per kb* rather than a measured linking number: a
replication fork injects a prescribed fraction of potentially generated turns.
The internal finite-volume flux is conservative and all exterior fluxes vanish.

The motor head is a moving *hypothetical* torsional permeability barrier. Its
positive local velocity field is a deliberately imposed pushing law, not a
force predicted from SMC biochemistry. GapR's positive-torsion recruitment and
enhancement of type-II topoisomerase relaxation are modeled separately.

The optional local energy minimization divides excess superhelical density
into twist and an equilibrium plectonemic/writhe PROXY. It does not calculate
3D DNA writhe, precatenanes, fork rotation, or a polymer configuration.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import exp, isfinite

import numpy as np

BP_PER_TURN = 10.5


@dataclass(frozen=True)
class Parameters:
    # Spatial and temporal discretization. A fork-comoving, nonshrinking window.
    domain_kb: float = 320.0
    n_cells: int = 80
    duration_min: float = 60.0
    dt_min: float = 0.02
    sample_every_min: float = 0.5

    # Excess turn-equivalents: a retained fraction of v*1000/10.5 turns/min.
    fork_speed_kb_min: float = 25.0
    retained_fraction: float = 0.015
    initial_sigma: float = 0.0
    diffusion_kb2_min: float = 45.0
    basal_topo_per_min: float = 0.06

    # A moving SMC head with an imposed advective push and a partial barrier.
    smc_enabled: bool = True
    smc_head_initial_kb: float = 24.0
    smc_head_speed_kb_min: float = 1.0
    smc_push_speed_kb_min: float = 5.0
    smc_push_width_kb: float = 16.0
    smc_head_permeability: float = 0.08

    # GapR binding is a bounded, fixed-reservoir surrogate, not protein accounting.
    gapr_enabled: bool = True
    gapr_max_occupancy: float = 0.8
    gapr_half_sigma: float = 0.02
    gapr_binding_hill: float = 2.0
    gapr_relaxation_min: float = 0.7
    gapr_topo_stimulation: float = 4.0

    # Signed superhelical-density proxy: sigma = sigma_twist + sigma_wr_proxy.
    # Energy is C/2*(sigma_twist-sigma_preferred)^2 + eps*w + K_w/2*w^2.
    sigma_buckle: float = 0.022
    writhe_quadratic_modulus: float = 0.25
    gapr_twist_stiffening: float = 1.0
    gapr_buckle_stiffening: float = 4.0
    gapr_preferred_overtwist: float = 0.015

    @property
    def dx_kb(self) -> float:
        return self.domain_kb / self.n_cells

    def with_changes(self, **kwargs: object) -> "Parameters":
        return replace(self, **kwargs)

    def validate(self) -> None:
        if type(self.n_cells) is not int or self.n_cells < 4:
            raise ValueError("n_cells must be an integer >=4")
        if not all(isfinite(float(x)) for x in vars(self).values()):
            raise ValueError("All numeric parameters must be finite")
        positive = (
            self.domain_kb, self.duration_min, self.dt_min,
            self.sample_every_min, self.gapr_half_sigma,
            self.gapr_binding_hill, self.gapr_relaxation_min,
        )
        if any(x <= 0 for x in positive):
            raise ValueError("Domain, steps and binding scales must be positive")
        nonnegative = (
            self.fork_speed_kb_min, self.retained_fraction,
            self.diffusion_kb2_min, self.basal_topo_per_min,
            self.smc_head_speed_kb_min, self.smc_push_speed_kb_min,
            self.smc_push_width_kb, self.gapr_max_occupancy,
            self.gapr_topo_stimulation, self.sigma_buckle,
            self.writhe_quadratic_modulus, self.gapr_twist_stiffening,
            self.gapr_buckle_stiffening, self.gapr_preferred_overtwist,
        )
        if any(x < 0 for x in nonnegative):
            raise ValueError("Rates, strengths and fractions must be nonnegative")
        if not 0 <= self.retained_fraction <= 1:
            raise ValueError("Retained fraction must be <=1")
        if not 0 <= self.smc_head_permeability <= 1:
            raise ValueError("Head permeability must be in [0,1]")
        if self.gapr_max_occupancy > 1:
            raise ValueError("Max occupancy must be <=1")
        if self.smc_enabled and not (
            self.dx_kb < self.smc_head_initial_kb
            and self.smc_head_initial_kb + self.duration_min * self.smc_head_speed_kb_min
            < self.domain_kb - self.dx_kb
        ):
            raise ValueError("SMC head must stay strictly inside the modeled window")
        for extent in (self.duration_min, self.sample_every_min):
            ratio = extent / self.dt_min
            if abs(ratio - round(ratio)) > 1e-8:
                raise ValueError("Duration and sampling interval must be integer dt multiples")
        if self.duration_min / self.sample_every_min < 1:
            raise ValueError("Need at least two recorded time points")
        steps_per_sample = self.sample_every_min / self.dt_min
        if abs(steps_per_sample - round(steps_per_sample)) > 1e-8:
            raise ValueError("Sampling interval must be an integer dt multiple")
        if round(self.duration_min / self.dt_min) % round(steps_per_sample):
            raise ValueError("Sampling interval must divide the total duration")
        # Sufficient monotonicity condition for explicit diffusion+upwind push.
        loss_rate = 2*self.diffusion_kb2_min/self.dx_kb**2
        loss_rate += (self.smc_push_speed_kb_min if self.smc_enabled else 0)/self.dx_kb
        if loss_rate > 0 and self.dt_min * loss_rate > 1 + 1e-12:
            raise ValueError("Explicit flux timestep violates the conservative CFL bound")


def fork_input_turns_per_min(p: Parameters) -> float:
    """Single-fork excess-turn source, with retained fraction clearly exposed."""
    return p.retained_fraction * p.fork_speed_kb_min * 1000 / BP_PER_TURN


def sigma_from_turn_density(q_turns_per_kb: np.ndarray, p: Parameters) -> np.ndarray:
    return np.asarray(q_turns_per_kb) * BP_PER_TURN / 1000


def binding_equilibrium(sigma: np.ndarray, p: Parameters) -> np.ndarray:
    """Phenomenological positive-sigma response (Hill exponent NOT calibrated)."""
    s = np.maximum(0., np.asarray(sigma, dtype=float))
    z = np.power(s / p.gapr_half_sigma, p.gapr_binding_hill)
    return p.gapr_max_occupancy * z / (1. + z)


def plectoneme_proxy(
    sigma: np.ndarray, occupancy: np.ndarray, p: Parameters
) -> tuple[np.ndarray, np.ndarray]:
    """Minimize a local convex *surrogate* twist/writhe free energy.

    Let w>=0 denote positive excess superhelicity allocated to plectonemes.
    C>0, K>=0 and eps>=0; E=C/2*(sigma-w-sigma_pref)^2
    +eps*w+K/2*w^2. The minimizer is exact for this specified energy.
    Negative sigma remains in twist rather than a negative-plectoneme branch.
    """
    sigma = np.asarray(sigma, dtype=float)
    occupancy = np.asarray(occupancy, dtype=float)
    if sigma.shape != occupancy.shape or np.any((occupancy < 0) | (occupancy > 1)):
        raise ValueError("Sigma and physical occupancy must have matching shapes")
    modulus = 1. + p.gapr_twist_stiffening * occupancy
    penalty = p.sigma_buckle * (1. + p.gapr_buckle_stiffening * occupancy)
    preferred = p.gapr_preferred_overtwist * occupancy
    writhe = np.maximum(0., (modulus * (sigma - preferred) - penalty) /
                        (modulus + p.writhe_quadratic_modulus))
    return sigma - writhe, writhe


def head_position(t_min: float, p: Parameters) -> float:
    if not p.smc_enabled:
        return float("nan")
    return p.smc_head_initial_kb + p.smc_head_speed_kb_min*t_min


def face_flux(q: np.ndarray, t_mid: float, p: Parameters,
              *, head_override_kb: float | None = None) -> np.ndarray:
    """Flux in turns/min at N+1 faces; zero external fluxes by construction.

    The motor's upwind motion transports turns, never creates them. Its moving
    barrier attenuates *both* diffusion and advection across the nearest face.
    """
    n = p.n_cells
    q = np.asarray(q, dtype=float)
    if q.shape != (n,):
        raise ValueError("q must contain exactly n_cells densities")
    f = np.zeros(n+1, dtype=float)
    gradient_flux = -p.diffusion_kb2_min*(q[1:] - q[:-1])/p.dx_kb
    if not p.smc_enabled:
        f[1:-1] = gradient_flux
        return f

    xface = p.dx_kb*np.arange(1, n)
    head = (head_position(t_mid, p) if head_override_kb is None
            else head_override_kb)
    # Imposed sweep speed on the upstream side of the moving head.
    delta = head - xface
    velocity = np.zeros_like(delta)
    active = (delta > 0) & (delta <= p.smc_push_width_kb)
    velocity[active] = p.smc_push_speed_kb_min
    # velocity>=0 -> upstream cell is left of face, giving a monotone flux.
    f[1:-1] = gradient_flux + velocity*q[:-1]
    gate = int(np.clip(np.rint(head/p.dx_kb), 1, n-1))
    f[gate] *= p.smc_head_permeability
    return f


@dataclass(frozen=True)
class Trajectory:
    time_min: np.ndarray
    x_kb: np.ndarray
    sigma: np.ndarray
    occupancy: np.ndarray
    twist_proxy: np.ndarray
    writhe_proxy: np.ndarray
    smc_head_kb: np.ndarray
    stored_turns: np.ndarray
    generated_turns: np.ndarray
    topo_removed_turns: np.ndarray
    ledger_error_turns: np.ndarray


@dataclass(frozen=True)
class HeadPath:
    """Optional tracked head distances from a genuine 1D extruder trajectory.

    Positions are *fork-relative kb* in the parent's unreplicated direction.
    Do not confuse with raw genome bead indices or arbitrary SMC identities.
    """
    time_min: np.ndarray
    head_kb: np.ndarray

    def validate(self, p: Parameters) -> None:
        t=np.asarray(self.time_min,dtype=float)
        h=np.asarray(self.head_kb,dtype=float)
        if not p.smc_enabled:
            raise ValueError("An external head path requires smc_enabled=True")
        if t.ndim!=1 or h.shape!=t.shape or len(t)<2 or (
                not np.isfinite(t).all() or not np.isfinite(h).all() or
                np.any(np.diff(t)<=0) or t[0]>0 or t[-1]<p.duration_min):
            raise ValueError("Path must cover [0,duration] with increasing finite times")
        if np.any((h<=p.dx_kb)|(h>=p.domain_kb-p.dx_kb)):
            raise ValueError("Head left the interior of the fork-comoving window")

    def at(self, t_min: float) -> float:
        return float(np.interp(t_min,self.time_min,self.head_kb))


def simulate(p: Parameters, *, head_path: HeadPath | None = None) -> Trajectory:
    p.validate()
    if head_path is not None:
        head_path.validate(p)
    nsteps = round(p.duration_min / p.dt_min)
    record_period = round(p.sample_every_min / p.dt_min)
    samples = nsteps//record_period + 1
    x = (np.arange(p.n_cells) + .5)*p.dx_kb
    q = np.full(p.n_cells, p.initial_sigma*1000/BP_PER_TURN, dtype=float)
    occupancy = (binding_equilibrium(sigma_from_turn_density(q, p), p)
                 if p.gapr_enabled else np.zeros(p.n_cells))
    starting_turns = float(np.sum(q)*p.dx_kb)
    generated = 0.
    removed = 0.
    times = np.empty(samples)
    sigma_history = np.empty((samples, p.n_cells))
    occupancy_history = np.empty_like(sigma_history)
    twist_history = np.empty_like(sigma_history)
    writhe_history = np.empty_like(sigma_history)
    heads = np.empty(samples)
    stored_history = np.empty(samples)
    generated_history = np.empty(samples)
    removed_history = np.empty(samples)
    balance_history = np.empty(samples)

    def record(k: int, t: float) -> None:
        sigma = sigma_from_turn_density(q, p)
        twist, writhe = plectoneme_proxy(sigma, occupancy, p)
        store = float(np.sum(q)*p.dx_kb)
        times[k] = t
        sigma_history[k] = sigma
        occupancy_history[k] = occupancy
        twist_history[k] = twist
        writhe_history[k] = writhe
        heads[k] = (head_path.at(t) if head_path is not None
                    else head_position(t, p))
        stored_history[k] = store
        generated_history[k] = generated
        removed_history[k] = removed
        balance_history[k] = store + removed - generated - starting_turns

    record(0, 0.)
    source_turns_per_min = fork_input_turns_per_min(p)
    sample = 1
    for step in range(1, nsteps+1):
        t = (step-.5)*p.dt_min
        # Finite-volume flux (transport-only integral telescopes exactly).
        flux = face_flux(q, t, p, head_override_kb=(
            head_path.at(t) if head_path is not None else None))
        q_transport = q - (p.dt_min/p.dx_kb)*(flux[1:]-flux[:-1])
        added = p.dt_min*source_turns_per_min
        q_transport[0] += added / p.dx_kb
        generated += added
        if p.initial_sigma >= 0 and np.min(q_transport) < -1e-9:
            raise ArithmeticError("CFL/positivity failure in transport update")

        if p.gapr_enabled:
            theta_eq = binding_equilibrium(sigma_from_turn_density(q_transport,p),p)
            relax = -np.expm1(-p.dt_min/p.gapr_relaxation_min)
            occupancy = occupancy + relax*(theta_eq - occupancy)
        rate = p.basal_topo_per_min * (1+p.gapr_topo_stimulation*occupancy)
        decay = -np.expm1(-rate*p.dt_min)
        sink = q_transport*decay
        removed += float(p.dx_kb*np.sum(sink))
        q = q_transport-sink
        if step % record_period == 0:
            record(sample, step*p.dt_min)
            sample += 1
    if sample != samples:
        raise AssertionError("Incorrect number of trajectory snapshots")
    return Trajectory(times,x,sigma_history,occupancy_history,twist_history,
                      writhe_history,heads,stored_history,generated_history,
                      removed_history,balance_history)
