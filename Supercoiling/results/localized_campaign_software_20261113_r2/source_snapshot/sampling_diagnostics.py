"""Finite-chain diagnostics for equally spaced scalar Monte Carlo observations.

The input is [independent chain, retained draw], AFTER declared warmup. Runs at
different physical parameters, replica-exchange temperatures, or meshes must
not be pooled as independent chains. The draws must include rejection holds.

Rank/folded split Rhat and bulk/tail ESS follow the definitions in Vehtari et
al. (2021), DOI 10.1214/20-BA1221. Autocorrelation ESS uses the multi-chain
variance estimate and Geyer's initial-positive, initial-monotone pair sequence.
We deliberately cap every ESS at the number of retained draws: antithetic
super-efficiency is not credited. This differs from posterior's additional
antithetic correction/cap and is documented, not advertised as identical code.

Sources (accessed 2026-11-10):
https://avehtari.github.io/rhat_ess/rhat_ess.html
https://mc-stan.org/docs/reference-manual/analysis.html
https://github.com/stan-dev/posterior/blob/master/R/convergence.R

These are diagnostics, not proofs of equilibrium, irreducibility, correct
topology, correct target measure, continuum convergence, or biological error
bars. In particular, unvisited modes can evade all these scalar checks.
"""
from __future__ import annotations

import numpy as np
from scipy.fft import next_fast_len, rfft, irfft
from scipy.special import ndtri
from scipy.stats import rankdata


def _split(chains):
    """Split each chain, dropping its single central draw if length is odd."""
    half = chains.shape[1] // 2
    return np.concatenate((chains[:, :half], chains[:, -half:]), axis=0)


def _rank_normalize(chains):
    ranks = rankdata(chains.ravel(), method="average")
    # Blom denominator S - 2*(3/8) + 1 = S + 1/4.
    return ndtri((ranks - 3.0 / 8.0) / (ranks.size + 1.0 / 4.0)).reshape(chains.shape)


def _rhat(chains):
    n = chains.shape[1]
    within = float(np.var(chains, axis=1, ddof=1).mean())
    between = float(np.var(chains.mean(axis=1), ddof=1))
    if within <= 0:
        return None
    value = np.sqrt(((n - 1.0) / n * within + between) / within)
    return float(value) if np.isfinite(value) else None


def _autocovariance(chains):
    """Biased covariance gamma[t] = sum_{i=0}^{n-t-1} y[i]y[i+t]/n.

    Zero padding to at least 2*n-1 prevents circular wraparound. Do not divide
    by n-t: the initial-sequence method here uses the biased estimator.
    """
    n = chains.shape[1]
    centered = chains - chains.mean(axis=1, keepdims=True)
    size = next_fast_len(2 * n - 1)
    spectrum = rfft(centered, n=size, axis=1)
    return irfft(spectrum * spectrum.conjugate(), n=size, axis=1)[:, :n] / n


def _ess(chains):
    """ESS and autocorrelation-time estimate for already split/transformed data."""
    m, n = chains.shape
    cov = _autocovariance(chains)
    within = float(cov[:, 0].mean() * n / (n - 1.0))
    variance = within * (n - 1.0) / n + float(np.var(chains.mean(axis=1), ddof=1))
    if not np.isfinite(variance) or variance <= 0 or within <= 0:
        return 0.0, None
    rho = 1.0 - (within - cov.mean(axis=0)) / variance
    rho[0] = 1.0
    # Paired estimates P_k = rho[2*k] + rho[2*k+1]. Truncate at first
    # nonpositive pair, then enforce a nonincreasing sequence of pairs.
    pairs = rho[: 2 * (n // 2)].reshape(-1, 2).sum(axis=1)
    nonpositive = np.flatnonzero(pairs <= 0)
    if len(nonpositive):
        pairs = pairs[: int(nonpositive[0])]
    if not len(pairs):
        # Strong antithetic samples: the explicit cap declines to credit ESS>N.
        return float(m * n), 1.0
    pairs = np.minimum.accumulate(pairs)
    tau = max(1.0, float(-1.0 + 2.0 * pairs.sum()))
    return float(m * n / tau), tau


def diagnose(chains, *, rhat_threshold=1.01, min_ess=None):
    """Return strict-JSON-serializable diagnostics for one scalar observable.

    At least two chains and 20 retained draws per chain are needed to compute
    diagnostics. The default diagnostic gate additionally requires >=4 chains,
    >=100 retained draws/chain, max(rank, folded) Rhat <=1.01, bulk/tail ESS
    >=max(400,100*chains), and no constant chain or half-chain. Warmup is never
    inferred or removed here. A user-specified ``min_ess`` changes only the ESS
    threshold, and remains recorded in the result.

    MCSE is pooled original-scale SD/sqrt(original-scale ESS), not SD divided
    by rank-normalized bulk ESS. It is an estimated sampling error conditional
    on stationarity, finite variance and an MCMC CLT. When the gate fails it
    must not be used as an equilibrium uncertainty estimate.

    Invalid/too-short arrays return an explicit failing result. NaN/Infinity
    are never returned; undefined values are None. Constants/stuck chains are
    diagnostic failures, never evidence for exact zero uncertainty.
    """
    result = {
        "status": "invalid_input", "diagnostic_pass": False,
        "chain_count": None, "draws_per_chain": None,
        "diagnostic_draw_count": None, "dropped_central_draws": None,
        "mean": None, "sd": None, "chain_means": None, "chain_sds": None,
        "rhat": None, "rhat_rank_split": None, "rhat_folded_split": None,
        "ess_bulk": None, "ess_tail": None, "ess_tail_05": None,
        "ess_tail_95": None, "ess_mean": None, "mcse_mean": None,
        "autocorrelation_time_mean": None,
        "stuck_chains": [], "stuck_split_chains": [],
        "warnings": [], "thresholds": {},
        "method": "rank/folded split Rhat; Geyer initial-positive/monotone ESS capped at retained draw count",
        "mcse_scope": "estimated numerical sampling error conditional on stationarity; not a biological error bar",
    }
    if not np.isfinite(rhat_threshold) or rhat_threshold < 1:
        raise ValueError("rhat_threshold must be finite and >=1")
    if min_ess is not None and (not np.isfinite(min_ess) or min_ess <= 0):
        raise ValueError("min_ess must be finite and positive")
    try:
        x = np.asarray(chains, dtype=float)
    except (ValueError, TypeError):
        result["warnings"].append("Input must be a rectangular numeric array.")
        return result
    if x.ndim != 2 or x.shape[0] < 2:
        result["warnings"].append("Require shape [at least two independent chains, draws].")
        return result
    m, n = x.shape
    result.update(chain_count=int(m), draws_per_chain=int(n))
    ess_threshold = float(max(400, 100 * m) if min_ess is None else min_ess)
    result["thresholds"] = {
        "rhat_max": float(rhat_threshold), "bulk_tail_ess_min": ess_threshold,
        "independent_chains_min": 4, "retained_draws_per_chain_min": 100,
    }
    if not np.isfinite(x).all():
        result["warnings"].append("Nonfinite observations are not removed or imputed.")
        return result
    if n < 20:
        result["status"] = "too_short"
        result["warnings"].append("Require at least 20 retained draws per chain for these estimates.")
        return result
    # Summary and diagnostics use the same even-sized retained set, avoiding
    # different odd-length samples for MCSE and its associated sample mean.
    split = _split(x)
    pooled = split.ravel()
    half = n // 2
    chain_used = np.concatenate((x[:, :half], x[:, -half:]), axis=1)
    result.update(
        status="diagnostic_failure", diagnostic_draw_count=int(pooled.size),
        dropped_central_draws=int(m * (n % 2)), mean=float(pooled.mean()),
        sd=float(pooled.std(ddof=1)), chain_means=chain_used.mean(axis=1).tolist(),
        chain_sds=chain_used.std(axis=1, ddof=1).tolist(),
        stuck_chains=np.flatnonzero(np.ptp(chain_used, axis=1) == 0).tolist(),
        stuck_split_chains=np.flatnonzero(np.ptp(split, axis=1) == 0).tolist(),
    )
    if n % 2:
        result["warnings"].append("One central observation per odd-length chain was dropped for splitting.")
    if result["stuck_split_chains"]:
        result["warnings"].append("At least one chain/half-chain is constant; no equilibrium precision claim is allowed.")
    rank = _rank_normalize(split)
    folded = _rank_normalize(np.abs(split - np.median(pooled)))
    r_bulk = _rhat(rank)
    r_folded = _rhat(folded)
    bulk, _ = _ess(rank)
    quantiles = np.quantile(pooled, [.05, .95])
    tail05, _ = _ess((split <= quantiles[0]).astype(float))
    tail95, _ = _ess((split <= quantiles[1]).astype(float))
    ess_mean, tau = _ess(split)
    rhat = max(r_bulk, r_folded) if r_bulk is not None and r_folded is not None else None
    result.update(
        rhat=rhat, rhat_rank_split=r_bulk, rhat_folded_split=r_folded,
        ess_bulk=bulk, ess_tail=min(tail05, tail95), ess_tail_05=tail05,
        ess_tail_95=tail95, ess_mean=ess_mean, autocorrelation_time_mean=tau,
    )
    if ess_mean > 0 and not result["stuck_split_chains"]:
        result["mcse_mean"] = float(result["sd"] / np.sqrt(ess_mean))
    if m < 4:
        result["warnings"].append("Fewer than four independent chains: exploratory diagnostics only.")
    if n < 100:
        result["warnings"].append("Fewer than 100 retained draws per chain: short-run diagnostics only.")
    if rhat is None or rhat > rhat_threshold:
        result["warnings"].append("Rank/folded split Rhat is undefined or exceeds its declared threshold.")
    if min(bulk, tail05, tail95) < ess_threshold:
        result["warnings"].append("Bulk/tail ESS is below its declared threshold.")
    passed = (m >= 4 and n >= 100 and not result["stuck_split_chains"]
              and rhat is not None and rhat <= rhat_threshold
              and min(bulk, tail05, tail95) >= ess_threshold)
    result["diagnostic_pass"] = bool(passed)
    result["status"] = "passed_scalar_diagnostics" if passed else ("stuck" if result["stuck_split_chains"] else "diagnostic_failure")
    if not passed:
        result["warnings"].append("Reported MCSE, if defined, is descriptive only until sampling diagnostics pass.")
    return result
