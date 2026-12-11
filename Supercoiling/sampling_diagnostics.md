# Scalar sampling diagnostics

`sampling_diagnostics.diagnose(chains)` takes a rectangular array of shape
`[independent_chain, retained_draw]`. The caller removes its declared warmup
and supplies equally spaced observations, including repeated states after
rejected moves. Each call concerns one observable at one physical parameter
set and mesh. Replica-exchange temperature slots are not independent chains.

```python
from sampling_diagnostics import diagnose
report = diagnose(writhe_after_warmup)
```

All values are strict JSON compatible. Undefined values are `None`, never
NaN/Infinity. A malformed/nonfinite array fails explicitly. At least two
chains and 20 retained draws per chain are required to calculate diagnostics;
shorter inputs receive `status="too_short"`. A constant chain or half-chain
sets `status="stuck"` and suppresses an equilibrium-precision interpretation.

## Estimators

Each chain is split into early/late halves. With odd length, only its single
central observation is dropped; summary means and MCSE use that same retained
set. Pooled average ranks handle ties. For rank `r` among `S` observations,
the normal score is `Phi_inverse((r-3/8)/(S+1/4))`. The denominator follows
the Blom transform in the primary `posterior` implementation; some earlier
Stan documentation printed the wrong sign on the quarter.

For split-chain length `n`, let `W` be the average within-chain unbiased
variance and `Vplus=(n-1)*W/n+var(chain_means)`. Rhat is
`sqrt(Vplus/W)`. The reported `rhat` is the larger of the rank-normalized
split result and the result after folding absolute deviations about the
pooled median. Folding diagnoses scale disagreement that ordinary location
Rhat can miss.

Autocovariances use zero-padded FFT and the biased divisor `n` at every lag.
The pooled lag estimate is `rho_t=1-(W-mean(gamma_t))/Vplus`, with `rho_0=1`.
Pairs `P_k=rho_(2k)+rho_(2k+1)` are truncated at the first nonpositive pair
and replaced by their running minimum. The integrated autocorrelation time
estimate is `tau=max(1,-1+2*sum(P_k))`, so ESS is `S/tau`. This explicitly
declines to credit antithetic ESS greater than the number of saved draws.
It implements the initial-positive/initial-monotone estimator rather than
copying `posterior`'s additional antithetic correction. The cap is not a
mathematical lower bound on the unknown true ESS.

- `ess_bulk` uses normal scores of pooled ranks.
- `ess_tail` is the smaller ESS of indicators below the empirical 5th and
  95th percentiles.
- `ess_mean` uses the original observable; `mcse_mean=sd/sqrt(ess_mean)`.
  Rank-normalized bulk ESS is not substituted into the original-scale MCSE.

Default `diagnostic_pass` requires four independent chains, at least 100
retained draws/chain, `rhat<=1.01`, bulk and tail ESS at least
`max(400,100*number_of_chains)`, and no constant half-chain. These are
declared numerical screening criteria. `rhat_threshold` and `min_ess` are
optional arguments, and actual thresholds are recorded in the report.

An MCSE estimate assumes stationarity, finite variance and a suitable Markov
chain central limit theorem. It remains descriptive when the gate fails.
Even a passing result does not establish exploration of unvisited modes,
irreducibility, the intended Boltzmann measure, knot-sector completeness,
mesh independence or a biological confidence interval. Geometry, proposal
reversibility, independent starts and refinement remain separate checks.

## Validation

The deterministic tests include independent normal draws, an analytically
known AR(1) long-run variance, antithetic chains, a displaced chain, chains
with identical means but different scales, common drift, stuck half-chains,
NaN/Infinity, odd-length splitting, affine transformations, and an independent
direct summation check of all FFT autocovariance lags. They run with runtime
warnings promoted to errors:

```bash
OPENBLAS_NUM_THREADS=1 python -W error::RuntimeWarning -m unittest discover -s Supercoiling -p test_sampling_diagnostics.py -v
```

Primary references inspected on 10 November 2026:

1. Vehtari, Gelman, Simpson, Carpenter and Buerkner (2021),
   [Rank-Normalization, Folding, and Localization](https://doi.org/10.1214/20-BA1221),
   with the [authors' online numerical appendix](https://avehtari.github.io/rhat_ess/rhat_ess.html).
2. [Stan Reference Manual: posterior analysis](https://mc-stan.org/docs/reference-manual/analysis.html).
3. [Stan posterior primary implementation](https://github.com/stan-dev/posterior/blob/master/R/convergence.R),
   inspected for the corrected rank transform and covariance conventions.

The implementation here is written from these mathematical definitions;
no third-party code is vendored.
