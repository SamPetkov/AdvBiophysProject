# Optional discrete-bending calibration: free open-chain control

Prepared 10 November 2026. This note and the optional module
[`Supercoiling/discrete_bending.py`](../Supercoiling/discrete_bending.py)
do not alter any frozen Hamiltonian, experiment receipt or Monte Carlo run.

## Exact statement and intended angular measure

For an equilateral **free open chain** with unit bond directions `t_i`,
bond length `a`, and energy

\[
E/k_BT=\kappa\sum_i(1-t_i\cdot t_{i+1}),\qquad\kappa=A/a,
\]

take the configuration measure to be `product dOmega(t_i)`, the product of
uniform sphere-area measures. For the relative angle this means
`sin(theta) dtheta dphi`, or `dx dphi` with `x=cos(theta)`. Uniform `dtheta`
would define a different model. No force, self-avoidance, ring closure,
fixed-link constraint or torsional energy is present in this exact control.

The normalized one-step kernel is proportional to `exp(kappa*x)` and

\[
Z_1=2\pi\int_{-1}^1e^{\kappa x}\,dx
    =4\pi\sinh\kappa/\kappa,\qquad
c=\langle x\rangle=\partial_\kappa\log Z_1
    =\coth\kappa-1/\kappa.
\]

Rotational symmetry gives `E[t_(i+1)|t_i]=c*t_i`. Iteration therefore gives
`E[t_i dot t_(i+m)]=c^m`. Matching this to `exp(-m*a/Lp)` defines the
**exponential tangent-decay convention**

\[
L_{p,\rm eff}=-a/\log c.
\]

This is not the integrated-correlation or half-Kuhn-length convention;
finite-discretisation definitions differ even though their continuum limits
agree. Since `dc/dkappa=Var(x)>0`, inversion is unique for any finite positive
target that is representable numerically. At zero coupling distinct bonds
are independent, so the exponential decay length is zero.

For large coupling,

\[
L_{p,\rm eff}/a=\kappa-\tfrac12-\frac1{12\kappa}
               -\frac1{24\kappa^2}+O(\kappa^{-3}).
\]

Thus simply setting `kappa=Lp/a` understates the desired open-chain decay
length at finite `a`. A corrected coupling solves
`coth(kappa_star)−1/kappa_star=exp(−a/Lp_target)`; the optional module does
this without changing the existing model defaults.

## Values relevant to the current meshes

Set total contour `L=1`, hence `a=1/n`. All persistence lengths and `A`
values below are in units of `L`. Numbers are numerical-control parameters,
not measurements of GapR or the chromosome.

| Intended open-chain Lp/L | n | Existing kappa=A/a | Existing effective Lp/L | Corrected kappa | Corrected A/L=a*kappa | Coupling increase |
|---:|---:|---:|---:|---:|---:|---:|
| 0.100 | 48 | 4.800 | 0.0892434830 | 5.3159842523 | 0.1107496719 | 10.7497% |
| 0.100 | 96 | 9.600 | 0.0946962078 | 10.1086786472 | 0.1052987359 | 5.29874% |
| 0.175 | 48 | 8.400 | 0.1643634861 | 8.9099153969 | 0.1856232374 | 6.07042% |
| 0.175 | 96 | 16.800 | 0.1697383984 | 17.3049600246 | 0.1802600003 | 3.00571% |

These values independently confirm the reported 0.1-baseline open-chain
calibration difference. They do **not** prove that this difference is the
sole, or even dominant, cause of the observed constrained-ring mesh drift.

## Stable implementation and verification

The standalone module exports:

- `tangent_correlation(kappa)`;
- `effective_persistence_length(bond_length, kappa)`;
- `coupling_for_persistence_length(bond_length, persistence_length)`.

It uses the small-coupling Langevin series, an accurate logarithmic deficit
at large coupling, `expm1` for inverse targets close to one, an
inverse-Langevin series for very small correlations, and bracketed monotone
inversion otherwise. In the stiff branch, `1/(1−exp(−a/Lp))` is an upper
bound because `coth(kappa)>1`. Invalid inputs and unrepresentable positive
inverse targets fail explicitly. All functions use scalar floating-point
arithmetic and a common length unit; no SciPy dependency is required.

Run the independent tests from the repository root:

```sh
python -m unittest discover -s Supercoiling -p test_discrete_bending.py -v
```

The six tests pass. They include sphere-area angular quadrature, two-step
angular/azimuthal transfer integration, weak/stiff limits, inversion over 80
ratios `Lp/a=0.005...1e12` at three length scales, monotonicity and explicit
invalid/underflow cases. The asymptotic check includes a bound for its omitted
term; it does not demand exact equality from a truncated expansion.

## Scope of a future correction

Ring closure destroys the free open-chain conditional factorization. Hard
clearance, fixed linking, writhe-coupled torsion and confinement change it
further. The current ring sampler targets a sphere-measure model conditioned
on those extra constraints; the free-chain formula does not measure its
long-distance tangent decay. Renormalizing `A` by this control is a candidate
future discretisation choice, not a validated repair of the ring ensemble.

In particular it does not automatically correct finite-segment sterics,
writhe resolution, plectonemic structure, target-measure assumptions or slow
sampling. If used, declare new Hamiltonians and outputs, preserve existing
results, and test at least one further mesh with the same physical contour,
linking, thickness and material target. No such new simulation was run here.

## Primary sources and reading status

- Manghi, Destainville and Palmeri (2012), *Mesoscopic models for DNA
  stretching under force: New results and comparison with experiments*,
  European Physical Journal E 35, 110.
  [DOI 10.1140/epje/i2012-12110-2](https://doi.org/10.1140/epje/i2012-12110-2).
  [Primary publisher PDF](https://www.epj.org/images/stories/news/2012/epj_e_3-10-12.pdf)
  supplies an indexed primary passage with the tangent-difference energy,
  sphere measure, Langevin correlation and `Lp=-a/log u(kappa)` formula;
  that passage was inspected. Direct PDF retrieval returned HTTP 403.
  Bibliographic identity was checked against
  [PubMed 23099534](https://pubmed.ncbi.nlm.nih.gov/23099534/). The derivation
  above is given independently; no complete paper review is claimed.
  The [authors' primary preprint](https://arxiv.org/pdf/1207.6477) was then
  retrieved successfully; equations 1–4 and their surrounding text were
  inspected directly and confirm the measure and persistence formula.
- *Validation and Refinement of Unified Analytic Model for Flexible and
  Semiflexible Polymer Melt Entanglement*, Macromolecules 55, 3613–3626 (2022).
  [DOI 10.1021/acs.macromol.1c02597](https://doi.org/10.1021/acs.macromol.1c02597).
  [Primary publisher section](https://pubs.acs.org/doi/abs/10.1021/acs.macromol.1c02597)
  explicitly identifies the nearest-neighbour cosine with the Langevin
  function for the discrete WLC. Only that primary indexed passage was used;
  none of its melt/excluded-volume fits were transferred to this project.

Retrieval date: 10 November 2026. The open-chain calculation, numeric table
and tests are our independently reproducible derivation and computation.
