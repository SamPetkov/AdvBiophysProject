# What the localized comparison can establish

12 November 2026. Analytical preparation for the
[sampling brief](LOCALIZED_SAMPLING_BRIEF_20261112.md); no new physical sampling.
The identities below concern the declared rod target and a fixed readout.
They do not assert that a compaction mechanism or desired effect exists.

## Exact target and assumptions

Let x denote an admissible closed polygon, with the same material labels,
fixed bonds and geometric support for every parameter considered. Assume a
common finite nonzero reference measure mu on that support, and bounded
measurable energies/readouts. More generally, an integrable dominating
function for the required derivatives suffices. These are conditions for
differentiating the normalized target; this note does not construct or prove
uniqueness of a closure-conditioned reference measure.

Let f>=1 multiply bending persistence on the predeclared patch. Since the
edge-averaged bending convention is linear in every A_i, write exactly

```text
U_b(x;f) = U_b(x;1) + (f-1)V(x),
V(x) = A0 sum_i [(chi_(i-1)+chi_i)/2]
                 *[1-t_(i-1) dot t_i]/ellbar_i >=0.
```

Here chi_i is one on patch edges and zero otherwise; A0 and ellbar_i have
length units. Energies U_b,V are dimensionless in kBT units. Define

```text
Q(x) = 2*pi^2*(N-Wr(x)-H)^2/S,
U(x;f,eta) = U_b(x;1)+(f-1)V(x)+eta*Q(x),
Z(f,eta) = integral exp[-U(x;f,eta)] dmu(x),
<a>_(f,eta) = Z^-1 integral a(x) exp[-U(x;f,eta)] dmu(x).
```

Physical C remains positive. Eta=1 gives the declared fixed-link shape
target; eta=0 gives the torque-relaxed shape target after its global twist
constraint is released. Intermediate eta in [0,1] is a mathematical
interpolation of shape weights, not a partially nicked DNA or enzyme model.
N,H,S and V are independent of f,eta in this comparison. Shape-independent
twist normalization terms at fixed profiles do not affect these normalized
shape expectations. Fluctuating binding/material states would change this
argument and are outside scope.

The readout d(x) is an actual Euclidean quarter chord at a specified material
midpoint (units L), or a fixed linear average of those norms. It has no
explicit f/eta dependence. Norm of a mean vector and RMS distance are
different observables and cannot be substituted here.

## Derivatives and interaction

For any parameter-independent a, the quotient rule applied to the two
integrals gives

```text
partial_f <a> = -<a V>+<a><V> = -Cov(a,V),
partial_eta <a> = -Cov(a,Q).
```

Apply the second identity separately to the three expectations in Cov(d,V).
The terms collect to the centered third mixed cumulant:

```text
partial_eta partial_f <d>
 = <d V Q> - <d V><Q> - <d Q><V> - <V Q><d>
   + 2<d><V><Q>
 = <(d-<d>)(V-<V>)(Q-<Q>)> = kappa(d,V,Q).
```

Consequently, for every f in the specified parameter interval, the
predeclared interaction has the exact conditional representation

```text
Delta_fixed(f)   = <d>_(f,1)-<d>_(1,1),
Delta_relaxed(f) = <d>_(f,0)-<d>_(1,0),
I(f) = Delta_fixed(f)-Delta_relaxed(f)
     = integral_1^f du integral_0^1 deta kappa_(u,eta)(d,V,Q).
```

The cumulant has units L, since f,eta,V,Q are dimensionless. Its sign is
not fixed by V,Q>=0. Stiffness is therefore not guaranteed to compact a
chord, and a negative I is not sufficient to show actual compaction.
Reporting only mean writhe or total energy does not estimate this identity.
Only the endpoint targets are proposed for sampling; no intermediate-eta
campaign is implied by writing the integral.

One exact check is `partial_f <V>=-Var(V)<=0` at fixed eta. This concerns
the patch score V, not total bending energy, which itself depends explicitly
on f. Also I(1)=0; I is zero if Q is shape-constant. With all C_i scaled by
epsilon>0, S scales as 1/epsilon and Q as epsilon, so I tends to zero as
epsilon tends to zero under the stated domination assumptions. This is a
limit with positive coefficients, not setting physical C to zero in code.

## A sign counterexample

Consider an abstract two-state ensemble with equal reference weights, zero
bare energies and `(d/L,V,Q)=(.2,1,0)` or `(.1,2,2)`. This is an algebraic
example, not a pair of established rod conformations. If s(z)=1/(1+exp(-z)),

```text
<d>/L = .1+.1*s(f-1+2*eta).
```

For every f>1, both distance changes are positive. Since s'(z) is strictly
decreasing for z>0, integrating s' from 0 to f-1 and from 2 to f+1 gives
`0<Delta_fixed<Delta_relaxed`, hence I<0. At the prescribed f=1.6626188031,

```text
Delta_fixed/L   = +0.00539874,
Delta_relaxed/L = +0.01598484,
I/L             = -0.01058610.
```

This disproves the general inference "negative interaction implies
compaction" even though both scores are nonnegative. It does not establish
any sign for the rod experiment. A finite four-state derivative/quadrature
fixture independently checks the algebraic signs and mixed-integral formula;
its [code and numeric output](../analysis/localized_response_identity_20261112/)
are retained. Those checks are numerical evidence; the quotient-rule argument
above is the conditional analytic derivation.

## Analysis consequence

Report Delta_fixed, Delta_relaxed and I with their numerical uncertainty and
all contributing diagnostic gates. `Delta_fixed<0` means compaction in the
fixed-link rod target; `I<0` means the fixed-link change is more negative
than the relaxed change. These are different claims. Even both together do
not identify GapR, fork motion, occupancy, SMC, physical times or Harju's
joint ahead/wake and both-arm behavior. Those remain additional hypotheses
and validation obligations.
