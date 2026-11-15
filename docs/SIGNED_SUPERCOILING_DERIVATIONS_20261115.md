# Sign symmetry, cancellation and a cyclic material-registration kernel

15 November 2026. Analytical work under the
[approved bounded brief](NUMERICAL_MATH_APPROVAL_20261115.md). The statements
below concern declared equilibrium measures; none proves equilibration of
the recorded chains or validates a chromosome mechanism.

## 1. Reflection theorem for the closed rod

Let D be a measurable set of closed equilateral labelled polygons modulo
translations, with positive finite reference measure mu. Assume D and mu
are invariant under M=diag(1,1,-1). The fixed material coefficients A_i,C_i>0
and theta0_i are prescribed, with H=sum(theta0_i)/(2*pi) and
S=sum(ell_i/C_i). Let W(x) be Gauss writhe, and

    U_N(x)=B(x)+K*(N-H-W(x))^2,  K=2*pi^2/S.

All energies are in kBT. Lengths and persistences share a length unit;
N,H,W are turns and S is dimensionless. Assume the normalized partition
functions exist. Set N'=2H-N whenever both linking values are admissible.
Then

    W(Mx)=-W(x), B(Mx)=B(x), S(Mx)=S(x),
    N'-H-W(Mx)=-(N-H-W(x)),
    U_(N')(Mx)=U_N(x), Z_(N')=Z_N.

The first equality follows from the orientation reversal in the scalar triple
product in the Gauss integral; distances and tangent dot products are
unchanged. Change variables y=Mx in the partition integral. Consequently,
for every integrable observable a,

    E_(N')[a]=E_N[a o M].

Every fixed-material Euclidean chord and Rg is even under M, so its expectation
is identical at N and N'. Writhe is odd. The dimensionless torque
tau/kBT=2*pi*(N-H-W)/S has opposite expectation at the paired targets.
At H=0, these are the +N and -N targets. This is a statement about excess
linking, not a reversal of the intrinsic B-DNA helix.

For nonzero H, symmetry is about H, not about zero bare-reference linking.
If actual N must be integer, N' must also be integer: arbitrary H does not
guarantee a partner within that discrete family. Preferred-turn shifts at
fixed actual N differ from topoisomerase-driven changes of actual linking.

### Measure and component qualifications

One precise symmetric closure construction begins with product sphere
measure on bond directions and conditions on |sum_i ell*v_i|<epsilon.
For equal bonds, each conditioned measure is invariant under common
orthogonal transformations and cyclic permutations. The product of spheres
is compact, so weak subsequential limits exist as epsilon tends to zero;
each is supported on exact closure and inherits those continuous symmetries.
This argument does not require, or prove, uniqueness of the limiting measure.
Restricting any such measure to a positive-measure invariant D preserves
invariance. It is not a claim of uniform Cartesian constraint-surface measure.

For the continuous admissible component containing a planar circle in z=0,
M fixes the starting circle. Reflecting an admissible continuous path from
that circle to x gives one to Mx; bond lengths, clearances and closure are
preserved pointwise along the path. Thus that component is reflection
invariant. This does not establish that the implemented discrete proposals
reach the whole continuous component or leave the proposed measure invariant.
If the actual reachable support is smaller and not symmetric, the theorem
cannot be applied to it without another argument.

**Consequence:** negative-link simulations in this achiral H=0 equilibrium
model cannot supply an independent sign-dependent mean-distance mechanism
when these measure/support assumptions hold. They can be useful numerical
checks, but not evidence of microscopic positive/negative asymmetry. Neither
symmetry nor the quadratic torsional penalty implies that a particular local
chord decreases monotonically with |N|.

## 2. Cancellation theorem with its monotonicity assumption

Fix one material, contour, force and boundary ensemble. Suppose a scalar
extension has the form z(n)=f(|n|), where n=N-H, and f is nonincreasing on
[0,infinity). Let the initial excess be n0=-a with a>0 and add delta>=0 turns.
Then |n0+delta|=|delta-a|. Hence

    0 <= delta <= 2a  implies z(n0+delta) >= z(n0),
    delta >= 2a       implies z(n0+delta) <= z(n0).

If f is strictly decreasing between the compared radii, both inequalities
are strict except at delta=0,2a. Otherwise equality can occur inside these
intervals or beyond them. The extension is maximized at delta=a. In
particular, the positive increment needed to return to the baseline's
absolute excess is 2a, not a. These are inequalities for this response law;
they do not prescribe a fork's turn injection or daughter partition.

### Verification for the existing two-phase approximation

Write the free energy per length at force F as the minimum over stretched
fraction x in [0,1] of

    phi(x)=-x*g + Omega^2/[2*(x/a_s+(1-x)/b_p)],
    Omega=2*pi*n/L,  g>0, a_s>b_p>0.

Here a_s and b_p have units pN nm^2; g is pN. With the existing force-independent
b_p, g'>0 and a_s'>0. On the stretched branch,

    z/L = g' - (a_s'/2)*Omega^2.

It is even and nonincreasing in |n|. In coexistence, the positive constants
Omega_s<Omega_p give

    x=(Omega_p-|Omega|)/(Omega_p-Omega_s),
    z/L=x*[g'-(a_s'/2)*Omega_s^2].

The bracket is positive under the code's validity condition, so this branch
decreases linearly in |n|. The pure plectoneme branch sets z=0. The branches
join continuously. Thus the cancellation inequalities hold for this
approximation, but the zero-extension plateau prevents a universal strict
recompaction statement. Missing melting, end-loop and finite-length physics
limit the approximation. The same monotonicity has not been proved for the
closed rod's local chord or for Harju's genomic observable.

Changing H, A, C, L or F between the compared states changes this argument's
fixed response law; calculate that separate comparison rather than invoking
the cancellation inequality unchanged. A moving fork changes available
duplex lengths and references, and can produce inter-daughter precatenation.
Those require a joint topology ledger, not two independently chosen delta's.

## 3. Cyclic shifts: target preservation and estimator

On n-edge polygons define T_k(x)_i=x_(i+k mod n), with a common recentering
if a translation gauge is used. **Keep the material arrays fixed.** These maps
form the finite cyclic group. They preserve closure, equilateral bonds,
nonadjacency and hard clearance. Their coordinate action is a permutation
with absolute Jacobian one, but the required conditioned-measure invariance
is the separate property discussed above, not inferred from that Jacobian alone.

For the continuous circle component, applying T_k to any admissible path
from circle c to x gives a path from T_k c to T_k x. A proper rigid rotation
about the circle's axis continuously joins c to T_k c. Concatenation therefore
proves component invariance. As above, invariance of a smaller discrete
reachable class is a separate, unproved question.

Assume the target pi(dx) is proportional to exp[-U(x)]*mu(dx) on an invariant
support. Propose k with state-independent q(k), then T_k x. Its inverse is
T_(-k), and Metropolis-Hastings accepts with

    alpha(x,k)=min(1, exp[U(x)-U(T_k x)]*q(-k)/q(k)).

Paired proposal fluxes satisfy detailed balance by taking the minimum of
exp[-U(x)]*q(k) and exp[-U(T_k x)]*q(-k). This proof also handles stabilizers
by pairing proposal labels; uniform k including zero is sufficient. A
state-dependent shift selection would need its own reverse probability.

In the present equilateral target W and S are invariant and H is fixed, so
only bending energy changes. A homogeneous control has unit acceptance;
a patched control generally does not. With b_j=(1-t_(j-1).t_j)/ellbar_j,

    B(T_k x)=sum_i [(A_(i-1)+A_i)/2]*b_(i+k).

The quarter-chord profile likewise shifts by k. Moving the material patch
with the geometry would remove the intended material-registration move.

For an integrable observable a define the finite-orbit conditional estimator

    R a(x)=sum_k exp[-U(T_k x)]*a(T_k x) / sum_k exp[-U(T_k x)].

To prove preservation, its denominator D(x) and R a are orbit invariant.
Average the integral of exp[-U(x)]*a(x) over the n measure-preserving group
maps, and do the same for exp[-U(x)]*R a(x). Their integrands both become
D(x)*R a(x)/n. Thus E_pi[R a]=E_pi[a]. More generally the same identity
holds multiplied by every bounded orbit-invariant function, identifying
R a as conditional expectation onto the invariant sigma-algebra. Conditional
Jensen yields Var_pi(R a)<=Var_pi(a) for square-integrable a.

This marginal-variance inequality alone says nothing universal about
integrated autocorrelation or Markov-chain asymptotic variance. Rg and W are
orbit invariant, so their values and estimators do not improve directly.
No new kernel is integrated, no sampling efficiency gain is claimed, and
the old convergence gates cannot be replaced retrospectively.
