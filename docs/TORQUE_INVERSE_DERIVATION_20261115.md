# Exact inverse branches and a torque-sign ambiguity in the tether model

15 November 2026. Analytical part of the
[approved pilot/inverse study](CYCLIC_PILOT_APPROVAL_20261115.md). This concerns
the existing two-phase force-clamped model, not a chromosome torque estimate.

Fix material, contour L and tensile force F. Let n=N-H be mechanical excess
turns relative to the prescribed preferred shift H, and Omega=2*pi*n/L.
Use the previously defined branch coefficients g(F), a_s(F), b_p, with
g>0, a_s>b_p>0, b_p independent of F. Set

    tau_b = sqrt(2*g*a_s*b_p/(a_s-b_p)),
    Omega_s = tau_b/a_s, Omega_p = tau_b/b_p,
    beta = g' - (a_s'/2)*Omega_s^2 > 0,
    z_b = L*beta, z_max = L*g'.

Here g is pN; a_s,b_p are pN nm^2; tau_b is pN nm; Omega_s,Omega_p are
nm^-1; g' is dimensionless, a_s' is nm^2 and z,L are nm. Assume the declared
validity conditions and a_s'>0. The implemented law is

    z/L = g'-(a_s'/2)*Omega^2                  if |Omega|<=Omega_s,
    z/L = beta*(Omega_p-|Omega|)/(Omega_p-Omega_s) in coexistence,
    z/L = 0                                  if |Omega|>=Omega_p.

## Enumerating the inverse without a fitted numerical optimizer

For a specified target z_star, all mechanical candidates are n=+/-b, with

    b = (L/(2*pi))*sqrt[2*(g'-z_star/L)/a_s']     for z_b<=z_star<=z_max,
    b = (L/(2*pi))*[Omega_p-(z_star/(L*beta))*(Omega_p-Omega_s)]
                                                 for 0<z_star<=z_b.

The two formulas agree at z_b. At z_max the two signs coincide at n=0 and
must be counted once. At zero extension the inverse is an interval
|n|>=L*Omega_p/(2*pi), not a unique value. Values below zero or above z_max
have no solution under this law. Classify invalid model regimes separately.

Restore N=H+n, then test the independently declared constraints, including
N>=N_initial and the finite imposed-sigma window. This ordering prevents an
inadmissible sign branch from being silently selected. With z_initial=0,
the proposed relative readout e=z/z_initial-1 is undefined, even though an
absolute-extension inverse can still be formulated.

Torque is sign(n)*a_s*|Omega| on the stretched branch and sign(n)*tau_b in
coexistence. Thus extension generally identifies |n| rather than sign(n)
when material/force are known; unknown material/force introduce additional
families of candidates. The explicit two-root construction, rather than a
parameter-count heuristic, establishes noninjectivity in the model.

## Positive turn injection does not always remove the sign ambiguity

Suppose n_initial=-a<0 and a target extension is strictly greater than the
initial extension and strictly below z_max on the decreasing part of the
response. Then its inverse has 0<b<a. The two applied increments are

    Delta_N_negative_branch = a-b > 0,
    Delta_N_positive_branch = a+b > 0.

Both are compatible with positive added turns, yet their torques have opposite
sign. They can represent reaching the same extension before or after crossing
the relaxed reference. Knowing the direction of injection alone is therefore
insufficient. Time/turn tracking or another observable can resolve this
ambiguity. A finite imposed-sigma window may also exclude a branch; that is
an additional constraint, not information supplied by extension itself.

For a strictly smaller extension with b>a, the negative branch requires
a-b<0 and is excluded by the positive-increment condition; the positive
branch remains if it lies in the declared window. Its magnitude still depends
on the force/material assumptions. Plateau and boundary cases require the
nonstrict inequalities and interval classifications above.

These statements rely on the achiral two-phase law. DNA melting and other
sign-asymmetric molecular responses can change the inverse. Nor does a
force-clamped axial-extension inverse apply directly to Harju's ensemble
mean local Euclidean distance. The numerical study cross-checks admissible
analytical roots and rounded-turn roots using the unchanged forward law;
it does not calibrate the missing observation map.
