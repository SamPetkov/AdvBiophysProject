# Crankshaft stationarity and the screened reverse move

15 November 2026. Pre-pilot analytical gate under the
[approved cyclic brief](CYCLIC_PILOT_APPROVAL_20261115.md).
The new pilot targets the declared continuous hard-clearance circle component,
not an asserted characterization of an old algorithm's discrete reachable class.

Let v_i be equilateral unit bond directions with product sphere reference
measure, conditioned on closure by a rotationally symmetric construction.
Work modulo translations. Fix an arc index set and condition on all exterior
directions and the arc displacement R=ell*sum_arc v_i. The conditional arc
measure is invariant under every common rotation Q with QR=R: the unconditioned
product sphere measure is rotation invariant and Q preserves the displacement
constraint. One can obtain this disintegration with small, symmetric tubes
about the fixed displacement before taking a limit; equivalently use the
rotation-equivariant regular conditional measure on regular fibers. Assume
the declared closure-conditioned measure uses this compatible disintegration.
This assumption specifies the reference; it is not Cartesian surface-uniformity.

A crankshaft rotates that whole arc about R and therefore applies exactly such
a stabilizer rotation. Arc lengths, endpoint positions and total closure are
unchanged. For a fixed nondegenerate R, angle phi has inverse -phi and the same
conditional reference-measure Jacobian. The existing arc/span selection is
state independent and its angle mixture symmetric. Thus before geometric
screening it is a symmetric proposal with respect to the declared reference.
The degenerate-axis case is rejected to the current state; no asymmetric jump
is introduced. On the hard-clearance support coincident nonadjacent endpoints
are already excluded. No irreducibility result is used in this argument.

The frozen screen accepts a proposed pair only if every relevant rotating/fixed
segment pair passes its endpoint and recursive dyadic-path tests. In exact
arithmetic, reversing the move sends the original angle interval [0,phi] to
[0,-phi] from the new shape. Dyadic nodes visit the same geometric path in
reverse. Endpoint distances interchange; their min/max, the rotation radii,
the displacement bound 2*r*sin(|delta_phi|/2), clearance threshold and depth
are unchanged. Each interval therefore has the same certification/rejection
predicate. The two recursion subtrees are interchanged, and their conjunction
is independent of the stack traversal order. Unresolved intervals reject in
both directions. Arc wrapping does not change the pairing of moving/fixed
edges. The |phi|<pi restriction makes the displacement bound valid throughout
every subinterval. Consequently the exact screening predicate is symmetric.

The screen also certifies that each accepted path remains on the hard-clearance
support: rigidly moving/moving and fixed/fixed pairs retain their distances,
and all other nonadjacent pairs are covered by the displacement bounds. A
continuous accepted path stays in the same continuous admissible component.
Endpoint Metropolis acceptance exp[-Delta U], capped at one, then yields
detailed balance for the local kernel on that support and reference measure.

The [cyclic audit](SIGNED_SUPERCOILING_DERIVATIONS_20261115.md) separately proves
its component preservation and acceptance under cyclic reference invariance.
Both constituent kernels are therefore stationary for the same declared target
under these assumptions. A deterministic composition K_local^4 K_cyclic is
stationary; it need not itself be reversible. Recording after 25 such cycles
(100 crankshaft attempts) gives a stationary skeleton whenever the chain is
stationary. Rejection states must be retained.

Floating-point path reversal and bond preservation are only approximate. The
validation gate checks inverse geometry, Boolean screening agreement, both
energy implementations, exact-count and restart behavior. These checks are
numerical evidence, not a formal floating-point/topology proof. Any observed
disagreement fails the gate. Neither the ideal stationarity argument nor those
checks proves global reachability, equilibration or a mixing rate. Scalar
diagnostics remain required and can still miss unvisited modes.
