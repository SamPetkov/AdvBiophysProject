# Force versus preferred-strain identifiability control

Our finite harmonic-network derivation, not a reproduction of a biological experiment. It makes precise a limitation in the proposed force/remodelling comparison.

For energy

    E = 0.5*(Bq-a)^T W(Bq-a) + 0.5*q^T Pq - f^T q,
    H = B^T W B + P,

the parameter pairs `(a,0)` and `(0,B^T W a)` differ only by a constant in energy. Their full normalized equilibrium distributions and, with identical mobility/noise, their dynamics coincide. For prescribed a(t), the equivalence also holds pathwise using the same initial state and noise. This includes nonlinear observables such as mean Euclidean segment lengths. It does not imply that all biological mechanisms are equivalent, only that unrestricted source labels are not identifiable in this model.

Preferred link shifts are vectors in a linearization about a reference state, not arbitrary changes in radial rest length of a nonlinear polymer. The graph, boundaries, stiffness and noise must be the same. Replication graph changes, nonlinear excluded volume, state-dependent forces and active-noise changes are outside the statement.

Changing stiffness generally changes the covariance, even after adjusting force to retain the same mean. In an equilibrium harmonic model Cov(q)=kBT*H^{-1}; in an active system that relation must be separately justified.

## Run

```sh
python -m pip install numpy scipy
python -m unittest discover -s analysis/linear_source_equivalence -p 'test*.py' -v
python analysis/linear_source_equivalence/run_example.py
```

Nine tests were executed locally in this pass. `results.json` is a dimensionless illustration; the 6.8706% covariance change is not a fitted or predicted biological effect. `checks.log` records the new module only; earlier project tests were not rerun here. No hosted CI result is claimed. See the linked deep-reading note for the complete assumptions and proof.
