# Model contract: what is conserved, imposed, fitted, and predicted

## Conserved quantities

For the finite-pool NAP model, total protein changes only through an explicitly declared supply term:

\[
\frac{d}{dt}\sum_i(B_i+F_i)=\sum_i P_i.
\]

At a replication event, binding capacity doubles while the selected eviction fraction is returned to the free pool. The event conserves protein but does not conserve occupancy per site.

## Imposed ingredients

- fork trajectory or fork speed;
- compartment geometry and boundary conditions;
- binding and dissociation laws;
- effective transport or mixing law;
- torsional-load injection and removal law;
- constitutive map from occupancy/load to an extension observable.

## Fitted quantities

A parameter is fitted only when an objective function, data window, uncertainty model, and held-out test are specified. The existing Part 6 parameters are illustrative unless stated otherwise.

## Predicted quantities

A quantity is a prediction only when it was not used to set the relevant model parameters. Candidate held-out outputs are:

- width of the ahead enrichment/compaction zone;
- decay length and relaxation time behind the fork;
- response to GapR abundance or gyrase/topoisomerase perturbation;
- arm asymmetry after conditioning on replication age;
- a different genomic averaging scale from the calibration scale.

## Required comparison observable

Harju *et al.* use

\[
E_n(i,t)=\frac{\langle |\mathbf r_{i+n}-\mathbf r_{i-n}|\rangle_t}
{\langle |\mathbf r_{i+n}-\mathbf r_{i-n}|\rangle_0}-1.
\]

Protein occupancy, radius of gyration, contact probability, and this segment-extension statistic are distinct. Any comparison must state the mapping explicitly.

## Claim boundary

The current checked code supports reproducibility of its internal calculations. It does not establish that GapR, another NAP, or supercoiling is the unique cause of the inferred wake.
