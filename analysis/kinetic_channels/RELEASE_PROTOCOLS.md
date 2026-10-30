# Finite-pool release protocols

This extends the existing matched-affinity controls without altering the spatial
chromosome model. Read [the derivation and source interpretation](../../docs/release_protocols_20261030.md).

```sh
python -m pip install -r analysis/kinetic_channels/requirements.txt
python -W error::RuntimeWarning -m unittest discover -s analysis/kinetic_channels -p 'test*.py' -v
python analysis/kinetic_channels/run_release_protocols.py
python analysis/kinetic_channels/make_release_figures.py
cd paper && pdflatex -interaction=nonstopmode release_protocols.tex
```

`release_protocols.py` implements explicit closed-pool affinity reset, protein
washout into a sink, combined reset, gradual affinity decay and a sustained
control. It includes an independent exact Riccati solution for one site class.
`test_release_protocols.py` adds 22 tests. Together with the three retained
module suites, 113 tests pass locally; no full-repository or hosted CI claim.

Matched homogeneous recruitment can remain exactly identical with a finite
pool. Washout at unchanged affinity also remains identical. Controlled affinity
reset can separate the same candidates. An unperturbed background can break the
homogeneous matching. Numerical outputs are occupancy, not chromosome distance.

The runner generates all traces and compact results under
`results/release_protocols_20261030`; plots are generated as PNG, SVG and PDF
under `figures/release_protocols_20261030`. Full traces and generated binaries
are supplied in the corresponding Drive/download archive, not all as Git blobs.
Code: Apache-2.0. Original prose and figures: CC BY 4.0. Cited papers retain
their own licences.
