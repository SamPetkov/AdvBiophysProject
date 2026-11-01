# Does fork-local supercoiling imply a shared shrinking parent domain?

An explicitly conditional, two-fork, shrinking-parent turn-equivalent control. This is **not a topology-resolved polymer, not the Harju Hi-C inference, not a fit to 40-kb mean segment distance**.

```bash
python -m pip install -r analysis/shrinking_parent/requirements.txt
python -W error::RuntimeWarning -m unittest discover -s analysis/shrinking_parent -p 'test_model.py' -v
python analysis/shrinking_parent/run.py
python analysis/shrinking_parent/make_figures.py
```

`model.py` derives the mass-conservative source/removal/export/sweep inventory and the associated excess-density equation. The fixed-length local window is a **different physical hypothesis**, not a second parameterization of the global model. `run.py` executes 12 declared parameter cases, an instantaneous plateau balance, and independent analytic no-sink controls. `test_model.py` checks independent ODE integrations, algebraic limits, a shrinking-domain no-sink solution and conservation.

Primary source context: Harju et al., bioRxiv 10.1101/2025.04.03.647011, Fig. 4D and Supplement §7.2; Guo et al., Cell 2018 DOI 10.1016/j.cell.2018.08.029, fork speed and GapR–topoisomerase action; Postow et al., 2001, DOI 10.1073/pnas.111006998 (replication stress can reside in parental positive supercoils or daughter precatenanes). Do not transfer the cited *E. coli* domain-size distribution to *Caulobacter* as a measured fact. The 10-kb local domain is an illustrative model, motivated but not calibrated.

The paper's apparent plateau is a change in inferred **mean Euclidean segment distance**, not a measured torsional density. All conclusions relating that plateau to an effective load are conditional on an unknown monotone structural readout. An altered physical readout, local barrier dynamics, changing retention or clearance can invalidate the simple inference.
