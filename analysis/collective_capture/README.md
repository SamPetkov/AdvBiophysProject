# Collective action under a fixed protein budget

This is an inverse-requirement audit of a hypothetical isotropic Gaussian effective-contour law, not a DNA loop or plectoneme simulation. The source is retained inferred structural means and earlier model counts, not new biological measurements.

## Inputs and reproduction

The complete release, including the exact input CSV, output tables, plots and logs, is on [Drive](https://drive.google.com/file/d/1d7nf1IKeqsBYeibdBWDwzEghFCXz53g7/view). Extract its `analysis/collective_capture/inputs/profiles.csv` here before running the input-dependent tests. Alternatively use the older `Harju_Physical_Readout_2026-10-31.zip` from the project releases:

```sh
python -m pip install -r analysis/collective_capture/requirements.txt
python analysis/collective_capture/audit.py --archive /path/to/Harju_Physical_Readout_2026-10-31.zip --figures
python -W error::RuntimeWarning -m unittest discover -s analysis/collective_capture -p 'test*.py' -v
```

Once the input exists, omit `--archive`. The input SHA256 is `1fe00738694856b186a2adccd019f49994c25e92620c5331b42e8667b8c64616`. The raw authors' HDF5 has not been freshly acquired. Sixteen tests pass locally; the other 20 scoped tests this round belong to `shrinking_parent` (17 retained plus 3 new stable-limit tests).

The model compares mean Euclidean distances from Gaussian variance proportional to L-c*mu. One c is fitted on both arms at45 minutes and evaluated at60 without refitting; this is retrospective, not blind validation. Count/action rescaling is exactly confounded. Bounds on residual contour are declared sensitivity constraints, not biology. Large apparent amplification requires substantial baseline sequestration and still misses the later contrast.

See [priorities and full scientific assessment](../../docs/research_priorities_20261105.md). The main deck and other model families are unchanged. No full-repository or hosted CI success is claimed.
