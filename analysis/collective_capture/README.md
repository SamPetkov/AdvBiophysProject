# Collective action under a fixed protein budget

This is an inverse-requirement audit of a hypothetical isotropic Gaussian effective-contour law, not a loop or plectoneme simulation. Inputs are retained inferred structural means and earlier kinetic counts, not new biological measurements.

## Start from a clean checkout

Download [Harju_Research_Priorities_2026-11-05.zip](https://drive.google.com/file/d/1d7nf1IKeqsBYeibdBWDwzEghFCXz53g7/view) from the project Drive. From the repository root:

```sh
python -m pip install -r analysis/collective_capture/requirements.txt
python analysis/collective_capture/prepare_inputs.py /path/to/Harju_Research_Priorities_2026-11-05.zip
python -W error::RuntimeWarning -m unittest discover -s analysis/collective_capture -p 'test*.py' -v
python analysis/collective_capture/audit.py --figures
```

The setup helper reads only `analysis/collective_capture/inputs/profiles.csv`, checks SHA256 `1fe00738694856b186a2adccd019f49994c25e92620c5331b42e8667b8c64616`, and refuses to overwrite a different existing file. A repeated call is harmless. No archive paths outside this exact member are extracted. This verifies retained project input bytes, not the authors' original HDF5 or a match to the revised paper.

Alternatively, the audit retains its older `--archive /path/to/Harju_Physical_Readout_2026-10-31.zip` interface; do not pass the priorities ZIP to that older interface. Use `prepare_inputs.py` for the priorities release.

## Results and evidence boundaries

Read [RESULTS.md](RESULTS.md) before interpreting the curves. The model evaluates mean Euclidean distances for Gaussian variance proportional to L-c*mu. One c is fitted at 45 minutes using both arms and evaluated at 60 minutes without refitting. This is retrospective transfer, not blind validation. Protein-count/action rescaling is exactly confounded. Residual-contour bounds are declared sensitivities; the fitted c is not a physical GapR loop-size estimate.

The full original release contains the fixed-action tables, fitted cases, profiles and plots. This handoff does not change their mathematical model or regenerate kinetic trajectories.

## Verification of this handoff

On 5 November, eight new preparation tests and sixteen retained readout tests passed locally with RuntimeWarning treated as error: 24 total. The actual release archive also prepared successfully into an empty destination, with the expected 179,528 input bytes and checksum. No full-repository or hosted CI success is claimed.

[Research brief](../../START_HERE.md) · [Task plan](../../docs/NEXT_STEPS.md) · [Scientific assessment](../../docs/research_priorities_20261105.md).
