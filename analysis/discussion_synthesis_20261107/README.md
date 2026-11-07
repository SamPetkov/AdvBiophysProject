# Illustrated discussion synthesis and two-arm error audit

7 November 2026. This module provides an exact descriptive audit of retained inferred chromosome profiles. It does not perform new kinetic integration, biological fitting, contact-production sampling or topology-resolving simulation.

[13-page illustrated guide, PDF](https://drive.google.com/file/d/1ksDPn_AzieD25kJg7LDG9--0Y553J4De/view) · [Editable Word document](https://docs.google.com/document/d/1Jwk1VcLaU-ZrQLHb0Z4Z07J8IkTFQ9ad/edit?rtpof=true) · [Complete figures, plotting inputs, source and logs](https://drive.google.com/file/d/1gT-RPoOzp_4JiUaXYwh9niWu8NRJinFR/view).

## Run the new audit

```sh
python -m pip install numpy scipy
python -W error::RuntimeWarning -m unittest discover -s analysis/discussion_synthesis_20261107 -p 'test*.py' -v
python analysis/discussion_synthesis_20261107/arm_audit.py
```

The two committed input CSVs are sufficient for the audit. The complete Drive package additionally contains the seven-figure plotting script, all retained plotting inputs, SVG/PNG/PDF figures and the DOCX/PDF guide. Its `make_figures.py` requires Matplotlib and the package's full inputs directory.

## Exact identity

For right/left profiles r,l and an identical prediction m on both arms:

    pooled MSE = mean[(m-(r+l)/2)^2] + mean[(r-l)^2]/4.

At 60 min the arm-asymmetry term is 13.9072% of the flat-model squared error. It is 16.1927% of the retained explicit-contact model's squared error; 83.8073% remains mismatch with the shared profile. The target midpoint is an oracle lower bound, not an independent prediction. These are descriptive calculations on previously examined inferred means, not biological confidence intervals or evidence that every asymmetric mechanism fails.

Endpoint separation is 40 kb. Locus centres 30–150 kb ahead are compared after subtraction of the contemporaneous 200–300 kb reference. Arrays are aligned at 10-kb spacing; units in result tables are percentage points (pp), or pp squared for MSE.

## Verification and provenance

13 new tests, 26 retained explicit-contact tests and eight retained Figure 4C tests passed locally with RuntimeWarnings as errors: 47 scoped checks. The 26 and eight suites remain in their original modules; exact fresh logs are included in the Drive package. No full-repository or hosted-CI success is claimed. The new 13 tests were repeated in an isolated release directory.

SHA256 of `inputs/source_profiles.csv`: `4f55546fb399c23549b43f01f000decef693be4fa62e1daa69f8aeb0e51b4a9e`.
SHA256 of `inputs/explicit_loop_profiles.csv`: `706292e574f46a427edcbb7686c07965920bedd0f97c60302532c6b7aaa1374a`.

The report keeps prior hypotheses and failures separate from newly executed checks. Input hashes authenticate retained project bytes, not the authors' HDF5. Original configurations and source-version reconciliation remain open. The guide's source basis is the supplied April 2025 main paper plus supplement, with the chronology discrepancy explicitly retained.
