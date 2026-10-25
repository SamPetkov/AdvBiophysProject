# Reproduction, bridge mechanics and conservative localisation

26 October 2026 — Samuil Vladimirov Petkov

## What this release changes

The live repository had advanced to `92d79cb07fb7a9bc2422e2d4ac66d5455583d326`.
That commit contains a recovered-export reproduction of all 58 Table S2 values
and a separate, fixed-endpoint single-bridge/force comparison. Those files and
claims are preserved. Their stored numerical results were read, not relabelled
as newly rerun results in this pass.

The earlier local ZIP contains a complementary figure-level reproduction
(15.963 minutes from vector-extracted Fig.4C markers) and a history-driven,
softly anchored multi-bridge network. Both modules are now retained alongside
the live study. The two models have different constraints and outputs; they
must not be merged into one undocumented parameter set. The old 15.963-minute
figure reconstruction is not substituted for the stronger recovered-export
reproduction. Neither is a fresh raw-Hi-C/MaxEnt rerun.

## New question and result

Can recruitment improve spatial localisation without increasing the protein
budget? We tested a declared preference that redistributes a fraction of the
existing bound pool towards the fork, accounting for two DNA copies behind it.
Geometric strain is then computed from the same 3D harmonic-network distribution.

The baseline has +8.308% extension behind, -5.832% ahead and -7.911% farther ahead.
With width 0.05 arm lengths, log preference 2 and mobile fraction 0.5, these become
+7.974%, -8.039% and -6.858%. Near-fork compression is now stronger than the farther
reference band, while the protein total is unchanged to floating-point precision.

In the 45-case declared grid, 18 of the 36 nonzero-bias cases preserve both signs
and improve the band contrast past zero. Zero bias, zero mobile fraction and
uniform preference give the baseline. Disconnecting the bridges removes the
structural response. Network and allocation-grid refinements preserve the result.

This is a bounded possibility result. The preference field was assumed, not
obtained from a supercoiling simulation. The example is not a fit to Harju,
there are no biological error bars, and the broad background compression and
extended rear response remain. A stronger immediate-ahead band is NOT proof
that the full narrow wake has been reproduced. The next meaningful extension
is to derive the preference from a dynamically conserved binding/load model
and compare a held-out source profile, using the same distance statistic.

## Conservation derivation

Let B=sum(w_i m_i b_i), Z=sum(w_i m_i b_i a_i), with b_i>=0, positive
preference a_i and weights w_i, and copy multiplicity m_i. For 0<=f<=1,

    b_i(new) = (1-f)b_i + f B b_i a_i/Z.

The weighted total is (1-f)B+fB=B. Uniform a leaves b unchanged; f=0 also leaves
b unchanged. A chosen finite mobile fraction therefore cannot create protein.
It can create a local excess only by drawing from the remaining bound population.
This is an instantaneous allocation experiment, not the on/off-rate dynamics
of GapR or a proof of rapid equilibration in living cells.

## Sources and interpretation

Arias-Cartin et al. (2017), DOI 10.15252/embj.201695513, Fig.8 and Model
simulations, provide the replication–eviction assumptions and inherited gradient.
Guo et al. (2018), DOI 10.1016/j.cell.2018.08.029, Fig.7/S7 and STAR Methods,
support coupling between GapR and Caulobacter topoisomerases; their assays do
not establish this preference width, mobile fraction, bridge law or stiffness.
Harju et al., DOI 10.1101/2025.04.03.647011, supplied April 2025 version,
Eqs.3–4 and Fig.4, supply the geometric observable and reproduction target.
These source observations are distinct from the calculations in this release.

## Execution and files

16 new tests, 22 retained multi-bridge tests and 8 retained figure-reproduction
tests passed locally (46 total). The 45-case scan, three network resolutions
and three allocation-grid resolutions were executed. The complete remote
repository test suite and hosted CI are not claimed to have run.

New module: `analysis/conservative_localisation/`.
Retained local modules: `analysis/bridge_mechanics/` and
`analysis/harju_figure_reproduction/`.
Preserved stronger reproduction: `analysis/reproduction_bridge_tests/`.

Figures use the dark Okabe–Ito palette, have no gridlines and retain unsmoothed
numerical output. Full profile tables and vector figures are in the Drive ZIP;
the repository carries code and compact summaries and can regenerate them.
The visual presentation has not been replaced in this synchronisation. For the
eight-minute talk, keep the source reproduction, the baseline mechanical result
and one clearly labelled extension, rather than adding every exploratory branch.

## Drive release

https://drive.google.com/drive/folders/1U1sLobzYpQ2zij317rJi1K4bRUpa2M3T

The untouched prior local ZIP is stored separately from the new combined release:
https://drive.google.com/file/d/1jvXVgPaNDvzlkuXeEjj5A2Wt1TgFMbdM/view
