# GapR quantitative audit

`gapr_primary_ledger.json` records the primary-source constraints checked on
8 November 2026. Approximate values are identified explicitly; `null` means
unavailable, not zero. This is **not** a recovery of Supplementary Table S1,
and it must not be presented as a concentration-resolved reproduction.

**12 November reconciliation:** the later blanket missing-Table-S1 statements
overlooked the [selected numeric excerpts already retained in October](../../analysis/source_grounded_revision/source_values.json).
Those include bending/contour and BLI measurements with cell ranges and a
historical workbook hash. They have [now been re-audited](../../docs/SUPERCOILING_TEST_DIRECTION_20261112.md).
The complete original workbook has not been freshly recovered/authenticated;
the two summary discrepancies, unknown pairing and missing complete torsional
calibration remain explicit. This older approximate ledger is not a substitute
for those excerpts or for the original workbook.

## What a small mechanical test may establish

Use a stretched, intact duplex at 0.25 pN as the cleanest first test. Keep
concentration, mechanical response, actual occupancy, and torque as different
variables. In particular, a concentration-response fit does not license
replacing concentration by supercoiling density in a Hill function.

For a material-coordinate rod with orientation strain `Omega3`, use a local
torsional energy such as

\[
E_t=\frac{k_BT}{2}\int C(s)
       [\Omega_3(s)-\Omega_{3,0}(s)]^2\,ds.
\]

This equation and the following recommendations are modeling deductions,
not additional experimental findings. If contour length changes with binding,
retain base-pair material identity when converting the preferred rotation
per base pair into rotation per nanometre. Otherwise one can accidentally
count contour shortening as an independent change in preferred linking.

**Fixed linking:** conserve the imposed linking relative to naked DNA;
redistribute it between actual twist and writhe. A changed preferred twist
changes elastic stress, not the conserved linking number. Positive preferred
twist can generate compensating *negative* stress in a domain initially
relaxed as naked DNA. A positive-only writhe allocation cannot describe all
such initial conditions. Keep the bare-DNA reference and the shifted
zero-torque reference explicit in every plot.

**Torque relaxing:** with a free swivel and fixed occupancy, linking can
approach the new preferred value. The same binding event need not produce
the writhe obtained under fixed linking. Compare these two ensembles before
adding a catalytic law. An active gyrase drive is not equivalent to a passive
zero-torque swivel.

**Catalytic comparison:** retain separate basal activity, GapR-dependent
enhancement, and mechanical binding effects. The experimental band-fraction
slopes cannot directly supply a first-order relaxation constant for an
arbitrary chromosome segment. Treat a multiplier based on the in-vitro
assays as a sensitivity hypothesis, not a universal cellular parameter.

## Prevent circular validation

- `A` and `L` are inferred from force-extension fits; `C` and `P` are inferred
  using those fits and extension-linking geometry. They are not four
  independent direct measurements.
- A model that determines `P` by matching the buckling width cannot then
  count its buckling-width agreement as an independent validation. Reserve
  the postbuckling extension slope or another force as a held-out check.
- Any interpolation between approximate endpoint stiffnesses, any
  concentration-to-occupancy conversion, and any assumed contour shortening
  must be labeled an assumption. Missing `P` or `L` values must not silently
  become exact literature numbers.
- Compare extension at identical force, linking reference, contour length
  convention, and binding protocol. Neither tether extension nor a local
  supercoiling proxy is automatically Harju's 40-kb mean Euclidean distance.
- A long-lived bound state warrants a frozen-occupancy control. It does not
  justify asserting an exactly zero dissociation rate, instantaneous
  reversible equilibration, or a universal in-vivo exchange time.

## Source checks requiring resolution

The ledger preserves discrepancies rather than repairing them: Wei's
nominal tether length differs between methods and results; the pH differs
between methods and analysis. The Fig. 6c caption assigns two incompatible
P-values to the same stated before/after comparison. Its qualitative
washout conclusion is usable, but that exact statistical annotation needs
the source data. The reported pre-twist comparison is a small-sample
two-condition result, not a torque titration.

For Guo's catalytic assays, the main-text/caption GapR concentration and
the literal dilution recipe disagree; the ledger includes both and the
arithmetic consequence. Clarify this before quantitative concentration
matching. Do not silently substitute the supplemental gyrase dose for the
main-method dose.

The published inline expression for extracting `P` contains another
normalization question. The actual
[PMC formula image](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/0b10/13408042/412fd0a12908/TM0010.gif)
was downloaded and visually checked: its denominator contains `2*pi`, not
`2*pi**2`. Starting with the common-tangent free energies
`F_s=-g+c_s*sigma**2/2`, `F_p=p*sigma**2/2`,
`c_s=kBT*C_s*omega0**2`, `p=kBT*P*omega0**2`,
`sigma=2*pi*DeltaLk/(omega0*L)`, and `S=dz/dDeltaLk`, independent algebra gives

\[
P=\frac{gL^2 C_s S^2}
        {gL^2 S^2+2\pi^2 k_BT C_s z_{ext}^2}.
\]

This is an unresolved source-normalization/typesetting inconsistency, not
proof that the authors' computations used the printed factor. Keep the
derivation self-consistent and inspect Table S1 or analysis code before
claiming to reproduce the published `P` inference.

## Provenance and missing inputs

- Wei et al. (2026), DOI
  [10.1093/nar/gkag729](https://doi.org/10.1093/nar/gkag729):
  [primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13408042/),
  Figs. 2-7 and accompanying methods/results.
- Guo et al. (2018), DOI
  [10.1016/j.cell.2018.08.029](https://doi.org/10.1016/j.cell.2018.08.029):
  [primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6173638/),
  Fig. 7, Fig. S7, topoisomerase methods and quantification.
- Wei's
  [supplement bundle](https://pmc.ncbi.nlm.nih.gov/articles/instance/13408042/bin/gkag729_supplemental_files.zip)
  was located but not retrieved. The accessible
  [author code](https://github.com/LucyKwi/GapR_ATvsSC)
  covers genomic analysis, not the missing micromechanics table.
- The retained `sources/wei2026_epmc_supplement_error.xml` is a retrieval
  failure receipt, not scientific data. No PDF, spreadsheet, graph
  digitization, or original mechanical data was recovered during this audit.

The next evidence upgrade is the authentic Table S1 bundle, including
its concentration-specific values, errors, units, and experimental force.
Until then, an endpoint-constrained exploratory model is defensible;
a claimed quantitative reproduction is not.
