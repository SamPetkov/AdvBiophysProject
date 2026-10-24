# Harju Part 6: checked calculations and limits

Checked 24 October 2026. This is a focused audit, not a new fit to biological data.
The original Google Drive files were not modified.

## Files and scope

The Part 6 implementations were ported from `Harju_Explorations_v2_2026-10-10.zip`,
retrieved from the shared project folder. The GitHub port preserves the executable
equations and logic used in the checked calculations; two large Python files were
normalized only in comments/formatting during connector transfer and are therefore
not claimed to be byte-for-byte archival copies. The exact checked bundle is retained
separately in the project archive.

The source accompanying the 13 October report is included as
`source/newer_experiments.py`. Only its finite-state master equation and finite-pool
feedback calculation were rerun here; the full chromosome MD, hybrid benchmark,
and other modules were not rerun.

Run the checks from a Python environment with requirements.txt installed:

```bash
python run_part6_audit.py
python check_newer_modules.py
```

The first runner tests the analytical solution, independently reconstructs the mode
matching, checks the local binding integrator against solve_ivp, reproduces all four
finite-pool scenarios and the declared 88-point scan, and repeats the leading case
at 160, 320, and 640 compartments. JSON and CSV files contain the results.
The second reruns two modules from the later report, writing only to newer_checks/.

## Verdict

The Part 6 balance laws and analytical travelling-front solution are consistent under
their stated assumptions. The reported numerical occupancy results reproduce.
They are NOT predictions of chromosome strain. There is no calibrated
occupancy-to-geometry map or fit to the Harju profiles in these modules.

The finite scan's maximum surplus/deficit ratio is about 0.15 in the declared
fixed-total-protein grid. This is neither a universal bound nor a quantitative
rejection of every NAP model. In the explicit protein-supply example the ratio
is about 0.627. Slow local exchange is essential to the localized surplus in the
illustrative Part 6 example. The effective exchange coordinate is not measured
protein diffusion along DNA.

## Numerical results at 40 minutes (relative occupancy, not strain)

| Scenario | Ahead | Behind |
|---|---:|---:|
| Local exchange, eviction, fixed total | +5.071462% | -62.638966% |
| Rapid exchange, eviction, fixed total | -16.408471% | -78.081567% |
| Local exchange, no eviction, fixed total | -1.996448% | -45.541652% |
| Local exchange, eviction, matched supply | +30.502658% | -48.646040% |

The original 160-cell calculation and a 640-cell refinement give about +5.07%
and +5.23% ahead, respectively, and -62.64% and -63.61% behind. Refinement
preserves the signs in this example; mass conservation alone would not establish
this. The 88-point scan's maximum absolute protein-accounting error is
1.40e-13 in the model's protein units. These are floating-point tests.

## Read the derivation

See `DERIVATION_AND_NEXT_MODEL.md` for definitions, conservation, the front threshold,
the localization limitation, and the distinction between a torsional-load model
and explicit supercoiling.

## Sources

- Harju et al., supplied main paper dated 8 April 2025 and supplied supplementary
  material. DOI 10.1101/2025.04.03.647011. Latest main v2 was not retrieved in this audit.
- Project report: Harju_Audit_and_Explorations_v2, Part 6, printed pp. 11-15.
- Project follow-up: Harju_Mechanistic_Followup, 13 October 2026, sections 3 and 5.
- Arias-Cartin et al., EMBO J. 36, 301-318 (2017), DOI 10.15252/embj.201695513.
  Publisher abstract/synopsis checked here; full article not newly retrieved.
- Guo et al., Cell 175, 583-597.e23 (2018), DOI 10.1016/j.cell.2018.08.029.
  Relevant binding/topoisomerase study, referenced by Harju and the later GapR studies.
  Full text was not newly retrieved in this audit.
- Lourenco et al., mBio (2020), DOI 10.1128/mBio.00448-20.
  Publisher full text checked for the in-vitro bridging result.
- Wei et al., Nucleic Acids Research 54, gkag729 (published 28 July 2026),
  DOI 10.1093/nar/gkag729. Publisher full text checked for mechanics and binding.

The biological parameters in the project code are illustrative, not estimates
obtained by fitting these papers. No new whole-chromosome MD or experimental
validation is included.
