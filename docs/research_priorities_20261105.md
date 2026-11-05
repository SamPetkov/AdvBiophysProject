# Research priorities: protein recruitment, collective mechanics and evidence

5 November 2026. Baseline `b78b1a8f273c826f7cba04512435b8a04a1d00a6`. [Full report, input tables, tests and figures](https://drive.google.com/file/d/1d7nf1IKeqsBYeibdBWDwzEghFCXz53g7/view).

## Decision

The highest-value direction is a physically constrained collective NAP–topology mechanism evaluated on Harju's mean segment-distance observable. The strongest presentation story is the distinction between fitting a spatial shape and supplying its amplitude through a specified protein budget and mechanical action. More effective-load balance variants are now lower priority than the structural readout, source-data provenance and a decisive cross-time/scale comparison.

This remains the Caulobacter chromosome project, separate from the structural-arch/FEM project. Protein-mediated loops and crosslinks below refer only to DNA.

## Source and evidence boundaries

Harju et al., DOI10.1101/2025.04.03.647011, supplied8April2025 main text Eqs3–4, infer a baseline-normalized ensemble mean Euclidean distance; the usual endpoints span40kb. Time-course Hi-C and origin separation constrain each snapshot distribution. Independent microscopy tests selected predictions, but does not directly validate every local wake. The paper already proposes NAP redistribution, supercoiling and their coupling. The final spring modifications are phenomenological, not an explicit molecular model.

Our figure and retained-export reproductions are not a raw Hi-C/MaxEnt rerun. The originally linked v2 has not been reconciled with the supplied text, and the original HDF5/configuration archive has not been freshly obtained. Historical results below remain dated evidence, not claims that every module was rerun now.

## New collective-readout audit

Let a hypothetical isotropic Gaussian segment have Cartesian variance proportional to V=L-c*mu, with L=40kb, expected bound count mu, and effective contour sequestration c per complex. Its exact mean-norm ratio is

$$E=\sqrt{(L-c\mu_t)/(L-c\mu_0)}-1.$$

The ratio is exact within this Gaussian family; it is not an RMS substitution. However, the family is an effective-medium hypothesis, not a loop/plectoneme simulation. Integer-count fluctuations, loop overlap and placement, actual closure geometry, confinement, excluded volume and twist/writhe are absent. An actual DNA loop does not generally act by simply subtracting contour from a Gaussian variance.

We reuse the previous kinetic counts calibrated to500 complexes cell-wide at45min, keeping the same physical conversion across time. No kinetic integration or rate fitting was repeated. One common c is fitted on both arms at45min, then evaluated at60min without refitting. Near centers30–150kb are compared against200–300kb; segment length remains40kb. The target far mean defines a contrast, not an absolute forecast. These already-examined time points constitute retrospective transfer, not blinded validation.

### Results

At60min the retained source contrasts are -5.546pp(right) and -2.702pp(left). Recognition-only with c=0.01,0.4,1.7,5.3kb gives -0.000582,-0.02434,-0.12196,-0.74154pp respectively. These are declared action scales, not measured per-GapR loop sizes.

The45min fitted recognition-only value is6.774kb/complex. It predicts -1.513pp at60min and RMSE4.170/2.630pp on right/left, versus5.803/3.194pp for a flat contrast. It invokes up to78.79% training effective-contour sequestration. Feedback variants fit7.55–8.09kb and86–91% sequestration but have weaker60min contrasts. No recognition fits c=0.

Thus collective action helps relative to local footprints, but this simple implementation still misses the amplitude and arm asymmetry. The large baseline sequestration is a physical requirement needing independent support, not proof of real6.77kb GapR loops or proof that strong compaction is universally impossible. The model is least trustworthy when its residual effective contour is small.

The transformation mu->q*mu, c->c/q leaves every predicted distance ratio identical. Protein abundance and per-complex action therefore cannot both be identified from geometry alone in this family. In the dilute limit E≈-c*(mu_t-mu_0)/(2L). All16 fixed-action cases and12 fits are retained, including minimum residual fractions50%,20%,5%; these are declared sensitivities, not biological confidence bounds.

## Literature supporting and limiting the collective route

- Yan, Ding, Leng, Dunlap and Finzi (2018), *Protein-mediated loops in supercoiled DNA create large topological domains*, NAR46:4417–4424, DOI10.1093/nar/gky153. Main publisher text/Methods/discussion read: LacI-secured400bp loops can constrain topology extending beyond their binding-site separation. This supports nonlocal action but does not establish a GapR law. Supplement not independently audited this round.
- Yan, Leng, Finzi and Dunlap (2018), *Protein-mediated looping of DNA under tension requires supercoiling*, NAR46:2370–2379, DOI10.1093/nar/gky021. Main text/Methods read: supercoiling and HU produce different looping responses under tested tension conditions. Joint action should not automatically be modelled by adding two independent compaction gains. Not a Caulobacter calibration; supplement not separately audited.
- vanLoenhout et al.(2012), DOI10.1126/science.1225810, supplied main paper: plectoneme diffusion, hopping and mechanically selected positions differ. Plectoneme lengths on tensioned21kb tethers are not per-protein capture lengths in vivo.
- Guo et al.(2018), DOI10.1016/j.cell.2018.08.029, supplied main/FigS7: supports GapR-dependent topoisomerase stimulation; recruitment/activation and substrate stabilization remain alternative interpretations. In-vitro activity factors are not total in-vivo clearance ratios.
- Kim et al.(2018), *DNA sequence encodes the position of DNA supercoils*, eLife7:e36557, DOI10.7554/eLife.36557. Indexed primary text inspected, not a full supplement audit. Motivates sequence-context controls, not immediate extrapolation to Caulobacter.
- Wei et al.(2026), DOI10.1093/nar/gkag729, supplied material: nicked-tether mechanical measurements, stable complexes, competitor-dependent exchange and count estimates motivate separating abundance, kinetics and geometry. Bulk saturated-tether parameters do not identify each sparse chromosome footprint's action.

## Ranked research programme

###1. Collective topology-dependent mechanics — highest mechanistic upside

Ask whether a specified catalytic or architectural action generates sign, amplitude, localization and recovery with one protein budget. Distinguish GapR-assisted topoisomerase activity from bending/loop stabilization by other NAPs. A controlled torsional DNA-domain simulation with explicit boundaries and the correct mean-distance measurement is more interpretable than immediately constructing a full chromosome containing every mechanism. Verify turn source, twist/writhe accounting and geometry first. Success must survive a time or genomic scale not used for calibration and beat simple persistence baselines, without a separate arbitrary gain for every curve.

###2. Source-data and multiscale inference — highest immediate return

Authenticate the intended version and source configurations/statistics. Preserve strand conventions and endpoint scale versus averaging interval. The Hi-C-only control preserves the source sign pattern but changes recovery: robustness of the spatial pattern and identifiability of its time constant are different questions. Configuration-level covariance and reweighting require ensembles; scalar mean curves cannot replace them. This is core research, not mere administration.

###3. Binding kinetics versus structural memory — clearest analytic discriminator

Retain the completed exact affinity-reset/washout result. Equal recruitment can hide different kinetics, and protein washout at unchanged affinity need not distinguish them. Measure occupancy and geometry jointly under a specified torsional/binding perturbation. The110min FRAP estimate is not a fork-rebinding constant. More generic pulse variants are lower priority until tied to an achievable protocol.

###4. Sequence/transcription heterogeneity — promising but not yet executed

The two arms behave differently in existing temporal-transfer comparisons. Test a fork-relative component against fixed genomic context, with matched sequence, expression, GapR and replication conditions. Use blocked controls rather than treating overlapping genomic windows as independent samples. No new genomic association or causal analysis was performed here.

###5. Domain size, fork-speed feedback and export — supporting constraints

Existing shrinking-parent and fixed-domain models explain why a plateau alone cannot identify clearance or stress-sharing domains. They constrain an integrated model but are not structural predictions. More load ODE variants are presently less valuable than a common mechanical observation operator.

## Talk and value

Recommended central question: **Can protein redistribution explain chromosome deformation without hiding the physics in a fitted gain?** About1min on Harju, then an identifiable reproduction, conservative recruitment and the physical-amplitude check. Finish with the collective/catalytic alternatives and one discriminating measurement. Replace a redundant control with the new figure rather than adding another main branch. Keep load-domain balances and detailed identifiability in backup.

NAP/supercoiling coupling, bending versus stiffening, Gaussian-chain formulas and source–sink balances are established ideas. The defensible contribution is a source-grounded quantitative constraint and a test of what a specified mechanism needs. Research-level novelty has not been certified; a constrained cross-condition success or failure would strengthen it more than another isolated toy model.

## Reliability correction and executed scope

`shrinking_parent.analytic_no_sink_sigma` previously subtracted terms of order1/(1-eta). The new expm1/log1p form preserves the complete-export limit; a65-digit Decimal check covers1-eta down to1e-14. Non-finite lengths now fail explicitly. No biological assumptions changed.

This round:16 new readout tests,3 new stable-limit tests and17 retained shrinking-parent tests passed with RuntimeWarnings treated as errors:36 scoped checks. No fresh kinetic runs, raw HDF5, new polymer trajectories, explicit topology simulation, whole-repository tests or hosted CI. Complete numerical tables, input checksum and logs are in the linked release. Historical analyses and the visual deck are preserved.
