# Focused project decision and reply to Raphaël

24 October 2026. Paper explanation: **about one minute total** within the eight-minute talk.
The remaining seven minutes concern our question, model, checks and results.

## Decision

Keep one main question: can coupling NAP binding to fork-generated torsional load
produce a localized ahead response and a relaxing depleted wake, without prescribing
the deformation profile? The deliverable is a checked reduced kinetic model and a
bounded comparison, not new whole-chromosome molecular dynamics.

The new code is `analysis/coupled_front/`. The old Part 6 code stays unchanged.
Seven controls, six automated tests, a 32-case declared scan and three refinements
have now run. No Harju data have yet been fitted. The model intentionally separates
protein occupancy, effective load, and an assumed mechanical-response proxy.

## Answers to Raphaël's concerns

**Can we understand and reuse the code without earlier AI documents?** Yes. Start
with `analysis/coupled_front/README.md`: every state, rate, reset, unit and boundary
condition is defined there. The legacy calculations are retained separately.
The six new tests check conservation, occupancy bounds, a well-mixed symmetry
control, reaction time refinement against an independent ODE solver, an analytical
load-decay length, and mechanical linearity/feedback controls.

**Do NAPs work qualitatively and fail quantitatively?** That conclusion is too strong.
The older model predicts occupancy changes, not E_n. The new well-mixed control
shows that equal unreplicated sites cannot be selectively enriched without an
additional asymmetry. Topology-sensitive affinity supplies one possible asymmetry.
Even then, the geometric signs depend on the mechanical map and protein supply.

**Should we add supercoiling?** Yes, as a declared effective-load hypothesis, with
no-affinity and no-feedback controls. Do not call it explicit supercoiling: the
code has no linking number, twist-writhe conversion, negative baseline supercoiling,
precatenation or fork rotation. Clearing load at fork passage is an assumption with
an explicit loss ledger. Coupling can improve localization while reducing load;
it does not necessarily improve a quantitative geometric prediction.

**Should we do MD?** Not in the minimum deliverable. It is unnecessary for testing
conservation, localization, feedback and identifiability. A short polymer benchmark
becomes useful only after the mechanical mechanism and observable are specified.
Adding attractive binders to a polymer would otherwise reproduce an assumed
compaction rule rather than test it independently.

**What experimental reading matters?** Read Harju Fig. 4, the Discussion and SI
7.1-7.4; Arias-Cartin 2017 on replication-eviction; Guo 2018 on topology-sensitive
GapR/topoisomerase coupling. For every number record protein, organism, assay,
unit, and whether it measures residence, occupancy recovery or geometry. A GapR
residence time is not automatically a rebinding or chromosome-relaxation time.
The current numerical parameters are illustrative. Do not mix HU, H-NS and GapR
rates into a calibrated single-protein model without stating that substitution.

## Already obtained: one useful result and its limit

At 45 min, adding topology-sensitive affinity creates an ahead/background occupancy
contrast; feedback reduces it. The full closed-pool contrast is about 7.03 percentage
points of initial occupancy, while disabling affinity gives zero. This is not absolute
recovery: both ahead and background remain depleted relative to the initial state.

Under the declared mechanical map e=A*O-B*T, the default closed-pool case does NOT
produce the desired opposite geometric signs. An interval of unmeasured gain ratios
can do so, approximately 1.19<B/A<2.53 on the production grid. This identifies the
next missing physical constraint, rather than proving a biological fit.

## Minimum remaining work, in order

1. Read the model and independently reproduce its checks. Freeze these equations
   before adding another mechanism.
2. Obtain the authors' processed extension file and reproduce one Fig. 4/S12
   statistic, preserving strand averaging, the n convention and local fork positions.
3. Choose ONE comparison: fit a constrained phenomenological response on one scale
   and test another scale or time window. If data cannot constrain the mechanics,
   present the conditional result and explicitly stop short of a quantitative fit.

Defer full MD, maximum-caliber inference, chromosome-arm/transcription analysis,
new topological-barrier models and additional mechanisms. These remain ideas, not
parallel obligations. Do not spend the deadline running a large unconstrained fit.

## Exact data to obtain

The authors' public repository already lists:

`Stats/MaxEnt/Full_MaxEnt_correct_oridist_fast.h5`

Size: 8,256,224 bytes. Git blob SHA: `3a757f665cb2ae446a991234b07d343a07b2608e`.
Repository: https://github.com/PLSysGitHub/4D_MaxEnt_analysis
File: https://github.com/PLSysGitHub/4D_MaxEnt_analysis/blob/main/Stats/MaxEnt/Full_MaxEnt_correct_oridist_fast.h5

Their `analyze_MaxEnt_local_extension.jl` reads the datasets
`mean_local_extensions_varying_n` and `mean_forks`, uses six times
[0,10,30,45,60,75] min, and assumes 2.6 10-kb bins/min in that analysis.
We verified the code and file metadata, but binary download failed in this session.
Upload this HDF5 to the shared Drive folder. No raw sequencing reads or large raw
simulation archive are needed for the first comparison.

Optional later controls are `Hic_only_fast.h5` and `Ori_only_fast.h5` in the same
folder. Do not obtain these first unless the main file is already available.
For error bars or bootstrap analyses, request independent ensembles or replicate
summaries; processed means alone do not establish experimental uncertainty.

The paper cites Zenodo 10.5281/zenodo.15099819; the authors' README points to
10.5281/zenodo.15099820. The archive contents/version relationship were not verified
here. Prefer the exact processed GitHub file above for this bounded task.

Run `python analysis/coupled_front/inspect_data.py <file.h5>` when it arrives.
This validates keys and records dimensions without guessing Julia/Python axis order.

## Draft reply to Raphaël (not sent)

I agree with your order: first make the NAP model understandable and reproducible,
then add torsional effects with controls. One correction is that the current NAP
model predicts protein occupancy, not chromosome extension, so we cannot yet say
that it succeeds qualitatively but fails quantitatively in the biological sense.

There is now a self-contained coupled-model implementation with conservation checks
and controls without topology-sensitive binding or without feedback. It can create
localized enrichment ahead of the fork, but feedback weakens this effect, and the
compression/extension signs still depend on the assumed mechanical response and
protein supply. That is what we should test rather than force the signs to survive.

Given the time limit, I suggest keeping this reduced model as our main exploration
and postponing MD. Our next priority is reproducing the local-extension statistic
from the authors' processed data, then making one controlled comparison rather
than adding several mechanisms. The useful file is only about 8.3 MB and is already
in their analysis repository. We should focus the reading on the replication-eviction
paper and the GapR/topoisomerase paper, carefully separating binding residence time
from occupancy recovery and mechanical relaxation. The paper overview itself should
occupy only about one minute of our talk.

## Sources

Harju et al., DOI 10.1101/2025.04.03.647011 (supplied 8 April 2025 main PDF and SI).
Arias-Cartin et al., DOI 10.15252/embj.201695513.
Guo et al., DOI 10.1016/j.cell.2018.08.029 (Harju reference 80).
Upstream analysis script blob: eff2b300cc3e2695643154c15f041117563d2ec7.
Upstream README blob: b70120bd550aa3f75e03427478e3f93ed85fda63.
