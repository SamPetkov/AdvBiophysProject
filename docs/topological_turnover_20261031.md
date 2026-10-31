# Fork-generated torsion: turnover, slowdown, and what a chromosome wake can identify

**31 October 2026 · Independent, source-informed control for `SamPetkov/AdvBiophysProject`.**

## Executive result

The previous *direct local-bending* model, after enforcing a finite GapR-inspired count, supplied substantially less local 40-kb segment-distance change than a freely fitted occupancy-to-strain coefficient. That failure does **not** bound a catalytic effect of GapR on topoisomerases. Here we quantify an alternative source of reach: one advancing fork can generate **tens of helical turns per second**. Topoisomerase removal, fork rotation/transfer, topological constraints and structural relaxation are separate dynamical processes.

This is an exact-turnover and numerical *control*, not explicit twist/writhe mechanics, an in-vivo measured superhelical-density field, a source-profile fit, or a prediction of the Harju 40-kb geometry. The quantitative conclusions below are **conditional on clearly stated retention and control-volume assumptions**.

## 1. Primary measurements versus assumptions

- **Harju et al.**, DOI [10.1101/2025.04.03.647011](https://doi.org/10.1101/2025.04.03.647011), supplied April 2025 main text Fig. 4 and supplementary §7: the **inferred** 40-kb endpoint-distance pattern extends behind forks and compresses ahead. The 16-minute illustration and 10–20-minute recovery refer to *mean chromosome geometry*. The authors propose NAP eviction and positive supercoiling; they do not explicitly simulate twist/writhe in their final coarse-grained structural model. The exact v2 main-text changes have not been reconciled in this audit.
- **Guo et al.**, *Cell* 175, 583–597.e23 (2018), DOI [10.1016/j.cell.2018.08.029](https://doi.org/10.1016/j.cell.2018.08.029), Fig. 3G and main pp. 5–8: wild-type replication progresses around **32–34 kb/min**, whereas GapR-depleted cells progressively slow, reaching approximately **12 kb/min during 60–80 min**. Their topoisomerase assays find approximately **fourfold topo-IV** stimulation of positive-supercoil relaxation and approximately **twofold Caulobacter gyrase** stimulation under selected in-vitro conditions. **These fold values are not measured ratios of whole-cell clearance after depletion.** The depleted cells also differ in initiation and gene expression. Our illustrative speed ratio 12/33 is taken across different conditions/stages, not as a matched instantaneous causal intervention.
- **Jia et al.**, *Nature Communications* 16, 10543 (2025), DOI [10.1038/s41467-025-65567-5](https://doi.org/10.1038/s41467-025-65567-5), track torque-sensitive T7 fork motion, supporting the helical pitch **about 10.5 bp/turn**. Their torque thresholds are not a calibration for *Caulobacter*.
- **van Loenhout et al.**, *Science* 338, 94–97 (2012), DOI [10.1126/science.1225810](https://doi.org/10.1126/science.1225810): plectonemes on strained 21-kb DNA both diffuse and relocate by rapid hopping. Those modes do not justify calling an effective genomic stress coefficient a measured twist or writhe diffusivity.
- **Ashley et al.**, *Nucleic Acids Research* 45 (2017), DOI [10.1093/nar/gkx649](https://doi.org/10.1093/nar/gkx649): gyrase of *B. anthracis/E. coli* can relax positive supercoils in rapid single-molecule bursts. These bursts are not an average in-vivo Caulobacter clearance rate.

**Explicit hypotheses**, not imported measurements: a fixed representative domain size $L\in\{10,100\}\,\mathrm{kb}$; a nonnegative retained fraction $0\le\alpha\le 1$ of potential helical turns injected into that domain; and linear first-order losses with separately labelled chemical removal $k_T$ and transfer/export $k_X$. A positive target excess superhelical density $\Delta\sigma=0.05$ is a sensitivity scale, **not a measured Harju strain-to-supercoiling conversion**. An unreplicated region's linking number may not be topologically fixed as a real fork advances; the variable below measures **turn-equivalents** and is not asserted to be an exact global topological invariant.

## 2. Exact winding budget

For DNA helical repeat $h=10.5\,\mathrm{bp/turn}$ and fork speed $v$ in bp/min, the maximum rate of potential generated winding is $v/h$ turns/min. Let $T$ represent the retained excess winding inventory (turn-equivalents) in an effective fixed window, and let $R$ and $X$ be cumulative topoisomerase removal and export/transfer:

$$
\dot T=\alpha\frac{v(t)}h-(k_T+k_X)T,\qquad
\dot R=k_TT,\qquad \dot X=k_XT,\qquad
\dot P=\alpha\frac{v(t)}h.
$$

With $T(0)=P(0)$ and $R(0)=X(0)=0$, **$T+R+X=P$ at all times**. This is conservation of the *model's turn-equivalent ledger*; it does not prove DNA linking-number conservation across a replication fork. If $L$ is constant, the corresponding excess density is $\Delta\sigma=hT/L$.

For constant $v$, $\alpha$ and $k=k_T+k_X>0$,

$$
\Delta\sigma(t)=\frac{\alpha v}{Lk}\bigl(1-e^{-kt}\bigr),\qquad
\Delta\sigma_\infty=\frac{\alpha v}{Lk},\qquad \tau_\mathrm{load}=k^{-1}.
$$

In the **zero-sink limiting case**, an excess $\Delta\sigma_*$ requires

$$
\boxed{t_\mathrm{build}=\frac{\Delta\sigma_* L}{\alpha v}},\qquad
\Delta Lk_*=\frac{\Delta\sigma_*L}{h}.
$$

For $v=33\,\mathrm{kb/min}$, $\Delta\sigma_*=0.05$, and $\alpha=1$, the time is **0.91 s for $L=10\,\mathrm{kb}$** or **9.09 s for $L=100\,\mathrm{kb}$**. These values are extremely sensitive to $\alpha$: at $\alpha=0.01$, they become **91 s** and **909 s (15.15 min)**. Real enzymes and transfers prevent a true no-sink experiment from being representative of sustained growth; this is a scale calculation only.

![No-sink build time versus hypothetical retention and domain](../analysis/topological_turnover/figures/01_source_clearance_scale.png)

## 3. A conditional sign reversal when GapR depletion slows the fork

Steady retained excess winding in the same domain obeys $\Delta\sigma\propto\alpha v/(Lk)$. More generally,

$$
\frac{\Delta\sigma_\mathrm{dep}}{\Delta\sigma_\mathrm{WT}}
=\frac{\alpha_\mathrm{dep}}{\alpha_\mathrm{WT}}
\frac{v_\mathrm{dep}}{v_\mathrm{WT}}
\frac{L_\mathrm{WT}}{L_\mathrm{dep}}
\frac{k_\mathrm{WT}}{k_\mathrm{dep}}.
$$

**Only when the retained fraction and domain size stay fixed**, the load increases after depletion if and only if

$$
\boxed{\frac{k_\mathrm{dep}}{k_\mathrm{WT}}<\frac{v_\mathrm{dep}}{v_\mathrm{WT}}}.
$$

Using the *reported but non-matched* Guo fork speeds gives $v_\mathrm{dep}/v_\mathrm{WT}\simeq12/33=0.364$. A hypothetical fourfold decrease in **effective total in-vivo clearance** would give a load ratio **1.45**, whereas a hypothetical twofold decrease would give **0.73**. Guo's fourfold/twofold *in-vitro enzyme stimulation* must **not** simply be substituted as the in-vivo $k$ changes; they only motivate the bracketed sensitivity comparison. Their actual activities, local abundance, fork rotation and changes in other factors are unresolved.

![Conditional stress-direction threshold](../analysis/topological_turnover/figures/02_slower_fork_threshold.png)

An **independent exact piecewise propagator** confirms this threshold for an illustrative $L=10\,\mathrm{kb}$, $\alpha=0.10$, $k_\mathrm{WT}=6\,\mathrm{min}^{-1}$ and speed step $33\to12\,\mathrm{kb/min}$. The pre-step steady $\Delta\sigma$ is $0.055$. Reducing clearance to one quarter gives $0.080$; reducing it to one half gives $0.040$. Their transient inventories satisfy the production, removal and export budget exactly to floating-point precision. These numerical values are **not physiological estimates**.

![Hypothetical depletion step](../analysis/topological_turnover/figures/03_mass_accounting_step.png)

## 4. Kinetic and geometric relaxation need not share a timescale

If local stress after source removal relaxes with time $\tau_T$, and a structural observable relaxes to the stress-dependent state over $\tau_m$, the simple linear **two-step** model yields a normalized trace

$$
\boxed{e(t)=\frac{\tau_T e^{-t/\tau_T}-\tau_m e^{-t/\tau_m}}{\tau_T-\tau_m}},\qquad e(0)=1.
$$

This is **exactly unchanged** by exchanging $\tau_T$ and $\tau_m$. Thus even perfect geometric kinetics alone do not distinguish these labels in this model. This formal observation was already present in earlier project notes; it is reused here with a quantitative helical-turn scale, not presented as new mathematics. The illustrative $\tau_T=2\,\mathrm{s}$ and $\tau_m=15\,\mathrm{min}$ show a slow structural trace despite rapid torsional relaxation. Neither timescale is measured here.

![Hypothetical fast load and slow structure](../analysis/topological_turnover/figures/04_fast_load_slow_geometry.png)

## 5. What the computation can and cannot discriminate

The entire measured stress inventory $T(t)$ only depends on the **sum** $k_T+k_X$ under this linear homogeneous model. Two parameter pairs $(k_T,k_X)=(5,1)$ and $(1,5)\,\mathrm{min}^{-1}$ have **identical** $T(t)$ for the same input yet different removal/export ledgers. This restates, in a simpler physically labelled setting, the more general ambiguity already found in the repository's spatial fork-speed model. A meaningful experiment must independently measure topo activity, parent/fork rotation, daughter precatenation or stress-sensitive reporter kinetics. Existing Hi-C-inferred geometry alone does not supply those channels.

The testable added requirement for a successful molecular explanation is therefore **joint consistency** with fork progression, effective torsional handling, NAP redistribution, and the same 40-kb mean Euclidean chromosome-distance observable. We have **not** demonstrated that this two-state effective budget produces the inferred 5% compression or 10% extension. No new Hi-C fit, confined polymer mechanics, nonlocal plectoneme transport, numerical MD or fully topology-conserving replisome simulation is claimed.

## 6. Decision for the eight-minute presentation

Use the new sign threshold and fast/slow timescale argument as **one backup or replacement slide**, not several extra slides. It directly answers a hard biological question: *why can GapR depletion both slow the source of positive torsion and impair its removal?* In an eight-minute story, the stronger current main route remains (i) Harju inference and reproduced Fig. 4C; (ii) source-grounded replication–eviction kinetics; (iii) explicit finite protein budget and mechanical-readout failure; (iv) one discriminating perturbation. This note strengthens part (iv) but does not supersede the direct geometry calculation.

## Reproducibility

```bash
python -m pip install numpy scipy matplotlib
python -W error::RuntimeWarning -m unittest discover -s analysis/topological_turnover -p 'test*.py' -v
python analysis/topological_turnover/run.py
python analysis/topological_turnover/make_figures.py
```

The calculation is standalone. Source references are hyperlinks to research papers; no third-party article PDFs are bundled. The saved results include all declared cases, an exact ledger and two independent integrators. It is **not** a full-repository test or hosted CI claim.
