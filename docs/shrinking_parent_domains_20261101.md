# Fork-associated load: a shrinking parent versus a short local domain

**1 November 2026.** New bounded extension to `analysis/topological_turnover`, after GitHub commit `7b6d22461eac6e047383ec3f33070abf65068061`. The completed code is in [`analysis/shrinking_parent/`](../analysis/shrinking_parent/README.md). This note concerns the replicating *Caulobacter crescentus* chromosome, not another research project.

## Scientific question and evidence levels

Harju et al. infer an extension-behind/compression-ahead response using a mean **3D Euclidean distance between genomic endpoints**, with a representative endpoint separation of 40 kb. Main Fig. 4D shows an approximately time-independent average **geometric** compression ahead of the replication forks after early times. Their mechanistic simulations implement local compression through changed spring properties; neither the inferred distance nor its plateau is a direct measurement of positive excess linking number. Source: [Harju et al. (2025), DOI 10.1101/2025.04.03.647011](https://doi.org/10.1101/2025.04.03.647011), main Eqs. (3)-(4), Fig. 4, SI §7.2 and §7.4.

Previous work calculated a constant-length control volume of turn-equivalents and showed that GapR-dependent changes in fork speed and clearance can have opposing effects. **Its domain length was held fixed.** Here we test a distinct, often implicit hypothesis: that excess torsion mixes across **the entire unreplicated parental interval**, which is shortened by *both* replication forks. Compare this with a hypothetical local fixed-length compartment next to a fork. These are competing assumptions, not two fits of the same physical model.

[Postow et al. (2001), PNAS 98, 8219–8226, DOI 10.1073/pnas.111006998](https://doi.org/10.1073/pnas.111006998) explicitly discuss positive supercoils ahead, precatenanes behind and the physical role of domain barriers. Their arguments provide prior biological context; *E. coli* domain numbers in that paper are not calibrated *Caulobacter* domain lengths. [Guo et al. (2018), Cell 175, DOI 10.1016/j.cell.2018.08.029](https://doi.org/10.1016/j.cell.2018.08.029) demonstrate a GapR-topoisomerase connection and altered fork progression, but not the parameters below.

## Moving-domain mass balance

Let the two forks each move at the declared *genomic-coordinate speed* `v` (kb/min), and let `L` (kb) be the remaining unreplicated interval:

\[
L(t)=L_0-2vt,\qquad t<L_0/(2v).
\]

Let `T` be **excess turn-equivalents retained in that whole interval**, not a rigorously defined linking number of the branched DNA. Each fork potentially generates `1000 v / h` turns/min for a declared helix repeat `h=10.5` bp/turn. Suppose a fraction `alpha` is admitted to this parent control volume. Let `k_T` represent enzymatic removal, `k_X` other clearance/export, and `eta` the fraction of excess turn-equivalents carried out when unit length of the parent region is swept past the fork. All these quantities are **hypotheses**, not measured coefficients.

\[
\begin{aligned}
J &= \frac{2\alpha\,1000 v}{h}, \quad A(t)=\frac{2v}{L(t)},\\
\dot T &= J -(k_T+k_X)T-\eta A(t)T,\\
\dot R &= k_TT,\quad \dot X=k_XT,\quad \dot S=\eta A(t)T,\quad \dot P=J,\\
T(t)+R(t)+X(t)+S(t)&=T(0)+P(t).
\end{aligned}
\]

`R` is cumulative enzymatically removed excess, `X` other exported excess, and `S` excess routed away with swept DNA. The final equality is an **exact balance of the effective inventory**. It is *not* a conservation law for molecular `Lk` in a replicating, two-fork branched chromosome.

Define excess superhelical-density proxy `s(t)=hT(t)/(1000L(t))`. Since `dL/dt=-2v`, differentiating the quotient yields

\[
\boxed{\frac{ds}{dt}=\frac{2v}{L(t)}\bigl[\alpha+(1-\eta)s\bigr]-(k_T+k_X)s.}
\]

The `(1-eta)` term matters: assuming that all previously stored excess is exported with the swept base pairs (`eta=1`) exactly cancels geometric concentration of that old inventory, whereas `eta=0` retains it in a shrinking parent segment.

## Exact limits and a conditional prediction

At zero enzymatic/other clearance and constant `v,alpha,eta`, for `eta<1`:

\[
s(L)=\left[s_0+\frac{\alpha}{1-\eta}\right]\left(\frac{L_0}{L}\right)^{1-\eta}-\frac{\alpha}{1-\eta}.
\]

For complete swept-load export (`eta=1`), its continuous limit is

\[
\boxed{s(L)=s_0+\alpha\log(L_0/L).}
\]

These relations can diverge as the parent disappears; the model is *not* used to predict termination, where topology, fork rotation and joining become essential. The independent numerical ODE recovers these exact limits.

To keep `s=s_* > 0` **instantaneously flat** under constant speed and retention, the required total clearance obeys

\[
\boxed{k_T(t)+k_X(t)=\frac{2v}{L(t)}\left(\frac{\alpha}{s_*}+1-\eta\right).}
\]

Thus the required clearance increases as `1/L` unless retention, speed, export fraction or the structural interpretation changes. For a declared `L0=4050 kb` and `v=25 kb/min/fork`, `L(30)=2550 kb`, `L(45)=1800 kb`, `L(60)=1050 kb`: the instantaneous clearance needed at 60 min is **2550/1050 = 2.429 times** the value at 30 min, with the other coefficients held fixed. This is **not** evidence that cellular topoisomerase activity increases 2.429-fold.

## Numerical contrast and tests

Take the illustrative values `alpha=0.01`, `k_T=0.1/min`, `k_X=0`, `L0=4050 kb`, `v=25 kb/min` and zero initial excess. Normalize each trajectory by its own value at 30 min, thereby comparing **shapes and not absolute amounts**. The executed models give:

| Hypothesis | s(60)/s(30) | Explanation |
|---|---:|---|
| Whole shrinking parent; complete swept-load export (`eta=1`) | **2.147** | Constant clearance does not offset shrinking parent length |
| Whole shrinking parent; no swept-load export (`eta=0`) | **2.549** | Stored stress concentrates as DNA is swept away |
| Fixed 10-kb domain next to a fork | **1.050** | The separate constant-length moving-window comparator approaches a local steady state |

The fixed-domain hypothesis is not a literal 10-kb topological barrier measurement; its source is from one fork, and it does not evolve all chromosome domains or their boundaries. Their amplitudes were **not matched**: the plotted curves were independently normalized at 30 min. Across a declared grid of four total-clearance rates (`0.02,0.05,0.1,0.2 /min`) and sweep export fractions (`0,0.5,1`), the whole-parent `s(60)/s(30)` ratio ranges from **2.147 to 3.761**. Every case and its exact inventory ledger is retained.

`test_model.py` exercises **17 passing tests**, including closed-form zero-clearance solutions, an independent Radau integration of the density ODE versus a DOP853 integration of the inventory ledger, conservation and positivity, error-refinement, exhaustive-domain rejection, alternative removal/export decompositions and zero-speed limits. The reported local conservation residual is computed at all sample times; this is a deterministic solver check, not a biological confidence bound. The full earlier repository suite was **not rerun**.

## Adversarial interpretation and relation to the paper

The result is a **conditional consistency test**, not a proof of domain barriers. In the strict well-mixed shrinking-parent hypothesis, a time-independent clearance/retention combination does not naturally yield a flat *effective-load* density. A short local fork domain can approach a plateau with constant rates. But Harju's near-fork plateau is a **geometric response inferred from Hi-C**, and can remain flat even while stress grows if its constitutive response saturates. Changing effective domain boundaries, increasing clearance or reducing retention also changes the conclusion. Moreover the whole-parent topological assumption may be especially unrealistic precisely because the chromosome is partitioned by barriers.

The prior literature already discusses shrinking parental DNA, fork rotation and domain barriers. **The moving-volume balance is standard physics and should not be advertised as a new theorem.** Our useful addition is a reproducible, source-aware quantitative control exposing which assumption is needed to interpret our earlier constant-window model.

## Research and presentation decision

Retain the current 8-minute talk's main sequence: source-paper result and reproduction, conservative binding/recruitment, then **one** mechanically explicit result with its limitation. Put this new global-versus-local comparison in **backup** or use it instead of a less informative fork-speed-only calculation. One sentence for questions: "A constant load in a short local domain is a different hypothesis from uniform load in the entire shrinking parent; the latter needs time-varying clearance or another compensation to keep its stress density flat."

Next high-value work is to extract *genuine multi-scale* Harju mean-distance profiles or configuration ensembles from their released data, and calculate the same 3D Euclidean observable from a topology-sensitive polymer with independent protein-count constraints. Do not call model-turn density a chromosome-distance prediction.
