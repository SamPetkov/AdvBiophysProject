# Scientific selection after an adversarial check

25 October 2026. Starting commit: `291dbd959c20d0d8a87ea43df30ea96e8c7d7303`. This is an additive mathematical note, not a new biological fit or a claim of novelty.

## Recommended question

**Does the region ahead of the fork have a distinct local compaction response after common chromosome compression is separated, and can its spatial length be identified without arbitrary background and mechanical gains?**

This is not an allegation that Harju's result is an artefact. Reproduce the authors' original observable and constraint ablations first. The new contrast asks an additional question rather than replacing the original statistic. A coupled NAP/load model remains a mechanistic candidate, not a predetermined winner.

## Method and sources

The OpenAI CDC prompt motivates distinct approach families, explicit obstacles and adversarial counterexamples. First Proof Appendix A motivates checking mathematical arguments and references separately before repair. Neither source supports a biological conclusion. The benchmark instruction to assume an affirmative result is not imported here. This was one tool-assisted analysis, not an independent multi-agent run.

- CDC prompt: https://cdn.openai.com/pdf/04d1d1e4-bc75-476a-97cf-49055cd98d31/cdc_prompt.pdf
- First Proof, Appendix A, printed pp.69-71: https://cdn.openai.com/pdf/26177a73-3b75-4828-8c91-e8f1cf27aaa0/oai_first_proof.pdf
- [H] Harju et al., supplied 8 April 2025 main text, DOI 10.1101/2025.04.03.647011. [S] Supplied supplement. Later-version reconciliation is not claimed.

## 1. Speed trends do not count mechanisms

Consider one field on the full line:

$$s_t=D s_{xx}-\kappa s+J\delta(x-vt),\qquad D,\kappa,v,J>0.$$

For $\xi=x-vt$, the decaying travelling solution is

$$s(\xi)=\frac{J}{\Delta}\begin{cases}e^{\xi/b},&\xi<0,\\e^{-\xi/a},&\xi\ge0,\end{cases}\qquad
\Delta=\sqrt{v^2+4D\kappa},\quad a=\frac{2D}{\Delta+v},\quad b=\frac{\Delta+v}{2\kappa}.$$

The characteristic roots are $1/b$ and $-1/a$. Continuity and the source jump $D[s'(0^+)-s'(0^-)]=-J$ determine the amplitude. Consequently

$$ab=D/\kappa,\qquad b-a=v/\kappa,\qquad a'=-a/\Delta<0,\quad b'=b/\Delta>0.$$

A single transported field already has a narrowing front and widening wake. These identities were present in `analysis/steering/explore.py`; their consequence for mechanism identification was insufficiently emphasized. The old formulas are correct, but opposite length trends alone do not identify separate NAP and supercoiling processes.

At one speed any $0<a<b$ determines positive $\kappa=v/(b-a)$ and $D=\kappa ab$. Multiple speeds can falsify the constant-coefficient null through its invariants, provided the readout and parameter covariation are controlled. Harju's 50-100 kb ahead interval is an averaging window, not a measured exponential length [H p.7]. Six snapshots are not a controlled speed-intervention series [S 2.1].

## 2. Mechanical memory changes what is measured

For $\tau_m e_t+e=A s$, let $c=v\tau_m$. The causal travelling response is

$$e(\xi)=\frac A c\int_\xi^\infty e^{-(y-\xi)/c}s(y)\,dy.$$

For unit source amplitude and positive gain, the ahead profile is $e/A=a e^{-\xi/a}/(a+c)$. Behind, for $c\ne b$,

$$e/A=\frac b{c-b}(e^{\xi/c}-e^{\xi/b})+\frac a{a+c}e^{\xi/c}.$$

At $c=b$ the continuous limit is $e/A=e^{\xi/b}[a/(a+b)-\xi/b]$. The ahead tail remains $a$; the rear tail becomes $\max(b,c)$. Thus the unfiltered tail-product identity need not hold for a geometric readout. Independent quadrature checks the formula, including the equal-length limit.

Finite-support nonnegative spatial averaging preserves an exponential tail outside the source-overlap region, but the actual mean Euclidean segment distance is not automatically a linear convolution. That observation map remains a separate physical obligation.

## 3. Sign preservation and a background counterexample

A nonnegative source, nonnegative Green function, positive-gain causal response and nonnegative averaging preserve sign. Relative to a correctly removed background, this model class cannot give positive extension on one side and negative extension on the other. This is not a general theorem that two molecular mechanisms are required: signed fields, non-monotone/spatially varying readouts, sign-changing kernels and background mismatch escape the assumptions.

The paper defines $E_n=\langle d_n\rangle_t/\langle d_n\rangle_0-1$ [H Eqs.3-4]. Suppose synthetically that

$$\langle d_n\rangle_t/\langle d_n\rangle_0=G(t)[1+A e(\xi)].$$

Choose $G=0.9$, $A=0.6$, $D=2000$ kb$^2$/min, $\kappa=0.3$/min, $v=26$ kb/min, $\tau_m=10$ min. The mean initial-relative response is -6.337% in 0-100 kb ahead and +4.349% in -100-0 kb behind. Yet the single fork-local response is nonnegative everywhere; the negative contribution is common contraction. This is not fitted to Harju and does not demonstrate physiological plausibility. Global compaction is already discussed for the authors' mechanistic simulations [S 7.4]; its presence in real or inferred chromosomes must be checked, not assumed.

Let $R_n=1+E_n$ and form

$$C_n(i,t)=R_n(i,t)/R_{n,\mathrm{ref}}(t)-1.$$

If $R_n=G(1+h_n)$ and the reference has $h_{n,\mathrm{ref}}=0$, then $C_n=h_n$ exactly. Otherwise the result is $(1+h_n)/(1+h_{n,\mathrm{ref}})-1$. Use several predeclared, endpoint-safe, unreplicated reference bands and retain the original statistic. A contaminated reference is not an innocuous detail.

## 4. Eliminate unknown amplitude and constant background

Suppose the observed profile, outside the finite source region, is $f(x)=B+A e^{-x/\ell}$. Consecutive width-$w$ window means have the form

$$m_j=B+Q r^j,\qquad r=e^{-w/\ell},\quad Q=A(\ell/w)e^{-d/\ell}(1-r).$$

For a nonflat profile,

$$r=\frac{m_2-m_1}{m_1-m_0},\qquad \ell=-\frac w{\log r}.$$

Both nuisance parameters cancel. Additional windows test the same geometric progression rather than receiving new fit parameters. Cumulative averages at widths $w,2w,\ldots$ convert to adjacent means through $m_j=(j+1)M_{j+1}-jM_j$. They are correlated. Flat profiles and ratios near 0/1 are ill-conditioned; use a covariance-aware fit for real noisy data, not the ratio alone. Keep microscopic endpoint separation fixed while varying the averaging interval [H Eq.3; S Fig.S12].

For a same-sign positive mixture of exponentials, positive differences satisfy $d_j=m_j-m_{j+1}=\sum_k W_k r_k^j$ with $W_k>0$. Cauchy-Schwarz gives $d_{j+1}^2\le d_jd_{j+2}$, hence successive difference ratios are nondecreasing. A single rate gives equality; signed mixtures need not obey it. Rates do not count molecular mechanisms.

The synthetic 80-kb example recovers 80.00000000000006 kb with nonzero background and negative amplitude. This is an implementation check, not an empirical estimate.

## 5. Selection and empirical next step

| Candidate | Current assessment |
|---|---|
| Opposite speed trends establish two mechanisms | Rejected as an identification claim; one-field rival exists |
| Distinct ahead compaction after background control | Strongest next data question; untested on original profiles |
| Background/gain-free spatial shape test | Derived and checked synthetically; directly supports that question |
| Coupled NAP/load feedback | Useful existing mechanism model, still conditional on mechanics and supply |
| Occupancy-to-geometry mechanics | Important parallel branch; free-chain calculation is not confined chromosome calibration |
| Ensemble robustness | Potentially strong, but real configuration samples are still needed |
| Local-to-global segregation | Conditional-mean toy only; no new confined replication MD |

Obtain the processed HDF5, check axes and strand treatment against the authors' code, reproduce the original curves, compare matched-background contrasts, and fit/test unused windows or times. Compare full, Hi-C-only and origin-only inference: the supplement already distinguishes pattern robustness from recovery robustness [S 7.3]. Do not infer experimental uncertainty from processed means or Monte Carlo variability alone.

The binary download was attempted again but failed here. No original structural curve, normalization artefact or causal mechanism has been empirically established in this pass. The analytical work does not need to wait for the file, but the biological verdict does.

## Talk

One minute for Harju; approximately seven for one question, the one-field rival, a robust observation-level test, and the empirical outcome when available. Until that outcome exists, present the mathematical result and proposed discriminator explicitly as such. The broader paper may include the other scientific branches. Do not claim a complete mechanism or novelty for elementary Green-function, convolution or log-convexity identities.

## Executed checks

Twelve tests passed locally. They cover the source jump, length identities/trends, an independent finite-difference solve, causal quadrature and equal-rate limit, positivity, the baseline counterexample and reference contamination, length recovery and held-out windows, cumulative-window conversion, mixture log-convexity and delayed-tail contamination. See `analysis/mechanism_discrimination/README.md` for commands. Existing scientific data, model code and deck files are unchanged by this additive note.
