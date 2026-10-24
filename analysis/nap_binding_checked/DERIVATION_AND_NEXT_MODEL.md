# A self-contained account of Part 6

## 1. Binding variables and a replication event

For compartment i, S_i is binding-site capacity, B_i the number of bound binding
entities, F_i free entities, and V_i compartment volume. A binding entity must be
defined consistently (for example a protein complex, not interchangeably a monomer).
For independent binding sites the mean-field mass-action rate is

$$R_i=k_{on}(F_i/V_i)(S_i-B_i)-k_{off}B_i.$$

Away from the fork,

$$\dot B_i=R_i,\qquad \dot F_i=-R_i+D_{eff}(\Delta F)_i+P_i.$$

For equal volumes and reflecting boundaries, sum over compartments to obtain

$$\frac{d}{dt}\sum_i(B_i+F_i)=\sum_iP_i.$$

At the replication event the code uses pre-event B_i^- to set

$$S_i^+=2S_i^-,\quad B_i^+=(1-\epsilon)B_i^-,\quad
F_i^+=F_i^-+\epsilon B_i^-.$$

Consequently protein is conserved by the event and the mean occupancy per
daughter-equivalent site becomes

$$\theta_i^+=\frac{1-\epsilon}{2}\theta_i^-.$$

This is site dilution plus eviction, not an elastic deformation formula.
The local ODE integrator is an exact Riccati solution with T_i=B_i+F_i held fixed:

$$\dot B_i=(k_{on}/V_i)(T_i-B_i)(S_i-B_i)-k_{off}B_i.$$

The script splits this local reaction with reflecting discrete diffusion. Fork
events remain discretized in space and time. All positivity and numerical checks
here concern the positive-rate, positive-volume parameter regimes actually run.

## 2. Infinite travelling front: a different model

The analytical model is unsaturated and posed on an infinite effective exchange
coordinate. Its densities are c (free) and b (total bound across all copies).
Ahead of a fork moving at speed v, binding coefficient is a; behind it is 2a.
The dissociation coefficient is k and the free-density diffusivity is D.
Between events,

$$\partial_t b=a_jc-kb,\qquad
\partial_t c=D\partial_x^2c-a_jc+kb.$$

In xi=x-vt, addition and integration give

$$D c'+v(c+b)=vC_0(1+q),\qquad q=a/k,$$

where C_0 is far-ahead free density. At the interface, c is continuous,

$$b(0^-)=(1-\epsilon)b(0^+),\qquad
J(0^+)-J(0^-)=\epsilon v b(0^+),\quad J=-Dc'.$$

The flux jump follows from conservation, not an extra source of protein.
The far-behind free density is C_0(1+q)/(1+2q). Thus this particular steady
travelling front does not recover the original per-copy occupancy far behind.
The domain has infinite total protein; local conservation does not make it a
finite closed-pool model.

Set z=k xi/v, chi=Dk/v^2, u=c/C_0, w=b/C_0. The nonconstant modes in each
region satisfy

$$\chi\lambda^2+(1-\chi)\lambda-(1+q_j)=0,$$

where q_j=q ahead and 2q behind. Use the negative root ahead and positive root
behind so that the solutions remain bounded. Continuity and the bound-protein
jump give the unique amplitudes. Define

$$m=\frac{\sqrt{(1+\chi)^2+4\chi q}-(1+\chi)}{2},$$
$$r=\frac{\chi-1+\sqrt{(1-\chi)^2+4\chi(1+2q)}}{2},\quad
\epsilon_c=\frac{r}{1+2q}.$$

Then

$$u(0)=1+\frac{q(\epsilon-\epsilon_c)}{1+r+(1-\epsilon)m}.$$

Since 0<m<q and the denominator is positive, an ahead surplus occurs exactly when

$$\epsilon>\epsilon_c
\quad\Longleftrightarrow\quad
\chi<\frac{\epsilon[1+\epsilon(1+2q)]}{1+\epsilon}.$$

This threshold is specific to this model. With q=1, chi=0.5, epsilon=0.5, the
threshold is epsilon_c=1/3; the bound density immediately ahead is 1.0218634
of baseline. The immediate per-copy bound density behind is 0.2554658 of baseline.
No structural strain is calculated.

## 3. Why a well-mixed pool does not select the region ahead

Two unreplicated sets of identical sites with identical initial occupancy and
rates see the same c(t):

$$\dot\theta_j=k_{on}c(t)(1-\theta_j)-k_{off}\theta_j.$$

Their difference obeys

$$\frac{d}{dt}(\theta_1-\theta_2)
=-[k_{on}c(t)+k_{off}](\theta_1-\theta_2).$$

Hence equal initial occupancies remain equal. An eviction pulse may enrich all
unreplicated DNA transiently; it cannot distinguish ahead from the rest without
an additional spatial or affinity asymmetry. The later finite-state master
equation obeys the corresponding exchange symmetry, which the rerun checks.

## 4. Occupancy is not the measured geometry

The Harju observable is an ensemble mean of segment distances relative to the
same locus at t=0:

$$E_n(i,t)=\frac{\langle |r_{i+n}-r_{i-n}|\rangle_t}
{\langle |r_{i+n}-r_{i-n}|\rangle_0}-1.$$

A relation E=-g(theta/theta_0-1), g>0, is an extra constitutive assumption, not
a consequence of protein conservation. A common gain, matching windows, and a
matched regime would make occupancy surplus/deficit ratios relevant to structural
ratios. Those assumptions have not been calibrated in Part 6.

## 5. A tractable coupled extension, already prototyped on 13 October

Let g be occupancy and s>=0 an effective topoisomerase-accessible positive-load
variable. The later report uses a finite pool and the illustrative equations

$$\dot g=k_{on}\frac{N-Mg}{V}e^{\gamma s}(1-g)-k_{off}g,$$
$$\dot s=j-(k_0+k_Gg)s.$$

This is a local feedback module, not a complete spatial replication model, and
s is not automatically signed superhelical density, torque, twist, or writhe.
Its steady load is s_*=j/(k_0+k_Gg_*). With an assumed compaction proxy
C=A g+B s, where A,B>0,

$$\frac{dC_*}{dg_*}=A-\frac{Bjk_G}{(k_0+k_Gg_*)^2}.$$

The point is a testable competition between direct mechanics and load removal,
not an established physiological response curve. A spatial extension must specify
fork-generated load, its transport, boundaries, and the mapping to polymer forces.

For a controlled linear ahead-load calculation with constant removal kappa and
constant fork speed v, an assumed decaying steady profile obeys

$$D_s s''+v s'-\kappa s=0,\quad x>0,$$

and has length

$$\ell_+=\frac{2D_s}{v+\sqrt{v^2+4D_s\kappa}}.$$

This calculation assumes specified boundary injection; it is not a fit or an
explicit twist/writhe simulation. It illustrates a parameter-linked prediction
that can be checked at held-out fork speeds or removal rates.

## 6. What an MD comparison can establish

A hybrid particle/occupancy model can test whether a physically stated mechanical
coupling converts kinetic occupancy changes into the same distance observable.
Merely imposing the desired local spring profile does not independently establish
the mechanism: that profile was supplied as an input. A passive binding model
needs energy-consistent transition-rate ratios; an active model needs its drive
stated. A centerline bead-spring model without twist variables is not an explicit
supercoiling model, even when its springs are shortened near the fork.

The initial deliverable should therefore be a calibrated or explicitly conditional
kinetic comparison with held-out predictions. Whole-chromosome torsional MD is an
optional later implementation, not required to obtain a defensible seminar result.
