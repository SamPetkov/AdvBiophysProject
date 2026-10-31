# When the fork responds: speed, removal and load export

31 October 2026. Additive analysis on verified baseline `f60b104a75a3bdaa04ce2e0e81d1aca5820a1aa8`. This does not replace the existing source-profile benchmark or NAP kinetics.

## Question and result

The earlier recruitment pilot prescribes replication speed. Here we ask what changes when the advancing fork is itself slowed by the load that it generates. A conservative local model shows two effects: inhibition can produce a lower peak but broader load profile than a matched fixed-speed control; and a parent-side plateau can be sustained by export rather than enzymatic removal. An exact family of different transport/removal/export parameters has the same entire parent profile and fork speed.

These are conditional effective-load results, not fits to Harju, not a new universal law, and not predictions of chromosome extension. No protein occupancy or three-dimensional geometry is evolved in this module.

## 1. Primary-source motivation and limits

**Harju et al.** (DOI 10.1101/2025.04.03.647011), supplied April 2025 main text, pp. 8–9 and SI section 2.2: positive torsion generated during replication, its removal, and the possibility of a plateau motivate a balance calculation. The paper infers mean fork positions using the 30, 45 and 60 min data; it does not calibrate a force–speed relation. Its distance statistic is distinct from our load field. The v2/version-reconciliation limitation remains unchanged.

**Guo et al.** (Cell 2018, DOI 10.1016/j.cell.2018.08.029), Fig. 3 and printed p. 5: synchronized Caulobacter experiments show progressively slower elongation after GapR depletion. Their assay also changes initiation. This is motivation for allowing speed to vary, not permission to attribute all effects to one stress-dependent rate or to fit our model to their quoted speeds.

**Jia et al.** (Nature Communications 16, 10543, published 26 November 2025; DOI 10.1038/s41467-025-65567-5), Results and Fig. 1 description: a T7 replisome assay measures torque-dependent progression and distinguishes velocity with and without pauses. Main publisher text was read; the PDF text was available but the requested web screenshot failed. No figure digitisation, source-data fit or supplement audit is claimed. Its T7 torque scale is not transferred to Caulobacter.

**Retzer et al.** (Science Advances 12, eadx4089, 2026; DOI 10.1126/sciadv.adx4089), abstract and indexed primary main-text passages: T7 rotation can accompany ongoing synthesis, altered pausing and reduced processivity. This motivates treating transfer out of the parent region separately from chemical removal. It does not calibrate the export parameter below; full supplementary material was not inspected here.

The competing observations reinforce a limit: measured coarse progression, instantaneous stepping speed, replisome rotation and torque are different variables. Neither source establishes our exponential or hyperbolic motor law.

## 2. A moving-boundary balance

Let X(t) be the fork's genomic position and y=x-X(t)>=0 distance ahead. Let u(y,t)>=0 be effective load normalised by an unspecified motor-sensitivity scale. Time is measured in min and y in kb. For a single local moving window, assume

$$\partial_tu=D\partial_y^2u+v(t)\partial_yu-\kappa u,\qquad v(t)=v_0\Phi(u(0,t)).$$

The two tested hypothetical responses are Phi(s)=exp(-s) and Phi(s)=1/(1+s). D>0, kappa>=0 and v0>0 are constants. The field is not identified with twist, writhe, torque, superhelical density, or linking number. It is therefore an effective-load accounting model, not topological conservation of a real chromosome.

Define the flux in fork coordinates

$$J=-D u_y-vu.$$

The boundary rule is

$$J(0,t)=qv(t)-\eta v(t)u(0,t),\qquad 0\leq\eta\leq1.$$

Here q is injected load per replicated kilobase; **qv**, not a fixed per-time source, drives the model. Eta is a declared fraction of swept load exported from the parent region to an unresolved daughter channel. Eta=0 retains all swept load in the parent. Eta=1 exports all of it. Neither value is inferred experimentally. It is not the fraction of polymerase turns converted into actual precatenanes.

For M=int u dy, with no far-boundary flux,

$$\dot M=qv-\kappa M-\eta v u(0,t).$$

The code integrates separate production, removal and export ledgers. Export is retained in a cumulative record; it is not destroyed and no daughter conformation is calculated. In laboratory coordinates the same boundary reads -D*u_x=qv+(1-eta)*v*u(0). The moving-boundary term cannot be omitted or counted twice.

This is a locally homogeneous, one-fork approximation. The simulated domain moves with the fork and has a remote reflecting boundary. It is not the complete shrinking interval between two forks, and its 120-minute controls are not simulated Caulobacter cell cycles.

## 3. Exact travelling solution and uniqueness

For constant speed, the decaying half-line solution is

$$U(y)=s_f\exp(-y/\ell),\qquad
\ell=\frac{2D}{v+\sqrt{v^2+4D\kappa}},\qquad
s_f=\frac{qv}{\kappa\ell+\eta v}.$$

The identity D=v*ell+kappa*ell^2 verifies the characteristic equation. Substitution in the boundary condition gives qv=kappa*s_f*ell+eta*v*s_f, which is also the integrated steady budget.

For kappa>0 and q>0,

$$s_f(v)=\frac{q}{\eta+\tfrac12[\sqrt{1+4D\kappa/v^2}-1]}$$

is strictly increasing in v>0. If Phi is continuous, positive and strictly decreasing, with Phi(0)=1, then v-v0*Phi(s_f(v)) increases strictly from a negative limit to a nonnegative value on (0,v0]. Hence there is exactly one positive travelling fixed point. This is a uniqueness result, not a general proof of nonlinear PDE stability; convergence was checked only in the declared simulations.

For eta>0, s_f<q/eta at positive removal. At kappa=0 the exact solution becomes

$$s_f=q/\eta,\qquad v=v_0\Phi(q/\eta),\qquad \ell=D/v.$$

All ongoing production is then exported. By contrast, with kappa=eta=0 and q>0, no finite positive-speed steady state can satisfy the integrated budget. For our smooth motor laws a finite load does not produce an exact hard stall; loss of a finite steady state is not a prediction of the finite experimental stall torque.

## 4. Matched inhibition control

All numerical values are illustrative: D=2000 kb^2/min, v0=26 kb/min, q=0.8, baseline kappa=0.1/min. The reference speed is first determined self-consistently. The fixed-speed comparison retains that **loaded reference speed**, not v0. Both comparisons then reduce kappa tenfold, leaving q and all other parameters unchanged.

| No-export control (eta=0) | Speed (kb/min) | Peak load | Decay length (kb) |
|---|---:|---:|---:|
| Reference | 10.7574 | 0.88250 | 97.5174 |
| Inhibition, speed fixed | 10.7574 | 5.32438 | 161.6326 |
| Inhibition, regulated speed | 5.18886 | 1.61158 | 257.5781 |

Allowing slowing therefore decreases the inhibited peak by about 69.7% and increases its decay length by about 59.4% compared with the matched fixed-speed control. Both remain elevated relative to the reference. These are effective-load profiles, not strains or fits.

With eta=1, the corresponding reference is 15.4746 kb/min, peak 0.51890 and length 83.8306 kb. After tenfold inhibition the fixed-speed result has peak 0.74245 and length 119.9468 kb; the regulated result has speed 12.6639 kb/min, peak 0.71934 and length 142.0052 kb. Thus the comparison is not restricted to the no-export example, although its magnitude depends strongly on that assumption.

The full analytic grid includes 972 settings: two motor laws, three export fractions, 81 removal rates, and fixed versus regulated speed. It is a declared parameter sweep, not a parameter-space probability or biological calibration.

## 5. A full parent profile and speed still do not determine the exit route

Suppose one observes a steady speed v, amplitude s_f and decay length ell, and q is known. For any alternative eta' with q/s_f >= eta', define

$$\kappa'=\frac v\ell\left(\frac q{s_f}-\eta'\right),\qquad
D'=v\ell+\kappa'\ell^2.$$

Then the entire parent profile, its inventory, and the motor law give exactly the same observables. Only the split between enzymatic removal and export changes. This is structural non-identifiability when D, kappa and eta are all unconstrained. Independent transport or export information would reduce the ambiguity; it is not claimed when D is known.

For example, the reference model (D,kappa,eta)=(2000,0.1,1) and (3297.2435,0.2845936,0) have the same speed 15.4746, peak 0.51890 and length 83.8306. Their removal rates are respectively 4.34995 and 12.37967 in effective-load amount per min; only the first exports load. Five equivalent cases are retained in the results.

A plateau in parent load alone therefore cannot establish that local topoisomerase removal balances all production. Harju's structural plateau is not itself a load measurement, so this statement is a conditional control on a proposed interpretation, not a demonstrated error in its inference.

## 6. Numerical verification and executed scope

The independent spatial discretisation is a conservative finite-volume boundary-value solver using exponential-fit drift–diffusion fluxes. It does not insert the analytic exponential as its solution. Reaction, boundary export and the speed fixed point are solved independently.

Executed: 32 spatial-refinement runs (128,256,512,1024 intervals), eight far-boundary controls at fixed mesh size, 24 intervention trajectories at three spatial resolutions, and four independent BDF/Radau integrations. The 1024-interval maximum relative profile discrepancy from the half-line formula is 2.08e-5; the largest relative transient budget residual is below 1e-14. The largest independent-integrator profile discrepancy is 2.39e-10. These quantify the declared controls, not universal continuum error bounds.

Thirty-two new tests pass with RuntimeWarning treated as error. Tests cover positivity, budgets, scale limits, exact profile ambiguity, no-exit incompatibility, motor alternatives, matched controls, flux identities, steady initial conditions and independent integration. Previously retained project suites were not rerun; no hosted-CI claim is made. The clean packaged module must run without any older project checkout.

## 7. Implication for the research and the eight-minute talk

Keep the existing main narrative: source reproduction, conservative recruitment, physical readout and a discriminating test. This new control is backup material unless it replaces a weaker speed-only argument. It answers a likely question: 'Does changing topoisomerase activity change only relaxation?' In this model it also changes speed, source strength, spatial width and the exported burden.

The next integrated test should retain the existing structural benchmark, use the observed fork progression as an independently measured condition, and constrain the fate of parent load. Do not retune q, a motor law and an arbitrary geometry gain independently at each time. This module has not yet been coupled back to NAP occupancy or fitted to the 40-kb distance statistic.

## Reproduce

See `analysis/fork_speed_feedback/README.md`. All CSVs and source hashes are retained. The report PDF and dark figures accompany the Drive release. Earlier models, source data, figures and the visual presentation are preserved.
