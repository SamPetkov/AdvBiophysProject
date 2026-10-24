"""Small, reproducible mechanism-discrimination calculations for the Harju project.
Not fitted to Harju data; not an explicit chromosome or topological simulation.
Run: python explore.py. Requires numpy, scipy, pandas. Plots are separate.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from scipy.special import expit

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'


def fork_scaling():
    # Units are kb and minutes. Parameters are illustrative, not calibrated.
    D, kappa, tau = 2000., .3, 10.
    v=np.array([6.5,13.,26.,52.,104.])
    ell=2*D/(v+np.sqrt(v*v+4*D*kappa))
    rear=(v+np.sqrt(v*v+4*D*kappa))/(2*kappa)
    assert np.max(abs(D/ell**2-v/ell-kappa))<1e-12
    assert np.all(np.diff(ell)<0) and np.all(np.diff(v*tau)>0)
    assert np.allclose(ell*rear,D/kappa)
    assert np.allclose(rear-ell,v/kappa)
    pd.DataFrame(dict(speed_kb_min=v,ahead_load_length_kb=ell,
        local_recovery_length_kb=v*tau,same_load_rear_length_kb=rear)).to_csv(OUT/'speed_scaling.csv',index=False)
    # Recover common D and kappa from lengths at different prescribed speeds.
    estimate=np.linalg.lstsq(np.column_stack([np.ones(len(v)),-ell**2]),v*ell,rcond=None)[0]
    assert np.allclose(estimate,[D,kappa])
    return dict(D_kb2_min=D,kappa_per_min=kappa,tau_min=tau,
                fitted_D=float(estimate[0]),fitted_kappa=float(estimate[1]))


def feedback():
    a,b,gamma,j,k0,kG=1.,1.,2.,.3,.1,.8
    A,B=1.,.5
    rows=[]
    for n in np.geomspace(.015,12.,100):
        def load(q): return j/(k0+kG*q)
        def fun(q): return a*(n-q)*(1-q)*np.exp(gamma*load(q))-b*q
        q=brentq(fun,0.,min(n,1.));s=load(q)
        fq=a*(2*q-n-1)*np.exp(gamma*s)-b
        fs=gamma*a*(n-q)*(1-q)*np.exp(gamma*s)
        jac=np.array([[fq,fs],[-kG*s,-(k0+kG*q)]])
        eig=np.linalg.eigvals(jac)
        assert np.max(eig.real)<0
        C=A*q+B*s
        rows.append(dict(total_per_site=n,occupancy=q,load=s,compaction_proxy=C,
                         maximum_eigenvalue_real=float(np.max(eig.real))))
    d=pd.DataFrame(rows);d.to_csv(OUT/'feedback_titration.csv',index=False)
    # Independent integration from two different initial conditions at a fixed total.
    n=1.
    def rhs(t,y):
        q,s=y
        return [a*(n-q)*(1-q)*np.exp(gamma*s)-b*q,j-(k0+kG*q)*s]
    qeq=brentq(lambda q:a*(n-q)*(1-q)*np.exp(gamma*j/(k0+kG*q))-b*q,0,1)
    target=np.array([qeq,j/(k0+kG*qeq)])
    errors=[]
    for y0 in ([0.,0.],[.95,2.]):
        sol=solve_ivp(rhs,[0,200],y0,method='Radau',rtol=1e-9,atol=1e-11)
        assert sol.success
        errors.append(float(np.max(abs(sol.y[:,-1]-target))))
    assert max(errors)<1e-7
    qstar=(np.sqrt(B*j*kG/A)-k0)/kG
    assert 0<qstar<1
    return dict(parameters=dict(a=a,b=b,gamma=gamma,j=j,k0=k0,kG=kG,A=A,B=B),
                analytic_minimum_occupancy=float(qstar),integration_errors=errors)


def discrete_r2(n,b,rho):
    ks=np.arange(1,n)
    return b*b*(n+2*np.sum((n-ks)*rho**ks))


def sample_chain_mechanics(nsample=16000,seed=241026):
    """Exact tangent sampling for TWO discrete, free persistent chains.

    Each marginal has conditional tangent density proportional to exp(kappa*t.t').
    kappa is chosen so <t_i.t_(i+m)>=exp(-m*b/lp). A common random stream
    reduces the uncertainty of the ratio without changing either marginal.
    No excluded volume, confinement, bridges, applied force, or torsional state.
    We measure mean |R| directly, not RMS. Shortening by 10% is hypothetical.
    """
    lp=np.array([40.,70.]); step=np.array([5.,4.5])
    checkpoints=np.array([4,8,12,20,40,80,160,320,600])
    rho=np.exp(-step/lp)
    kap=np.array([brentq(lambda k:1/np.tanh(k)-1/k-r,1e-4,1e4) for r in rho])
    rng=np.random.default_rng(seed)
    t=np.zeros((2,nsample,3));t[:,:,2]=1.
    pos=step[:,None,None]*t
    rows=[]
    for m in range(2,checkpoints[-1]+1):
        u=rng.random(nsample);phi=2*np.pi*rng.random(nsample)
        co=1+np.log(u[None,:]+(1-u[None,:])*np.exp(-2*kap[:,None]))/kap[:,None]
        si=np.sqrt(np.maximum(0,1-co*co))
        e1=np.stack([-t[:,:,1],t[:,:,0],np.zeros_like(t[:,:,0])],axis=-1)
        norm=np.linalg.norm(e1,axis=-1);mask=norm<1e-10
        e1[mask]=[1.,0.,0.]; norm[mask]=1.
        e1/=norm[:,:,None]
        e2=np.cross(t,e1)
        t=co[:,:,None]*t+si[:,:,None]*(np.cos(phi)[None,:,None]*e1+np.sin(phi)[None,:,None]*e2)
        pos+=step[:,None,None]*t
        if m in checkpoints:
            r=np.linalg.norm(pos,axis=-1);mu=r.mean(axis=1);ratio=mu[1]/mu[0]
            se=(r[1]-ratio*r[0]).std(ddof=1)/np.sqrt(nsample)/mu[0]
            exact=np.array([discrete_r2(m,step[i],rho[i]) for i in range(2)])
            r2=r*r;err=(r2.mean(axis=1)-exact)/(r2.std(axis=1,ddof=1)/np.sqrt(nsample))
            assert np.max(abs(err))<5.0,(m,err)
            rows.append(dict(bare_contour_nm=m*step[0],bound_contour_nm=m*step[1],
                bare_mean_distance_nm=mu[0],bound_mean_distance_nm=mu[1],mean_distance_ratio=ratio,
                paired_ratio_standard_error=se,bare_r2_zscore=err[0],bound_r2_zscore=err[1]))
    df=pd.DataFrame(rows);df.to_csv(OUT/'free_chain_mechanics.csv',index=False)
    assert df.iloc[0].mean_distance_ratio<1 and df.iloc[-1].mean_distance_ratio>1
    return dict(seed=seed,samples=nsample,persistence_lengths_nm=lp.tolist(),steps_nm=step.tolist(),
                shortening_fraction_hypothetical=.1,long_chain_ratio_limit=float(np.sqrt(.9*70/40)),
                largest_moment_error_standard_errors=float(np.max(abs(df[['bare_r2_zscore','bound_r2_zscore']].values))))


def inverse_problem():
    R=np.array([1.,2.,10.]);F=np.array([1.,0.,0.]);p=np.array([.2,.4,.4])
    mean=p@R;var=p@(R-mean)**2;cov=p@((R-mean)*(F-p@F));vf=p@(F-p@F)**2
    residual=var-cov*cov/vf
    def expectation(h):
        pbig=.8*expit(8*h)
        return .2+(.8-pbig)*2+pbig*10
    h=1e-5;deriv=(expectation(h)-expectation(-h))/(2*h)
    assert np.isclose(deriv,residual,rtol=1e-8)
    return dict(known_contact_probability=.2,MaxEnt_mean_distance=float(mean),
                min_mean_distance=1.8,max_mean_distance=8.2,
                constrained_susceptibility=float(residual),finite_difference_derivative=float(deriv))


def toy_checks():
    # Two-clock geometry is invariant when swapping rates and rescaling amplitude.
    age=np.linspace(0,70,501)
    def e(tb,tm,A):return A*tb/(tb-tm)*(np.exp(-age/tb)-np.exp(-age/tm))
    error=float(np.max(abs(e(2.,12.,1.)-e(12.,2.,2/12))))
    assert error<1e-14
    # Counterexample to 'positive increment => more compaction': C proportional to sigma^2.
    delta=np.linspace(0,3,301);base=-1.
    relative_compaction=(base+delta)**2-base**2
    assert np.all(relative_compaction[(delta>0)&(delta<2)]<0)
    pd.DataFrame(dict(positive_increment_over_baseline_magnitude=delta,
                compaction_change_arbitrary=relative_compaction)).to_csv(OUT/'signed_load_toy.csv',index=False)
    # Exact harmonic chain with fixed fork and polar endpoints, no crowding.
    N,m,L,j=100,20,1.,10
    out=[]
    for compliance_gain in [1.,1.5,2.,3.]:
        separation=2*L*compliance_gain*j/(compliance_gain*m+N-m)
        out.append(dict(compliance_gain=compliance_gain,mean_sister_separation=separation))
    assert np.all(np.diff([x['mean_sister_separation'] for x in out])>0)
    pd.DataFrame(out).to_csv(OUT/'harmonic_separation_counterexample.csv',index=False)
    return dict(two_clock_swap_max_error=error,signed_toy_expands_for_increment_between_0_and_2=True,
                harmonic_chain_assumptions='fixed fork, polar endpoints, zero-rest Gaussian links; no excluded volume')


def main():
    OUT.mkdir(exist_ok=True)
    summary=dict(status='Illustrative analytical and numerical mechanism tests; no biological fitting.',
        fork=fork_scaling(),feedback=feedback(),chain=sample_chain_mechanics(),
        inverse=inverse_problem(),other=toy_checks())
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__': main()
