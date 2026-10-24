"""Literature-screened replication-fork mechanism tests.

All new mechanistic parameters are illustrative and dimensionless. The HDF5
extraction is a descriptive reanalysis of released MaxEnt *means*, not new
experimental data. Reduced simulations here do not run the authors' MD code.
"""
from __future__ import annotations
import hashlib, json, math
from pathlib import Path
from itertools import product
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.special import gammaln, expit, logsumexp
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

ROOT = Path(__file__).resolve().parents[1]

def dump(name: str, obj: dict) -> None:
    (ROOT/'results'/name).write_text(json.dumps(obj, indent=2, allow_nan=False))

def wlc_r2(L, lp):
    """Exact zero-force WLC second moment, with a small-argument series."""
    L=np.asarray(L, dtype=float); x=L/lp
    if np.any(L <= 0) or lp <= 0: raise ValueError('Positive L and lp required')
    return np.where(x < 1e-3, L*L*(1-x/3+x*x/12-x**3/60+x**4/360),
                    2*lp*lp*(x+np.expm1(-x)))

def mechanical_scale_test():
    a,p=0.90,1.75
    x=np.geomspace(1e-3,1e4,601)
    ratio=np.sqrt(wlc_r2(a*x,p)/wlc_r2(x,1.0))
    cross=brentq(lambda z: float(wlc_r2(a*z,p)-wlc_r2(z,1)), .001,1e4)
    df=pd.DataFrame({'L_over_lp0':x,'rms_ratio':ratio})
    df.to_csv(ROOT/'results/wlc_scale.csv',index=False)
    dump('wlc_summary.json',{'contour_factor_a':a,'persistence_factor_p':p,
        'short_scale_rms_limit':a,'long_scale_rms_limit':math.sqrt(a*p),
        'crossover_L_over_lp0':cross,'crossover_if_lp0_40nm_nm':cross*40,
        'interpretation':'Free zero-force WLC RMS comparator, not measured mean extension or chromosome-scale calibration.'})
    assert np.all(np.isfinite(ratio))
    assert abs(ratio[0]-a)<1e-3 and abs(ratio[-1]-math.sqrt(a*p))<1e-3


def multiscale_data_test(source: str | Path):
    import h5py
    source=Path(source)
    with h5py.File(source,'r') as f:
        E=f['mean_local_extensions_different_n'][...]
        forks=f['mean_forks'][...].astype(int)
        ns=f['ns'][...].astype(int)
    assert E.shape==(6,6,810) and np.array_equal(ns,np.arange(1,7))
    N=405; times=np.array([0,10,30,45,60,75]); rows=[]
    offsets=np.arange(8,19)
    for ti in (2,3,4):
        fL,fR=forks[ti]
        for arm,ff,direction in [('left',fL,1),('right',fR,-1)]:
            for region,side in [('ahead',1),('behind',-1)]:
                centers=ff+direction*side*offsets
                assert np.all((centers-6>=1)&(centers+6<=N))
                if region=='ahead':
                    assert np.all((centers-6>fL)&(centers+6<fR))
                    indices=centers-1
                else:
                    assert np.all((centers+6<=fL)|(centers-6>=fR))
                    indices=np.r_[centers-1,centers-1+N]
                for ni,n in enumerate(ns):
                    ratio=E[ni,ti,indices]/E[ni,0,indices]-1
                    rows.append(dict(time_min=int(times[ti]),arm=arm,region=region,
                        endpoint_span_kb=int(20*n),relative_mean_extension=float(np.mean(ratio)),
                        n_centers=int(len(centers)),n_copy_center_pairs=int(len(indices)),
                        minimum_center_kb=int(10*centers.min()),maximum_center_kb=int(10*centers.max())))
    df=pd.DataFrame(rows)
    df.to_csv(ROOT/'results/fork_multiscale_by_arm_time.csv',index=False)
    agg=df.groupby(['region','endpoint_span_kb']).relative_mean_extension.agg(['mean','min','max']).reset_index()
    agg.to_csv(ROOT/'results/fork_multiscale_summary.csv',index=False)
    np.savez_compressed(ROOT/'data/used_maxent_arrays.npz', extensions=E, forks=forks,ns=ns,times=times)
    metadata={'source_file':source.name,'sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
        'axis_order':'half-span n, time, locus/copy','times_min':times.tolist(),
        'ns_half_span_bins':ns.tolist(),'bin_width_kb':10,'center_band_kb':[80,180],
        'selected_times_min':[30,45,60],'full_span_kb':[20,40,60,80,100,120],
        'n_arm_time_groups':6,'same_centers_at_all_scales':True,
        'summary_rule':'First average loci and daughters within each arm/time; then equal-weight the six arm/time means.',
        'warning':'These are correlated inferred ensemble means; min/max are descriptive arm/time ranges, not confidence intervals.'}
    (ROOT/'data/maxent_provenance.json').write_text(json.dumps(metadata,indent=2))
    dump('multiscale_verdict.json', {'aggregated':agg.to_dict(orient='records'),
        'all_individual_ahead_negative':bool((df[df.region=='ahead'].relative_mean_extension<0).all()),
        'all_individual_behind_positive':bool((df[df.region=='behind'].relative_mean_extension>0).all())})


def states_for(capacities: tuple[int,...], total: int):
    states=np.array([b for b in product(*[range(M+1) for M in capacities]) if sum(b)<=total],dtype=int)
    return states,{tuple(b):i for i,b in enumerate(states)}


def generator(capacities, total, kon, koff, volume=6.):
    capacities=np.array(capacities,dtype=int); kon=np.asarray(kon); koff=np.asarray(koff)
    states,index=states_for(tuple(capacities),total)
    rows=[];cols=[];vals=[]
    for j,b in enumerate(states):
        nf=total-sum(b); exit_rate=0.
        for k in range(len(capacities)):
            if nf>0 and b[k]<capacities[k]:
                dest=b.copy();dest[k]+=1
                a=kon[k]*nf/volume*(capacities[k]-b[k])
                rows.append(index[tuple(dest)]);cols.append(j);vals.append(a);exit_rate+=a
            if b[k]>0:
                dest=b.copy();dest[k]-=1
                a=koff[k]*b[k]
                rows.append(index[tuple(dest)]);cols.append(j);vals.append(a);exit_rate+=a
        rows.append(j);cols.append(j);vals.append(-exit_rate)
    Q=coo_matrix((vals,(rows,cols)),shape=(len(states),len(states))).tocsc()
    return states,index,Q


def equilibrium(states, capacities, total, kon, koff,volume=6.):
    M=np.array(capacities); nf=total-states.sum(axis=1)
    logp=nf*np.log(volume)-gammaln(nf+1)
    logp+=np.sum(gammaln(M+1)-gammaln(states+1)-gammaln(M-states+1)+states*np.log(np.asarray(kon)/np.asarray(koff)),axis=1)
    return np.exp(logp-logsumexp(logp))


def master_equation_test():
    """Exact, finite reservoir CTMC. No mean-field or Monte Carlo noise."""
    pre=(6,6,6);post=(6,12,6);total=12;V=6.;koff=np.ones(3)
    spre,ipre,Qpre=generator(pre,total,np.ones(3),koff,V)
    ppre=equilibrium(spre,pre,total,np.ones(3),koff,V)
    mean_pre=ppre@spre;occ0=mean_pre/np.array(pre)
    scenarios=[('site_doubling_only',0.,1.),('eviction_only',.5,1.),('eviction_and_ahead_affinity',.5,3.)]
    rows=[];summary={};max_resid=0.;max_db=0.;max_mass=0.
    times=np.linspace(0,12,241)
    for name,eps,affinity in scenarios:
        kon=np.array([affinity,1.,1.]);states,index,Q=generator(post,total,kon,koff,V)
        p0=np.zeros(len(states))
        for j,b in enumerate(spre):
            for survive in range(b[1]+1):
                prob=math.comb(int(b[1]),survive)*(1-eps)**survive*eps**(int(b[1])-survive)
                dest=(int(b[0]),survive,int(b[2]))
                p0[index[dest]]+=ppre[j]*prob
        peq=equilibrium(states,post,total,kon,koff,V)
        residual=float(np.max(np.abs(Q@peq)));max_resid=max(max_resid,residual)
        flow=Q@__import__('scipy').sparse.diags(peq)
        skew=flow-flow.T
        db=float(np.max(np.abs(skew.data))) if skew.nnz else 0.;max_db=max(max_db,db)
        P=expm_multiply(Q,p0,start=0,stop=times[-1],num=len(times),endpoint=True)
        max_mass=max(max_mass,float(np.max(np.abs(P.sum(axis=1)-1))))
        means=P@states; occ=means/np.array(post)
        free=total-means.sum(axis=1)
        assert np.min(P)>-1e-12 and np.min(free)>-1e-12
        cov=(peq[:,None]*states).T@states-np.outer(peq@states,peq@states)
        for ti,t in enumerate(times):
            rows.append({'scenario':name,'time':float(t),'ahead_occupancy':occ[ti,0],
                'behind_occupancy':occ[ti,1],'background_occupancy':occ[ti,2],
                'ahead_relative':occ[ti,0]/occ0[0]-1,'behind_relative':occ[ti,1]/occ0[1]-1,
                'background_relative':occ[ti,2]/occ0[2]-1,'free_protein_mean':free[ti]})
        summary[name]={'post_states':len(states),'evicted_fraction':eps,'ahead_affinity_factor':affinity,
            'max_ahead_relative':float(np.max(occ[:,0]/occ0[0]-1)),
            'time_of_max_ahead':float(times[np.argmax(occ[:,0])]),
            'immediate_behind_relative':float(occ[0,1]/occ0[1]-1),
            'stationary_relative_occupancies':((peq@states)/np.array(post)/occ0-1).tolist(),
            'stationary_ahead_background_covariance':float(cov[0,2]),
            'stationary_ahead_behind_covariance':float(cov[0,1]),
            'stationary_residual_linf':residual,'detailed_balance_max_abs':db}
        assert abs(occ[0,1]/occ0[1]-(1-eps)/2)<1e-12
    pd.DataFrame(rows).to_csv(ROOT/'results/master_equation_curves.csv',index=False)
    dump('master_equation_summary.json', {'total_proteins':total,'pre_capacities':pre,'post_capacities':post,
        'volume':V,'initial_occupancy':occ0.tolist(),'pre_states':len(spre),
        'maximum_stationarity_residual':max_resid,'maximum_detailed_balance_residual':max_db,
        'maximum_probability_normalization_error':max_mass,'scenarios':summary})
    assert max_resid<1e-12 and max_db<1e-12 and max_mass<1e-10


def feedback_test():
    """Finite pool, topology-enhanced binding and occupancy-enhanced removal."""
    j=1.;k0=.3;kG=2.;chi=1.;M=1.;V=1.;kon=1.;koff=1.;A=.60;B=1.
    def fixed(total):
        def fun(g):
            c=(total-M*g)/V;s=j/(k0+kG*g)
            return kon*c*np.exp(chi*s)*(1-g)-koff*g
        g=brentq(fun,0.,min(1.,total/M),xtol=1e-14)
        return g,j/(k0+kG*g),(total-M*g)/V
    doses=np.geomspace(.01,10,301);rows=[]
    for N in doses:
        g,s,c=fixed(N);gp=-kon*np.exp(chi*s)*(M/V*(1-g)+c)-koff
        gs=kon*c*np.exp(chi*s)*chi*(1-g)
        J=np.array([[gp,gs],[-kG*s,-(k0+kG*g)]])
        eig=np.linalg.eigvals(J)
        rows.append(dict(total_dose=N,occupancy=g,stress=s,free_concentration=c,
            mechanical_proxy=A*g+B*s,dC_dg=A-B*j*kG/(k0+kG*g)**2,
            max_real_eigenvalue=float(np.max(eig.real))))
    df=pd.DataFrame(rows);df.to_csv(ROOT/'results/feedback_dose.csv',index=False)
    threshold=(math.sqrt(B*j*kG/A)-k0)/kG
    if 0<threshold<1:
        Ncrit=brentq(lambda N: fixed(N)[0]-threshold,.01,100.)
    else:Ncrit=None
    dump('feedback_summary.json',{'parameters':dict(j=j,k0=k0,kG=kG,chi=chi,M=M,V=V,kon=kon,koff=koff,A=A,B=B),
        'occupancy_turning_point':threshold,'total_dose_turning_point':Ncrit,
        'all_equilibria_stable':bool((df.max_real_eigenvalue<0).all()),
        'minimum_C':float(df.mechanical_proxy.min()),'maximum_C':float(df.mechanical_proxy.max()),
        'proxy_warning':'C=A*g+B*s is an illustrative observation map, not measured extension. A can itself depend on observation scale.'})
    assert np.all(np.diff(df.occupancy)>0) and np.all(np.diff(df.stress)<0)
    assert df.max_real_eigenvalue.max()<0


def hybrid_bridge_test(nrep=1024,dt=.025,duration=150.,burn=30.,seed=271828):
    """OU+jump Gibbs unit test, not a chromosome or upstream MD trajectory.

Each substep preserves the intended joint Gibbs law, so the equilibrium is
unbiased by the splitting step. Dynamical correlation functions still have
splitting error. Standard errors use independent per-trajectory time averages.
"""
    k0=1.;kb=3.;eps=1.5;nu=3.;rng=np.random.default_rng(seed)
    target_p=float(expit(eps+1.5*np.log(k0/(k0+kb))))
    target_r2=3*((1-target_p)/k0+target_p/(k0+kb))
    rows=[];res={}
    for correct in [True,False]:
        name='energy_aware' if correct else 'geometry_independent_switching'
        b=np.zeros(nrep,dtype=int);r=rng.normal(size=(nrep,3))/np.sqrt(k0)
        psum=np.zeros(nrep);rsum=np.zeros(nrep);count=0
        ehalf=np.exp(-nu*dt/2)
        for step in range(round(duration/dt)):
            r2=np.sum(r*r,axis=1)
            pc=expit(eps-.5*kb*r2) if correct else np.full(nrep,expit(eps))
            b=(rng.random(nrep)<(pc+(b-pc)*ehalf)).astype(int)
            k=k0+kb*b;e=np.exp(-k*dt)
            r=e[:,None]*r+np.sqrt(-np.expm1(-2*k*dt)/k)[:,None]*rng.normal(size=r.shape)
            r2=np.sum(r*r,axis=1)
            pc=expit(eps-.5*kb*r2) if correct else np.full(nrep,expit(eps))
            b=(rng.random(nrep)<(pc+(b-pc)*ehalf)).astype(int)
            if (step+1)*dt>burn:
                psum+=b;rsum+=r2;count+=1
        pavg=psum/count;ravg=rsum/count
        if correct: pref=target_p;rref=target_r2
        else:
            pref=float(expit(eps));on=nu*pref;off=nu*(1-pref)
            mat=np.array([[2*k0+on,-off],[-on,2*(k0+kb)+off]])
            rref=float(np.linalg.solve(mat,6*np.array([1-pref,pref])).sum())
        res[name]={'binding_fraction_mean':float(pavg.mean()),'binding_fraction_se':float(pavg.std(ddof=1)/np.sqrt(nrep)),
            'r_squared_mean':float(ravg.mean()),'r_squared_se':float(ravg.std(ddof=1)/np.sqrt(nrep)),
            'analytical_continuous_target_binding':pref,'analytical_continuous_target_r_squared':rref}
        for i in range(nrep):rows.append(dict(model=name,replicate=i,binding_mean=pavg[i],r_squared_mean=ravg[i]))
    pd.DataFrame(rows).to_csv(ROOT/f'results/hybrid_replicates_dt{dt:g}.csv',index=False)
    out={'n_independent_trajectories':nrep,'dt':dt,'duration':duration,'burn':burn,'seed':seed,
        'parameters':dict(k0=k0,kb=kb,eps=eps,nu=nu),'models':res,
        'interpretation':'Static Gaussian-bridge consistency test; no explicit topology, replication, confinement, or upstream MD.'}
    dump(f'hybrid_summary_dt{dt:g}.json',out)
    for field,target in [('binding_fraction',target_p),('r_squared',target_r2)]:
        observed=res['energy_aware'][field+'_mean'];se=res['energy_aware'][field+'_se']
        assert abs(observed-target)<5*se, (field,observed,target,se)
    return out


def topology_partition_test():
    j=1.;kg=.5;kiv=.25;r=np.geomspace(.001,100,401)
    S=j/(kg+r*kiv/(r+kiv));C=r/(r+kiv)*S
    df=pd.DataFrame(dict(rotation_transfer=r,ahead_turn_load=S,behind_turn_load=C,
        ahead_removal=kg*S,behind_removal=kiv*C))
    df.to_csv(ROOT/'results/topology_partition.csv',index=False)
    assert np.max(np.abs(kg*S+kiv*C-j))<1e-12
    assert np.all(np.diff(S)<0) and np.all(np.diff(C)>0)
    dump('topology_summary.json',dict(j=j,kg=kg,kiv=kiv,
        no_rotation_limit=dict(ahead=j/kg,behind=0),
        fast_rotation_limit=dict(ahead=j/(kg+kiv),behind=j/(kg+kiv)),
        max_budget_residual=float(np.max(np.abs(kg*S+kiv*C-j))),
        warning='Common unwound-turn units and equal effective compliance; not literal chromosome-wide linking number.'))


def multiscale_window_sensitivity():
    """Secondary, declared band sensitivity; not independent statistical tests."""
    d=np.load(ROOT/'data/used_maxent_arrays.npz');E=d['extensions'];forks=d['forks'];ns=d['ns']
    rows=[];N=405
    for lo,hi in [(7,17),(8,18),(10,20),(12,22),(15,25)]:
        offsets=np.arange(lo,hi+1)
        for ni,n in enumerate(ns):
            for region,sgn in [('ahead',1),('behind',-1)]:
                groups=[]
                for ti in [2,3,4]:
                    fl,fr=forks[ti]
                    for ff,direction in [(fl,1),(fr,-1)]:
                        centers=ff+direction*sgn*offsets
                        assert np.all((centers-6>=1)&(centers+6<=N))
                        if region=='ahead':
                            assert np.all((centers-6>fl)&(centers+6<fr))
                            inds=centers-1
                        else:
                            assert np.all((centers+6<=fl)|(centers-6>=fr))
                            inds=np.r_[centers-1,centers-1+N]
                        groups.append(float(np.mean(E[ni,ti,inds]/E[ni,0,inds]-1)))
                rows.append(dict(center_band_low_kb=lo*10,center_band_high_kb=hi*10,
                    endpoint_span_kb=int(20*n),region=region,mean=np.mean(groups),
                    min_group=min(groups),max_group=max(groups),n_groups=len(groups)))
    pd.DataFrame(rows).to_csv(ROOT/'results/multiscale_window_sensitivity.csv',index=False)

def run_all(source=None):
    (ROOT/'results').mkdir(exist_ok=True);(ROOT/'data').mkdir(exist_ok=True)
    mechanical_scale_test();master_equation_test();feedback_test();topology_partition_test()
    if source is not None:multiscale_data_test(source)
    else:
        d=np.load(ROOT/'data/used_maxent_arrays.npz')
        import tempfile,h5py
        with tempfile.TemporaryDirectory() as td:
            fn=Path(td)/'reconstructed_for_replay.h5'
            with h5py.File(fn,'w') as h:
                h['mean_local_extensions_different_n']=d['extensions'];h['mean_forks']=d['forks'];h['ns']=d['ns']
            old=(ROOT/'data/maxent_provenance.json').read_text()
            multiscale_data_test(fn)
            (ROOT/'data/maxent_provenance.json').write_text(old)
    multiscale_window_sensitivity()
    hybrid_bridge_test()
    hybrid_bridge_test(nrep=1024,dt=.0125,seed=314159)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--source-h5');args=p.parse_args()
    run_all(args.source_h5)
