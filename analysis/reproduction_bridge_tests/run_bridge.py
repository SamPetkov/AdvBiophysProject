"""Declared small experiment grid; no search against Harju observations."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from bridge_model import equilibrium,segment_statistics,released_rank_one,force_control,quench,analytic_unconfined
HERE=Path(__file__).resolve().parent


def lookup(state,center=36,halfwidth=8):
    s=segment_statistics(state,halfwidth)
    i=int(np.flatnonzero(s['center']==center)[0])
    return float(s['mean_distance'][i]),float(s['centered_trace'][i])


def run(out=None):
    out=Path(out or HERE/'results');out.mkdir(parents=True,exist_ok=True)
    parameters=dict(n_bonds=80,separation=20.,backbone=3.,bridge=(28,44),strength=.03,transverse=0.)
    base=equilibrium(**parameters);release=equilibrium(**{**parameters,'strength':0.})
    update=released_rank_one(base,strength=parameters['strength'])
    rankerr=max(np.max(abs(update.cov-release.cov)),np.max(abs(update.mean-release.mean)))
    profiles=[]
    for sep,radial in [(0.,0.),(10.,0.),(20.,0.),(40.,0.),(20.,.05)]:
        b=equilibrium(**{**parameters,'separation':sep,'transverse':radial})
        a=equilibrium(**{**parameters,'separation':sep,'transverse':radial,'strength':0.})
        for h in [4,8,12,16]:
            s0=segment_statistics(b,h);s1=segment_statistics(a,h)
            for i,c in enumerate(s0['center']):
                profiles.append(dict(separation=sep,radial=radial,halfwidth_beads=h,center_bead=int(c),baseline_mean_distance=s0['mean_distance'][i],released_mean_distance=s1['mean_distance'][i],relative_extension=s1['mean_distance'][i]/s0['mean_distance'][i]-1,centered_trace_ratio=s1['centered_trace'][i]/s0['centered_trace'][i]))
    pd.DataFrame(profiles).to_csv(out/'bridge_profiles.csv',index=False,float_format='%.17g')
    scan=[]
    for sep in [0.,5.,10.,20.,40.]:
        for strength in [.005,.01,.02,.03,.05,.1]:
            b=equilibrium(**{**parameters,'separation':sep,'strength':strength})
            a=equilibrium(**{**parameters,'separation':sep,'strength':0.})
            scan.append(dict(separation=sep,strength=strength,released_interval_E=lookup(a)[0]/lookup(b)[0]-1,adjacent_interval_E=lookup(a,56)[0]/lookup(b,56)[0]-1))
    pd.DataFrame(scan).to_csv(out/'declared_grid.csv',index=False)
    # Constrained comparator: one balanced force amplitude, fit to exactly one mean distance.
    target,_=lookup(release)
    amp=brentq(lambda F:lookup(force_control(base,F))[0]-target,0,1,xtol=1e-13)
    forced=force_control(base,amp)
    comparisons=[]
    for h in [4,8,12,16]:
        d0,c0=lookup(base,halfwidth=h);dr,cr=lookup(release,halfwidth=h);df,cf=lookup(forced,halfwidth=h)
        comparisons.append(dict(halfwidth_beads=h,calibration_scale=h==8,bridge_release_E=dr/d0-1,matched_force_E=df/d0-1,mean_gap_percentage_points=100*(dr-df)/d0,bridge_trace_ratio=cr/c0,force_trace_ratio=cf/c0))
    pd.DataFrame(comparisons).to_csv(out/'heldout_synthetic_comparison.csv',index=False)
    # Exact OU propagation after release, then an abrupt restoration of the bridge.
    slow=1/np.linalg.eigvalsh(release.hessian[2])[0]
    end_release=quench(base,release,3*slow)
    dynamics=[]
    for stage,initial,target_state,shift in [('release',base,release,0.),('rebind',end_release,base,3.)]:
        for t in [0.,.01,.03,.1,.3,1.,3.]:
            st=quench(initial,target_state,t*slow)
            dynamics.append(dict(stage=stage,time_in_slow_mode_units=t+shift,local_E=lookup(st)[0]/lookup(base)[0]-1,adjacent_E=lookup(st,56)[0]/lookup(base,56)[0]-1))
    pd.DataFrame(dynamics).to_csv(out/'exact_quench_dynamics.csv',index=False)
    # Independent marginal sampling validates the deterministic observable, not equilibration.
    rng=np.random.default_rng(20261025);s=segment_statistics(base,8);j=int(np.flatnonzero(s['center']==36)[0])
    draws=rng.normal(size=(200000,3))*np.sqrt(s['component_variance'][j])+s['mean_vector'][j]
    ds=np.linalg.norm(draws,axis=1);sem=float(ds.std(ddof=1)/np.sqrt(len(ds)))
    mc=float(ds.mean());exact=float(s['mean_distance'][j])
    # Representative illustrative setting; no fit to Harju or physiological calibration.
    summary={'parameters':parameters,'kBT':1.,'mobility':1.,'biological_calibration':False,
      'rank_one_reassembly_max_error':float(rankerr),'local_release_relative_distance':lookup(release)[0]/lookup(base)[0]-1,
      'adjacent_relative_distance':lookup(release,56)[0]/lookup(base,56)[0]-1,
      'unstrained_adjacent_relative_distance':float(next(r['adjacent_interval_E'] for r in scan if r['separation']==0 and r['strength']==.03)),
      'adjacent_sign_transition_separation':brentq(lambda L:float(analytic_unconfined(separation=L)['relative_extension'][48]),0,20),'parameter_grid_cases':len(scan),'calibrated_force_amplitude_reduced_units':amp,
      'local_centered_variance_increase':comparisons[1]['bridge_trace_ratio']-1,
      'slow_mode_time_reduced_units':slow,
      'monte_carlo_check':{'samples':len(ds),'seed':20261025,'exact_mean':exact,'sample_mean':mc,'sample_SEM':sem,'discrepancy_in_SEM':(mc-exact)/sem},
      'spatial_limitation':'Unconfined homogeneous fixed-endpoint chain has broad compensation outside released bridge, not a localized ahead exponential.',
      'not_claimed':['GapR bridging in vivo','topological supercoiling','whole-chromosome replication','fit to Harju profiles','physical time conversion']}
    (out/'bridge_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary

if __name__=='__main__':print(json.dumps(run(),indent=2))
