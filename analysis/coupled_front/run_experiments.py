"""Reproduce controls, finite scan, refinement, and plots. No biological fitting.
Run from any directory: python analysis/coupled_front/run_experiments.py
"""
from pathlib import Path
from dataclasses import replace
import json, hashlib, platform, sys
import numpy as np
import pandas as pd
import scipy
from model import Params, simulate

HERE=Path(__file__).resolve().parent

def run(out=HERE/'results', make_plots=True):
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    p=Params()
    cases={
        'NAP_only':replace(p,injection=0),
        'load_only':replace(p,affinity=0,feedback_removal=0),
        'affinity_without_feedback':replace(p,feedback_removal=0),
        'feedback_without_affinity':replace(p,affinity=0),
        'full_closed_pool':p,
        'full_matched_supply':replace(p,supply=1),
        'full_no_eviction':replace(p,eviction=0),
    }
    records=[]; profile=[]; checks={}; params={}
    for name,par in cases.items():
        r=simulate(par); checks[name]=r['checks']; params[name]=r['params']
        records.extend(dict(case=name,**m) for m in r['metrics'])
        for z in r['snapshots']:
            for i,x in enumerate(z['x_kb']):
                profile.append(dict(case=name,time_min=z['time_min'],x_kb=x,
                    **{k:z[k][i] for k in ['relative_kb','relative_occupancy','load','extension_proxy','occupancy_response','load_response']}))
    metrics=pd.DataFrame(records); profiles=pd.DataFrame(profile)
    metrics.to_csv(out/'controls.csv',index=False)
    profiles.to_csv(out/'profiles.csv',index=False)
    refinement=[]
    for n,h in [(405,.025),(810,.0125),(1620,.00625)]:
        r=simulate(replace(p,n=n,dt=h),times=(45.,))
        refinement.append(dict(n=n,dt=h,**r['metrics'][0],**r['checks']))
    pd.DataFrame(refinement).to_csv(out/'refinement.csv',index=False)
    # Finite declared grid, not an exhaustive feasibility or fitted phase diagram.
    grid=[]
    for supply in [0.,1.]:
        for affinity in [0.,1.,3.,6.]:
            for feedback in [0.,.2,.4,.8]:
                r=simulate(replace(p,n=135,dt=.05,supply=supply,affinity=affinity,feedback_removal=feedback),times=(45.,))
                m=r['metrics'][0]
                lo=m['ahead_occ_response']/m['ahead_load_response']
                hi=m['behind_occ_response']/m['behind_load_response']
                grid.append(dict(supply=supply,affinity=affinity,feedback=feedback,
                    localized_excess=m['localized_excess'],ahead_occupancy=m['ahead_occupancy'],
                    behind_occupancy=m['behind_occupancy'],ahead_proxy=m['ahead_proxy'],behind_proxy=m['behind_proxy'],
                    gain_ratio_lower=max(0.,lo),gain_ratio_upper=hi,
                    nonempty_positive_gain_interval=bool(hi>max(0.,lo)),**r['checks']))
    pd.DataFrame(grid).to_csv(out/'bounded_scan.csv',index=False)
    (out/'parameters.json').write_text(json.dumps(params,indent=2)+'\n')
    summary=dict(status='Illustrative mechanism results; no Harju data fitted',
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
        base_commit='dc2fe20e6b73093f4a30480d612bcd76831a7255',
        model_sha256=hashlib.sha256((HERE/'model.py').read_bytes()).hexdigest(),
        checks=checks,scan_cases=len(grid),
        refinement=refinement,
        mechanical_gain_ratio_default=p.load_gain/p.occupancy_gain)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    if make_plots:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        selected=['NAP_only','affinity_without_feedback','full_closed_pool','full_matched_supply']
        fig,ax=plt.subplots(figsize=(8,4.5))
        for name in selected:
            z=profiles[(profiles.case==name)&(abs(profiles.time_min-45)<1e-8)]
            ax.plot(z.relative_kb,100*z.relative_occupancy,label=name.replace('_',' '))
        ax.axvline(0,ls=':',lw=1); ax.axhline(0,ls=':',lw=1)
        ax.set(xlim=(-350,450),xlabel='Genomic distance from discrete fork [kb]',ylabel='Occupancy change from initial value [%]',title='Occupancy is not chromosome extension (illustrative, t = 45 min)')
        ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(out/'occupancy_controls.png',dpi=180); fig.savefig(out/'occupancy_controls.pdf'); plt.close(fig)
        fig,ax=plt.subplots(figsize=(8,4.5))
        for name in selected[1:]:
            z=profiles[(profiles.case==name)&(abs(profiles.time_min-45)<1e-8)]
            ax.plot(z.relative_kb,z.load,label=name.replace('_',' '))
        ax.set(xlim=(0,300),xlabel='Distance ahead of fork [kb]',ylabel='Effective load [arbitrary units]',title='Occupancy-dependent removal opposes load accumulation')
        ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(out/'load_controls.png',dpi=180); fig.savefig(out/'load_controls.pdf');plt.close(fig)
        # Linear response basis shows sign sensitivity without changing kinetics.
        m=metrics[(metrics.case=='full_closed_pool')&(abs(metrics.time_min-45)<1e-8)].iloc[0]
        r=np.linspace(0,4,200)
        fig,ax=plt.subplots(figsize=(8,4.5))
        ax.plot(r,m.ahead_occ_response-r*m.ahead_load_response,label='Ahead / occupancy gain')
        ax.plot(r,m.behind_occ_response-r*m.behind_load_response,label='Behind / occupancy gain')
        ax.axhline(0,ls=':',lw=1)
        ax.set(xlabel='Load gain / occupancy gain (unmeasured)',ylabel='Filtered extension proxy / occupancy gain',title='Opposite geometric signs depend on the constitutive map')
        ax.legend();fig.tight_layout();fig.savefig(out/'mechanical_sign_sensitivity.png',dpi=180);fig.savefig(out/'mechanical_sign_sensitivity.pdf');plt.close(fig)
    return metrics,summary

if __name__=='__main__':
    metrics,summary=run()
    print(metrics.loc[abs(metrics.time_min-45)<1e-8,['case','localized_excess','ahead_proxy','behind_proxy']].to_string(index=False))
    print(f"Completed {summary['scan_cases']} declared parameter cases. No biological fit.")
