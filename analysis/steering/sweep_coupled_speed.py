"""Fork-speed sensitivity in the existing illustrative coupled model.

The source model is vendored unchanged in legacy_coupled_model.py. No biological
fit. Compare at the SAME replicated length (1053 kb); injected load per kb is
held fixed, so injection rate equals speed. Other parameters are unchanged.
"""
from pathlib import Path
from dataclasses import replace
import json
import numpy as np
import pandas as pd
from scipy.stats import linregress
from legacy_coupled_model import Params, simulate

HERE=Path(__file__).resolve().parent

def main():
    rows=[];profiles=[]
    for variant in ('full','no_feedback'):
        for v in (13.,26.,52.):
            p=replace(Params(),speed=v,injection=v,feedback_removal=.4 if variant=='full' else 0.)
            ans=simulate(p,times=(1053./v,));r=ans['metrics'][0];s=ans['snapshots'][0]
            xx=s['relative_kb'];load=s['load'];mask=(xx>=25)&(xx<=200)&(load>0)
            fit=linregress(xx[mask],np.log(load[mask]))
            rows.append(dict(variant=variant,speed_kb_min=v,time_min=1053/v,
                estimated_ahead_decay_kb=-1/fit.slope,log_fit_R2=fit.rvalue**2,
                localized_occupancy_excess=r['localized_excess'],ahead_proxy=r['ahead_proxy'],
                behind_proxy=r['behind_proxy'],max_protein_error=ans['checks']['max_protein_error'],
                max_load_error=ans['checks']['max_load_error']))
            for x,ld,q in zip(xx,load,s['relative_occupancy']):
                profiles.append(dict(variant=variant,speed_kb_min=v,relative_kb=x,load=ld,relative_occupancy=q))
    out=HERE/'results';out.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(out/'coupled_speed_sweep.csv',index=False)
    pd.DataFrame(profiles).to_csv(out/'coupled_speed_profiles.csv',index=False)
    print(pd.DataFrame(rows).to_string(index=False))

if __name__=='__main__': main()
