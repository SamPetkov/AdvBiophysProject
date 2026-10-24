from pathlib import Path
from dataclasses import replace
import numpy as np
import pandas as pd
from scipy.stats import linregress
from legacy_coupled_model import Params,simulate
out=Path(__file__).resolve().parent/'results';out.mkdir(exist_ok=True)
rows=[]
for v in (13.,26.,52.):
    p=replace(Params(),speed=v,injection=v,n=810,dt=.0125)
    a=simulate(p,times=(1053/v,));s=a['snapshots'][0];m=a['metrics'][0]
    mask=(s['relative_kb']>=25)&(s['relative_kb']<=200)&(s['load']>0)
    fit=linregress(s['relative_kb'][mask],np.log(s['load'][mask]))
    rows.append(dict(speed_kb_min=v,n=810,dt_min=.0125,estimated_ahead_decay_kb=-1/fit.slope,
        ahead_proxy=m['ahead_proxy'],behind_proxy=m['behind_proxy'],localized_occupancy_excess=m['localized_excess']))
pd.DataFrame(rows).to_csv(out/'speed_refinement.csv',index=False)
print(pd.DataFrame(rows))
