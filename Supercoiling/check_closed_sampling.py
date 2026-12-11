"""Seed-prefix reproducibility and limited split-chain diagnostics.

Rhat on two split chains is a diagnostic only. It does not establish mixing,
mesh independence, topology-sector exploration or biological calibration.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent/'results'


def split_rhat(series):
    size=min(map(len,series))//2
    chains=np.stack([part for s in series for part in [s[-2*size:-size],s[-size:]]])
    W=np.mean(np.var(chains,axis=1,ddof=1));B=size*np.var(chains.mean(1),ddof=1)
    return float(np.sqrt(((size-1)/size*W+B/size)/W))


def main():
    short=pd.read_csv(ROOT/'closed_domain_angle025_20261109/traces.csv',float_precision='round_trip')
    long=pd.read_csv(ROOT/'closed_domain_longer_20261109/traces.csv',float_precision='round_trip')
    checks=[]
    for case in long['case'].unique():
        a=short[short['case']==case].set_index('step');b=long[long['case']==case].set_index('step')
        common=a.index.intersection(b.index);error=float(np.max(abs(a.loc[common,['writhe','energy_kbt']].to_numpy()-b.loc[common,['writhe','energy_kbt']].to_numpy())))
        checks.append(dict(case=case,matching_saved_steps=len(common),max_seeded_prefix_error=error))
    rows=[]
    for n in [48,96]:
        for link in [-2,2]:
            post=[long[(long['case']==f'n{n}_link{link}_seed{seed}')&(long.step>=5000)] for seed in [17,37]]
            rows.append(dict(vertices=n,delta_lk=link,seed_count=2,retained_record_counts=[len(x) for x in post],
                             post_half_mean_writhe=float(np.mean([x.writhe.mean() for x in post])),
                             split_rhat_writhe=split_rhat([x.writhe.to_numpy() for x in post]),
                             split_rhat_energy=split_rhat([x.energy_kbt.to_numpy() for x in post])))
    result=dict(scope='Seeded prefix replay and limited 2-chain split diagnostics; not an equilibrium certificate',prefix_checks=checks,
                all_prefixes_exact=all(x['max_seeded_prefix_error']==0 for x in checks),diagnostics=rows,
                diagnostic_threshold=1.05,
                all_split_rhat_below_threshold=all(max(x['split_rhat_writhe'],x['split_rhat_energy'])<1.05 for x in rows),
                trace_convention='Saved approximately every 50 proposals; the initial wrapper omits a scheduled record for some null adjacent-endpoint proposals. Actual step indices are retained; no interpolation/imputation.',
                limitations=['Only two seeds and a short retained tail','No effective sample size or biological confidence interval claimed','Mesh/proposal and initial-state convergence remain required'])
    (ROOT/'closed_domain_longer_20261109/sampling_diagnostics.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8',newline='\n')
    print(json.dumps(result,indent=2))
    if not result['all_prefixes_exact']:raise SystemExit('Seeded prefix replay differs')

if __name__=='__main__':main()
