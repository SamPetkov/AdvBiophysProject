"""Run source-table arithmetic and independent first-moment RE controls."""
from pathlib import Path
import csv
import json
import numpy as np
from model import series, long_chain_ratio

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'

def main():
    OUT.mkdir(exist_ok=True)
    src=json.loads((HERE/'source_values.json').read_text())
    rows=[]
    for item in src['mechanics']:
        a=np.array(item['replicates']); n=len(a)
        rows.append(dict(panel=item['panel'],row=item['row'],concentration_nM=item['concentration_nM'],
                         n_listed=n,mean_recomputed=float(a.mean()),sem_sample=float(a.std(ddof=1)/np.sqrt(n)),
                         sem_population=float(a.std(ddof=0)/np.sqrt(n)),reported_mean=item['reported_mean'],
                         reported_error=item['reported_error'],source_range=item['replicates_range']))
    with (OUT/'wei_mechanics_audit.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    bypanel={p:{r['concentration_nM']:r for r in rows if r['panel']==p} for p in ('3c','3d')}
    ratios=[]
    for c in sorted(bypanel['3c']):
        a=bypanel['3c'][c];l=bypanel['3d'][c]
        r=long_chain_ratio(bypanel['3c'][0]['mean_recomputed'],bypanel['3d'][0]['mean_recomputed'],a['mean_recomputed'],l['mean_recomputed'])
        rp=long_chain_ratio(bypanel['3c'][0]['reported_mean'],bypanel['3d'][0]['reported_mean'],a['reported_mean'],l['reported_mean'])
        ratios.append(dict(concentration_nM=c,persistence_ratio=a['mean_recomputed']/bypanel['3c'][0]['mean_recomputed'],
                           contour_ratio=l['mean_recomputed']/bypanel['3d'][0]['mean_recomputed'],
                           long_chain_binding_ratio=r,long_chain_eviction_ratio=1/r,reported_summary_ratio=rp))
    with (OUT/'conditional_mechanics.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(ratios[0]));w.writeheader();w.writerows(ratios)
    wash=[float(np.mean(r['replicates'])) for r in src['washout']]
    retained=[x/wash[0] for x in wash[1:]]
    history=[];profiles=[]
    for n in (200,400,800):
        for k in (0.,1.,10.):
            for erased in (False,True):
                runs=series(n,5,k,erased)
                for r in runs:
                    history.append(dict(nbins=n,generation=r['generation'],exchange_per_cycle=k,erase_history=erased,
                                        ahead_minus_background_over_birth_mean=r['contrast'],ledger_error=r['ledger_error']))
                    if n==400 and k==0 and not erased and r['generation'] in (1,2,5):
                        for i in range(n):
                            profiles.append(dict(generation=r['generation'],coordinate=(i+.5)/n,
                                                 birth_density_over_mean=r['birth'][i]/r['birth'].mean(),
                                                 mid_density_over_birth_mean=r['mid'][i]/r['birth'].mean(),
                                                 copies=r['copies'][i]))
    for name,table in [('history_controls.csv',history),('history_profiles.csv',profiles)]:
        with (OUT/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(table[0]));w.writeheader();w.writerows(table)
    summary=dict(status='Source arithmetic and declared model controls; no Harju fit or in-vivo calibration.',
        table_mean_discrepancies=[r for r in rows if not np.isclose(r['mean_recomputed'],r['reported_mean'],rtol=1e-7,atol=1e-7)],
        mechanics_800nM=next(r for r in ratios if r['concentration_nM']==800),
        mechanics_1400nM=next(r for r in ratios if r['concentration_nM']==1400),
        BLI_retained_signal_fraction=dict(buffer_only=retained[0],competitor_DNA=retained[1]),
        endpoint_only_exponential_times_min=[float(-20/np.log(r)) for r in retained],
        endpoint_warning='These times are not fitted rates. Assumes a single exponential, common baseline and proportional reporter; sample pairing is not established.',
        history_selected=[r for r in history if r['nbins']==400 and r['generation'] in (1,2,5)],
        max_ledger_error=max(r['ledger_error'] for r in history))
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
