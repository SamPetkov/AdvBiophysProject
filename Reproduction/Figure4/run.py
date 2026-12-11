"""Reconstruct Figure 4 target profiles/windows and Table S2 from raw ensembles."""
from pathlib import Path
import sys
import json
import csv
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'analysis/reproduction_bridge_tests'))
from reproduce import integral_fit,mask,TIMES
ROOT=Path(__file__).resolve().parents[2]

def main():
    base=ROOT/'Reproduction/results/20261109/raw_ensembles';model='Full_MaxEnt_correct_oridist'
    files=[np.load(base/f'{model}_{int(t)}.npz') for t in TIMES]
    ext=np.stack([f['mean_local_extensions_different_n'][1] for f in files]);rel=ext/ext[0]-1
    forks=np.stack([f['mean_forks'] for f in files]).astype(int)
    old=pd.read_csv(ROOT/'analysis/reproduction_bridge_tests/inputs/window_series.csv',float_precision='round_trip')
    rows=[]
    for x in old.itertuples():
        lo=max(1,int((x.center_kb-x.halfwidth_kb)/10));hi=min(405,int((x.center_kb+x.halfwidth_kb)/10))
        y=rel[:,lo-1:hi].mean(1);expected=np.array([getattr(x,f'y{int(t)}') for t in TIMES]);keep=mask(x.center_kb,x.halfwidth_kb)
        fit=integral_fit(TIMES[keep],y[keep])
        rows.append(dict(center_kb=x.center_kb,halfwidth_kb=x.halfwidth_kb,raw_ensemble_tau_min=fit['tau'],paper_tau_min=x.paper_tau_min,
                         tau_error_min=fit['tau']-x.paper_tau_min,max_window_error=float(np.max(abs(y-expected)))))
    ahead=[]
    for ti,t in enumerate(TIMES):
        if not t:continue
        left,right=forks[ti]
        ahead.append(dict(time_min=t,right_mean=float(rel[ti,left-1:left+10].mean()),left_mean=float(rel[ti,right-11:right].mean()),
                          overlapping_windows=bool(left+10>=right-10)))
    profiles=[dict(time_min=float(t),copy=copy+1,bin_one_based=i+1,center_kb=(i+1)*10,mean_40kb_distance_nm=float(ext[ti,405*copy+i]*88),
                   relative_extension=float(rel[ti,405*copy+i])) for ti,t in enumerate(TIMES) for copy in range(2) for i in range(405)]
    out=Path(__file__).resolve().parent/'results/20261109';out.mkdir(parents=True,exist_ok=True)
    for name,data in [('table_s2_raw',rows),('ahead_100kb_raw',ahead),('profiles_40kb_raw',profiles)]:
        with (out/(name+'.csv')).open('w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,data[0]);w.writeheader();w.writerows(data)
    fig4c=next(x for x in rows if x['center_kb']==400 and x['halfwidth_kb']==100)
    summary=dict(scope='Fresh deposited-conformation postprocessing; not MaxEnt inference or direct biological distance data',
                 table_entries=len(rows),max_window_error=max(x['max_window_error'] for x in rows),
                 max_table_tau_error_min=max(abs(x['tau_error_min']) for x in rows),figure4c_tau_min=fig4c['raw_ensemble_tau_min'],
                 ahead_strict_gt10_mean=float(np.mean([[x['right_mean'],x['left_mean']] for x in ahead if x['time_min']>10])),
                 t75_overlapping_windows=True,all_passed=bool(max(x['max_window_error'] for x in rows)<1e-11 and max(abs(x['tau_error_min']) for x in rows)<1e-8))
    (out/'receipt.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8');print(json.dumps(summary,indent=2))
    if not summary['all_passed']:raise SystemExit('Raw figure/table checks failed')

if __name__=='__main__':main()
