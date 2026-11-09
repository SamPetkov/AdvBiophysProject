"""Fresh coordinate and experimental-table checks of the source validation.

Run recompute_ensembles.py first. Direct translations of pinned validation.jl
are compared with authenticated author tables; no fresh model fit is claimed.
"""
from pathlib import Path
import sys
import json
import csv
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from source_inputs import ROOT,load_manifest

TIMES=np.array([0,10,30,45,60,75])
CLOCKS=[1,2,3,4,6,8,9,11]
LOCI=np.array([.43,.60,.96,1.50,2.03,2.67,3.03,3.65])
LENGTHS=np.array([18,19,22,24,28,31])+7.4

def main():
    manifest=load_manifest();paths={e['source_path']:ROOT/e['cache_path'] for e in manifest['files']}
    rows=[];summaries=[]
    def compare(label,path,actual):
        expected=np.loadtxt(paths[path]);actual=np.asarray(actual)
        if actual.shape!=expected.shape:raise ValueError((path,actual.shape,expected.shape))
        if not np.array_equal(np.isnan(actual),np.isnan(expected)):raise ValueError('NaN masks differ: '+path)
        error=float(np.nanmax(np.abs(actual-expected)))
        summaries.append(dict(label=label,source_path=path,values=actual.size,max_abs_error=error,passed=error<1e-11))
        for index in np.ndindex(actual.shape):
            rows.append(dict(source_path=path,row=index[0],column=index[1] if len(index)>1 else 0,
                             actual=float(actual[index]),expected=float(expected[index]),error=float(actual[index]-expected[index])))
    # Experimental coordinate processing retains all observed time points.
    for clock,repl in zip(CLOCKS,[30,30,45,60,200,60,45,30]):
        data=np.loadtxt(paths[f'Experimental_validation_data/{clock}oclock_ori.csv'],delimiter=',',skiprows=1)
        selected=[]
        for row in data:
            t,length=row[:2];pos=row[2:6]/length
            if t>=repl and np.all(pos!=0):
                k=int(np.argmin(pos));selected.append((t,pos[k],pos[(k+2)%4]))
            elif t<repl:
                d=float(np.min(pos[:2]));selected.append((t,d,d))
        selected=np.array(selected);ts=np.unique(selected[:,0]);means=[];stds=[];counts=[]
        for t in ts:
            v=selected[selected[:,0]==t,1:];means.append(v.mean(0));stds.append(v.std(0,ddof=1));counts.append([len(v)]*2)
        for name,actual in [('means',means),('stds',stds),('counts',counts)]:
            compare('experimental',f'Validation_stats/Experimental_validation_data/{clock}_{name}.txt',actual)
    # Inference validation uses the source's distinct indexing and resolution
    # conventions. In particular, source loci_me has no +1 in this routine.
    loci=np.rint(LOCI*405/4.017).astype(int)-1
    repl=np.minimum(LOCI,4.017-LOCI)/.026
    models=['Full_MaxEnt_correct_oridist','Hic_only','Ori_only']
    for model in models:
        outputs={name:np.empty((6,2,8)) for name in ['raw_means','raw_stds','means','stds']}
        for ti,t in enumerate(TIMES):
            f=np.load(ROOT/'.cache/reoriented'/f'{model}_{t}.npz')
            r=f['ring'][:,loci].astype(float);l=f['linear'][:,loci].astype(float)
            for j in range(8):
                a=r[:,j,2]+LENGTHS[ti]/2
                d1=np.minimum(a,LENGTHS[ti]-a)/LENGTHS[ti]
                if t<repl[j]:values=np.column_stack([d1,d1]);keep=np.ones(len(a),bool)
                else:
                    b=l[:,j,2]+LENGTHS[ti]/2;d2=np.minimum(b,LENGTHS[ti]-b)/LENGTHS[ti]
                    near=np.minimum(d1,d2);values=np.column_stack([near,near+np.abs(a-b)/LENGTHS[ti]])
                    keep=np.linalg.norm(r[:,j,1:]-l[:,j,1:],axis=1)>.320/.088
                outputs['raw_means'][ti,:,j]=values.mean(0);outputs['raw_stds'][ti,:,j]=values.std(0,ddof=1)
                outputs['means'][ti,:,j]=values[keep].mean(0) if keep.any() else np.nan
                outputs['stds'][ti,:,j]=values[keep].std(0,ddof=1) if keep.sum()>1 else np.nan
        for name,array in outputs.items():
            for j,clock in enumerate(CLOCKS):compare(model,f'Validation_stats/{model}/{name}_{clock}',array[:,:,j])
    out=Path(__file__).resolve().parent/'results/20261109';out.mkdir(parents=True,exist_ok=True)
    with (out/'coordinate_checks.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
    result=dict(source_commit=manifest['commit'],scope='Raw experimental coordinates and deposited inference ensembles; not re-estimation',
                tables=len(summaries),values_checked=sum(x['values'] for x in summaries),
                max_abs_error=max(x['max_abs_error'] for x in summaries),all_passed=all(x['passed'] for x in summaries),checks=summaries)
    (out/'receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k!='checks'},indent=2))
    if not result['all_passed']:raise SystemExit('Validation table comparison failed')

if __name__=='__main__':main()
