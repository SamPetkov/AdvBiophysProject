"""Recompute source density histograms and export authenticated MD panel inputs."""
from pathlib import Path
import sys
import json
import numpy as np
import h5py
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from source_inputs import ROOT,load_manifest

def main():
    manifest=load_manifest();records=[];out=Path(__file__).resolve().parent/'results/20261109';out.mkdir(parents=True,exist_ok=True)
    for model in ['Full_MaxEnt_correct_oridist','Hic_only','Ori_only']:
        e=next(e for e in manifest['files'] if e['source_path']==f'Stats/MaxEnt/{model}_fast.h5');histograms=[]
        with h5py.File(ROOT/e['cache_path']) as f:
            bins=f['hist_bins'][:]
            for ti,t in enumerate([0,10,30,45,60,75]):
                a=np.load(ROOT/'.cache/reoriented'/f'{model}_{t}.npz');r,l,n=a['ring'],a['linear'],int(a['n'])
                repl=np.r_[np.arange(n),np.arange(405-n,405)];unrepl=np.arange(n+1,405-n-1)
                denominator=(405+len(repl))*len(r)
                hist=np.stack([np.histogram(z,bins=bins)[0]/denominator for z in [r[:,repl,2],l[:,repl,2],r[:,unrepl,2]]])
                err=float(np.max(abs(hist-f['z_histograms'][ti])));histograms.append(hist)
                records.append(dict(model=model,time_min=t,max_abs_error=err,passed=err<1e-11))
        np.savez_compressed(out/f'{model}_densities.npz',hist_bins=bins,z_histograms=np.stack(histograms))
    # These two controls are released author ensemble summaries, not a fresh
    # rerun of those 200-trajectory MD ensembles.
    candidates=[e for e in manifest['files'] if e['source_path'].startswith('Stats/MolecularDynamics/') and e['source_path'].endswith('_fast.h5')]
    selectors={
        'ori_only':lambda p:'/No_smcs_sph_cap_N_1620_' in p and 'num_tethers_2_b_' in p,
        'ori_smc':lambda p:'_sph_caps_' in p and '_M_40_' in p and '_num_tethers_2_' in p,
        'ori_extension':lambda p:'/No_smcs_sph_cap_N_1620_' in p and '_num_tethers_2_dlb_240_' in p and '_dla_40_' in p,
        'ori_smc_extension':lambda p:'_M_40_l_1200_' in p and '_dlb_240_' in p,
    }
    panel_sources=[]
    for label,test in selectors.items():
        entries=[e for e in candidates if test(e['source_path'])]
        if len(entries)!=1:raise ValueError((label,len(entries)))
        e=entries[0]
        with h5py.File(ROOT/e['cache_path']) as f:
            arrays={k:f[k][:] for k in ['mean_zs','mean_local_extensions_different_n','z_histograms','hist_bins','mean_forks','ns','num_samps']}
        np.savez_compressed(out/f'{label}_author_summary.npz',**arrays)
        panel_sources.append(dict(label=label,**e,source_level='Released author MD ensemble summary; production ensemble not rerun here'))
    receipt=dict(scope='Fresh density histograms from deposited MaxEnt states, plus authenticated released MD panel inputs',
                 records=records,panel_sources=panel_sources,all_density_checks_passed=all(x['passed'] for x in records))
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'density_conditions':len(records),'max_abs_error':max(x['max_abs_error'] for x in records),'all_passed':receipt['all_density_checks_passed']},indent=2))
    if not receipt['all_density_checks_passed']:raise SystemExit('Density comparison failed')

if __name__=='__main__':main()
