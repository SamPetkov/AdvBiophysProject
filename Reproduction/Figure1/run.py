"""Fresh contact-map postprocessing of all 83,000 deposited lattice states.

The author's 0.5-lattice-unit contact cutoff on integer lattice coordinates
means exact coordinate coincidence. Encoding coordinates is therefore an
exact acceleration of the Euclidean test, not a changed contact criterion.
This checks sampling outputs; it does not repeat the MaxEnt energy inference.
"""
from pathlib import Path
import sys
import json
import time
import numpy as np
import h5py
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from source_inputs import ROOT,load_manifest

def main():
    manifest=load_manifest();entries={e['source_path']:e for e in manifest['files']}
    out=Path(__file__).resolve().parent/'results/20261109';out.mkdir(parents=True,exist_ok=True)
    records=[];start=time.perf_counter()
    for model in ['Full_MaxEnt_correct_oridist','Hic_only','Ori_only']:
        e=entries[f'Stats/MaxEnt/{model}_hic_distances.h5']
        maps=[]
        with h5py.File(ROOT/e['cache_path']) as expected:
            for ti,t in enumerate([0,10,30,45,60,75]):
                f=np.load(ROOT/'.cache/reoriented'/f'{model}_{t}.npz')
                r,l,n=f['ring'],f['linear'],int(f['n']);pos=np.concatenate([r,l],axis=1)
                if pos.min()<-64 or pos.max()>=64:raise ValueError('Coordinate encoding range exceeded')
                codes=(pos[:,:,0].astype(np.int64)+64)*128**2+(pos[:,:,1].astype(np.int64)+64)*128+(pos[:,:,2].astype(np.int64)+64)
                active=np.ones(810,bool);active[405+n+1:405+405-n-1]=False
                counts=np.zeros((810,810),np.uint32)
                for row in codes:
                    contacts=(row[:,None]==row[None,:]);contacts[~active,:]=False;contacts[:,~active]=False
                    np.add(counts,contacts,out=counts,casting='unsafe')
                actual=counts/len(r);reference=expected['mean_hic'][ti]
                error=float(np.max(abs(actual-reference)))
                record=dict(model=model,time_min=t,samples=len(r),max_abs_error=error,passed=error<1e-10)
                records.append(record);maps.append(actual);print(json.dumps(record),flush=True)
        np.savez_compressed(out/f'{model}_contact_maps.npz',mean_hic=np.stack(maps))
    result=dict(scope='Fresh contact maps from deposited lattice configurations, not new inference',source_commit=manifest['commit'],
                contact_cutoff_source_units=.5,integer_lattice_identity_checked=True,wall_seconds=time.perf_counter()-start,
                conditions=len(records),records=records,all_passed=all(x['passed'] for x in records))
    (out/'receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    if not result['all_passed']:raise SystemExit('Contact-map comparison failed')

if __name__=='__main__':main()
