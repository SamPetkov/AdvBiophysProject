"""Restore exact logical HDF5 inputs from a compact authenticated NPZ export."""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import h5py


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--receipt',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    root=Path(__file__).resolve().parents[2];r=json.loads(a.receipt.read_text());meta=r['compact_1d_input'];source=root/meta['path']
    if hashlib.sha256(source.read_bytes()).hexdigest()!=meta['sha256']:raise ValueError('Compact input file hash differs')
    with np.load(source,allow_pickle=False) as f:arrays={name:f[name] for name in ['l_sites','r_sites','forks','ts']}
    for name,value in arrays.items():
        if hashlib.sha256(value.tobytes()).hexdigest()!=meta['array_sha256'][name]:raise ValueError('Logical input differs: '+name)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with h5py.File(a.output,'x') as f:
        for name,value in arrays.items():f[name]=value
    print(json.dumps(dict(status='exact_logical_arrays_restored',output=str(a.output),scope='Dataset values/dtypes match; HDF5 container byte identity and stochastic replay are not claimed'),indent=2))

if __name__=='__main__':main()
