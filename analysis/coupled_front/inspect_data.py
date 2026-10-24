"""Inspect the authors' processed HDF5 without guessing Julia/Python axis order.
Usage: python inspect_data.py /path/Full_MaxEnt_correct_oridist_fast.h5
"""
import argparse, hashlib, json
from pathlib import Path
import h5py

def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('file',type=Path); args=ap.parse_args()
    if not args.file.is_file(): ap.error('File does not exist')
    report={'file':args.file.name,'sha256':hashlib.sha256(args.file.read_bytes()).hexdigest(),'datasets':{}}
    with h5py.File(args.file,'r') as f:
        def visit(name,obj):
            if isinstance(obj,h5py.Dataset): report['datasets'][name]={'shape':list(obj.shape),'dtype':str(obj.dtype),'attributes':{k:str(v) for k,v in obj.attrs.items()}}
        f.visititems(visit)
        report['required_present']={k:k in f for k in ['mean_local_extensions_varying_n','mean_forks']}
    print(json.dumps(report,indent=2))
    print('Verify genomic/time/n axes and strand averaging against upstream code before extracting or fitting.')

if __name__=='__main__': main()
