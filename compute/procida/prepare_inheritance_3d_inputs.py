"""Lossless native HDF5 inputs for future 3D controls; launch no simulation.

Predeclare all four lineages and generations 1/21 (first retained after 20
discarded generations); no selection by observed head separation or geometry.
"""
import argparse
import hashlib
import json
from pathlib import Path
import h5py
import numpy as np
from run_inheritance import digest, write_json


def prepare(source, output, receipt):
    if receipt.exists():
        raise FileExistsError('Choose a new receipt')
    output.mkdir(parents=True, exist_ok=False)
    rows=[]
    for lineage in range(1,5):
        folder=source/f'lineage_{lineage:02d}'
        records=json.loads((folder/'receipt.json').read_text())['records']
        for generation in [1,21]:
            record=records[generation-1]
            original=folder/record['filename']
            if digest(original)!=record['sha256']:
                raise ValueError('Native input hash differs')
            with np.load(original,allow_pickle=False) as archive:
                arrays={key:archive[key] for key in ['l_sites','r_sites','forks','ts']}
            target=output/f'lineage_{lineage:02d}_generation_{generation:02d}.h5'
            with h5py.File(target,'x') as f:
                for key,array in arrays.items():f.create_dataset(key,data=array)
            with h5py.File(target,'r') as f:
                if any(f[key].dtype!=array.dtype or not np.array_equal(f[key][:],array) for key,array in arrays.items()):
                    raise ValueError('HDF5 round-trip differs')
            hashes={key:hashlib.sha256(array.tobytes(order='C')).hexdigest() for key,array in arrays.items()}
            if any(hashes[key]!=record['arrays'][key]['sha256_c_order_bytes'] for key in arrays):
                raise ValueError('Logical input bytes differ from original source receipt')
            rows.append(dict(lineage=lineage,generation=generation,
                             source_npz=f'lineage_{lineage:02d}/'+original.name,
                             source_npz_sha256=digest(original),hdf5_filename=target.name,
                             generated_hdf5_sha256=digest(target),array_sha256=hashes))
    write_json(receipt,dict(status='eight_lossless_inputs_prepared_no_3D_launched',
               selection='All four lineages; generations 1 and 21 chosen by protocol, not observed outcome',
               inputs=rows,interpretation='Native 2.5-kb/site 1D legs and irregular minutes. Source HDF5 layout unchanged; container bytes may differ on regeneration. No equilibrium or GapR calibration.',
               code_sha256=digest(Path(__file__).resolve())))
    print('Verified eight HDF5 round-trips against native array hashes; no 3D simulation launched.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--receipt',type=Path,required=True);a=p.parse_args()
    prepare(a.source,a.output,a.receipt)
