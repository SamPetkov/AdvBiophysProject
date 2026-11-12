"""Continue authenticated completed chains with the exact production stream.

The frozen sampler, Hamiltonian, proposal mixture, chunk size, preparation,
warmup and seed identities are retained. Earlier proposal arrays are regenerated
and discarded to restore the RNG; no earlier geometry is resimulated. The
input campaign is read-only, all output paths are new, and saved files are
atomically replaced. A wall-time interruption at a chunk boundary retains the
old prefix and marks the extended campaign incomplete.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
import numba

from analyze_sampling_campaign import IntegrityError, verify_campaign
from closed_domain import polygon, writhe, bending_energy_kbt, minimum_clearance
from run_sampling_campaign import ROOT, FIELDS, proposals, run_stage


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, data):
    path=Path(path);temporary=path.with_name(path.name+'.tmp')
    temporary.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
    temporary.replace(path)


def verify_prefixes(parent,child):
    """Require exact dtype, shape and byte preservation of retained prefixes."""
    for key in ['warmup','warmup_steps','circle','dispersed','postwarm']:
        first,second=parent[key],child[key]
        if first.shape!=second.shape or first.dtype!=second.dtype or first.tobytes()!=second.tobytes():
            raise IntegrityError('Preserved array changed: '+key)
    for key in ['draws','steps','frames','frame_steps']:
        first=parent[key];second=child[key][:len(first)]
        if first.shape!=second.shape or first.dtype!=second.dtype or first.tobytes()!=second.tobytes():
            raise IntegrityError('Retained prefix changed: '+key)
    if parent['final'].dtype!=child['resume_start'].dtype or parent['final'].tobytes()!=child['resume_start'].tobytes():
        raise IntegrityError('Extension did not start from the authenticated final configuration')
    return True


def restore_production_rng(row,args):
    """Reconstruct the same RNG position, respecting chunked proposal draws."""
    rng=np.random.default_rng(np.random.SeedSequence(row['production_seed']).spawn(2)[1])
    previous=row['production_completed'];chunk=args['chunk']
    if previous%chunk:
        raise IntegrityError('Prior production does not end on a complete chunk')
    for _ in range(previous//chunk):
        proposals(rng,row['vertices'],chunk,args['angle_scale'])
    return rng


def extend_case(spec):
    start=time.monotonic();old=spec['parent_receipt'];parent=spec['parent_arrays']
    args=spec['args'];additional=spec['additional_proposals'];out=Path(spec['output'])
    out.mkdir(parents=True,exist_ok=False)
    rng=restore_production_rng(old,args)
    p,draws,steps,counts,frames,done=run_stage(parent['final'],old['material'],rng,
        additional,args,spec['deadline'])
    previous=old['production_completed'];n=old['vertices']
    arrays={name:value.copy() for name,value in parent.items()}
    arrays['draws']=np.concatenate((parent['draws'],draws),axis=0)
    arrays['steps']=np.concatenate((parent['steps'],steps+previous))
    more_frames=np.asarray(frames,dtype=parent['final'].dtype).reshape((-1,n,3))
    arrays['frames']=np.concatenate((parent['frames'].reshape((-1,n,3)),more_frames),axis=0)
    arrays['frame_steps']=np.concatenate((parent['frame_steps'],
        previous+np.arange(args['chunk'],done+1,args['chunk'],dtype=np.int64)))
    arrays['resume_start']=parent['final'].copy();arrays['final']=p
    verify_prefixes(parent,arrays)
    material=old['material'];lengths=polygon(parent['circle'])[2];L=float(lengths.sum())
    reference_wr=writhe(p);reference_eb=bending_energy_kbt(p,material['A'])
    reference_total=reference_eb+2*np.pi**2*material['C']/L*(
        material['actual_link']-material['natural_shift']-reference_wr)**2
    geometry=dict(max_bond_error=float(np.max(abs(polygon(p)[2]-lengths))),
        final_clearance=float(minimum_clearance(p)),final_reference_writhe=reference_wr,
        final_reference_energy=reference_total,
        reference_writhe_error=float(abs(arrays['draws'][-1,0]-reference_wr)) if len(arrays['draws']) else None,
        reference_energy_error=float(abs(arrays['draws'][-1,1]-reference_total)) if len(arrays['draws']) else None)
    valid=geometry['max_bond_error']<1e-10 and geometry['final_clearance']>2*args['radius']
    if len(arrays['draws']):
        valid &= geometry['reference_writhe_error']<1e-9 and geometry['reference_energy_error']<1e-8
    temporary=out/'chain.npz.tmp'
    with temporary.open('wb') as handle:
        np.savez_compressed(handle,**arrays)
    temporary.replace(out/'chain.npz')
    # Authenticate preservation again from the saved archive, not only memory.
    with np.load(out/'chain.npz',allow_pickle=False) as archive:
        verify_prefixes(parent,{key:archive[key] for key in archive.files})
    row=deepcopy(old)
    row.update(production_completed=previous+done,retained_draws=len(arrays['steps']),
        production_counters=(np.asarray(old['production_counters'],dtype=np.int64)+counts).tolist(),
        geometry=geometry,invariant_pass=bool(valid),completed=bool(done==additional),
        npz_sha256=sha256(out/'chain.npz'),
        parent_wall_seconds=old.get('wall_seconds'),extension_wall_seconds=time.monotonic()-start,
        wall_seconds=float(old.get('wall_seconds',0))+time.monotonic()-start,
        extension_parent_npz_sha256=old['npz_sha256'],
        extension_parent_campaign_receipt_sha256=spec['parent_campaign_receipt_sha256'],
        extension_parent_chain_receipt_sha256=spec['parent_chain_receipt_sha256'],
        extension_requested=additional,extension_completed=done,
        extension_counters=counts.tolist(),prefixes_preserved_bytewise=True,
        rng_resume_protocol='SeedSequence(production_seed).spawn(2)[1]; regenerate and discard each prior production proposal chunk')
    write_json(out/'receipt.json',row)
    return row


def prepare_extension(input_directory,output_directory,additional_proposals,
                      vertices=None,conditions=None,max_seconds=600.,workers=4,
                      command=None,source_root=None):
    """Authenticate before creating output, then prepare bounded worker specs."""
    input_directory=Path(input_directory);output_directory=Path(output_directory)
    if output_directory.exists():
        raise FileExistsError('Use a fresh extension output directory')
    if not 1<=max_seconds<=600 or int(workers)!=workers or not 1<=workers<=4:
        raise ValueError('Extension requires <=600 seconds and <=4 workers')
    if source_root is None:
        source_root=input_directory/'source_snapshot'
        if not source_root.is_dir():
            source_root=ROOT
    source_root=Path(source_root)
    snapshot=(input_directory/'receipt.json').read_bytes()
    old,cases,issues,verified=verify_campaign(input_directory,source_root)
    if (input_directory/'receipt.json').read_bytes()!=snapshot:
        raise IntegrityError('Parent receipt changed during authentication; retry a stable checkpoint')
    if old.get('numpy')!=np.__version__ or old.get('numba')!=numba.__version__:
        raise IntegrityError('Exact continuation requires the recorded NumPy and Numba versions')
    for name in ['fast_closed_domain.py','closed_domain.py','run_sampling_campaign.py']:
        if old['source_sha256'].get(name)!=sha256(ROOT/name):
            raise IntegrityError('The active sampler differs from the historical source; restore the recorded version before continuing: '+name)
    args=deepcopy(old['parameters']);chunk=args['chunk']
    if int(additional_proposals)!=additional_proposals or additional_proposals<=0 or additional_proposals%chunk:
        raise ValueError('Additional proposals must be a positive multiple of the existing chunk size')
    selected_vertices=list(old['vertices'] if vertices is None else vertices)
    selected_conditions=list(old['conditions'] if conditions is None else conditions)
    if (not selected_vertices or not selected_conditions or
        len(set(selected_vertices))!=len(selected_vertices) or len(set(selected_conditions))!=len(selected_conditions) or
        not set(selected_vertices).issubset(old['vertices']) or not set(selected_conditions).issubset(old['conditions'])):
        raise ValueError('Filters must be nonempty, unique subsets of the parent campaign')
    keys=[(n,condition,chain) for n in selected_vertices for condition in selected_conditions
          for chain in range(args['chains'])]
    for key in keys:
        if key not in cases or not cases[key]['receipt'].get('completed') or not cases[key]['receipt'].get('invariant_pass'):
            raise IntegrityError('Every selected parent case must be completed and invariant-passing: '+str(key))
    parent_hash=hashlib.sha256(snapshot).hexdigest()
    source_hashes=deepcopy(old['source_sha256'])
    source_hashes['extend_sampling_campaign.py']=sha256(Path(__file__).resolve())
    args['production']+=int(additional_proposals);args['max_seconds']=float(max_seconds);args['workers']=int(workers)
    start=time.monotonic();output_directory.mkdir(parents=True,exist_ok=False)
    (output_directory/'parent_receipt.json').write_bytes(snapshot)
    snapshot_directory=output_directory/'source_snapshot'
    snapshot_directory.mkdir()
    for name,expected in source_hashes.items():
        source=Path(__file__).resolve() if name=='extend_sampling_campaign.py' else source_root/name
        content=source.read_bytes()
        if hashlib.sha256(content).hexdigest()!=expected:
            raise IntegrityError('Source changed during checkpoint preparation: '+name)
        destination=snapshot_directory/name
        destination.parent.mkdir(parents=True,exist_ok=True);destination.write_bytes(content)
    record={key:deepcopy(value) for key,value in old.items()
            if key not in ['runs','all_completed','all_invariants_passed','wall_seconds','extension']}
    record.update(started_utc=datetime.now(timezone.utc).isoformat(),command=list(command or []),
        source_sha256=source_hashes,parameters=args,vertices=selected_vertices,
        conditions=selected_conditions,runs=[],python=sys.version,numpy=np.__version__,
        numba=numba.__version__,platform=platform.platform(),compile_seconds=None,
        extension=dict(input_campaign=str(input_directory.resolve()),
            parent_receipt_sha256=parent_hash,parent_receipt_snapshot='parent_receipt.json',
            prior_requested_production=old['parameters']['production'],
            additional_proposals=int(additional_proposals),
            parent_issues=issues,authenticated_files=len(verified),
            resume_source_sha256=source_hashes['extend_sampling_campaign.py'],
            verification_source_sha256=sha256(ROOT/'analyze_sampling_campaign.py'),
            source_snapshot='source_snapshot',
            compilation_scope='Any worker JIT startup is included in the bounded extension wall time',
            rng_protocol='Regenerate the original production proposal chunks; do not replay geometry or reseed',
            scope='Same frozen Hamiltonian and transition kernel, additional numerical sampling only'))
    write_json(output_directory/'receipt.json',record)
    specs=[]
    for key in keys:
        n,condition,chain=key;label=f'n{n}_{condition}_chain{chain}'
        specs.append(dict(parent_receipt=cases[key]['receipt'],parent_arrays=cases[key]['arrays'],
            args=args,additional_proposals=int(additional_proposals),
            output=str((output_directory/label).resolve()),deadline=start+float(max_seconds),
            parent_campaign_receipt_sha256=parent_hash,
            parent_chain_receipt_sha256=sha256(input_directory/label/'receipt.json')))
    return record,specs,start


def finalize(record,output_directory,start,expected_cases):
    record['all_completed']=len(record['runs'])==expected_cases and all(row.get('completed') for row in record['runs'])
    record['all_invariants_passed']=len(record['runs'])==expected_cases and all(row.get('invariant_pass',False) for row in record['runs'])
    record['wall_seconds']=time.monotonic()-start
    write_json(Path(output_directory)/'receipt.json',record)
    return bool(record['all_completed'] and record['all_invariants_passed'])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--vertices',type=int,nargs='+')
    parser.add_argument('--conditions',nargs='+')
    parser.add_argument('--additional-proposals',type=int,required=True)
    parser.add_argument('--max-seconds',type=float,default=600.)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    record,specs,start=prepare_extension(args.input,args.output,args.additional_proposals,
        args.vertices,args.conditions,args.max_seconds,args.workers,sys.argv)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(extend_case,spec):spec for spec in specs}
        for future in as_completed(futures):
            try:
                row=future.result()
            except Exception as exc:
                old=futures[future]['parent_receipt']
                row=dict(vertices=old['vertices'],condition=old['condition'],chain=old['chain'],
                    completed=False,error=repr(exc))
            record['runs'].append(row);record['wall_seconds']=time.monotonic()-start
            write_json(args.output/'receipt.json',record)
            print(json.dumps({k:row.get(k) for k in ['vertices','condition','chain','production_completed',
                'extension_completed','retained_draws','completed','invariant_pass','extension_wall_seconds','error']}),flush=True)
    if not finalize(record,args.output,start,len(specs)):
        raise SystemExit('Incomplete or invalid extension; the parent campaign and retained prefixes are preserved')


if __name__=='__main__':
    main()
