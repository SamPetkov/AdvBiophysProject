"""Approved equal-local-proposal plain/exchange comparison, with checkpoints.

Four independent units per method. Auxiliary slots are never counted as
independent baseline chains. Each method has its own <=600-second wall cap.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import time
import numpy as np
import numba

from analyze_sampling_campaign import verify_campaign,IntegrityError
from closed_domain import polygon,writhe,bending_energy_kbt,minimum_clearance
from fast_closed_domain import advance
from replica_exchange import stage,FIELDS
from run_sampling_campaign import circle,proposals

ROOT=Path(__file__).resolve().parent
SOURCES=['fast_closed_domain.py','closed_domain.py','run_sampling_campaign.py',
         'replica_exchange.py','run_replica_exchange_comparison.py']


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path,data):
    tmp=Path(path).with_name(Path(path).name+'.tmp')
    tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
    tmp.replace(path)


def empty_result(states,walkers):
    slots,n,_=np.asarray(states).shape
    return dict(states=np.asarray(states).copy(),walkers=np.asarray(walkers).copy(),
                draws=np.empty((slots,0,5)),walker_draws=np.empty((0,slots),dtype=np.int64),
                steps=np.empty(0,dtype=np.int64),frames=np.empty((0,slots,n,3)),
                frame_steps=np.empty(0,dtype=np.int64),events=[],counts=np.zeros((slots,2),dtype=np.int64),
                completed=0,compute_seconds=0.)


def event_arrays(warm,production):
    events=[(s,e) for s,r in enumerate([warm,production]) for e in r['events']]
    return dict(swap_stage=np.asarray([s for s,e in events],dtype=np.int8),
        swap_steps=np.asarray([e['step'] for s,e in events],dtype=np.int64),
        swap_pairs=np.asarray([e['pair'] for s,e in events],dtype=np.int64).reshape((-1,2)),
        swap_accepted=np.asarray([e['accepted'] for s,e in events],dtype=np.int8),
        swap_log_ratio=np.asarray([e['log_ratio'] for s,e in events]),
        swap_log_uniform=np.asarray([e['log_uniform'] for s,e in events]),
        swap_energies=np.asarray([e['energies'] for s,e in events]).reshape((-1,4)),
        swap_components=np.asarray([e['components'] for s,e in events]).reshape((-1,2,3)),
        swap_walkers_before=np.asarray([e['walkers_before'] for s,e in events],dtype=np.int64).reshape((-1,2)))


def run_case(spec):
    started=time.monotonic();out=Path(spec['output']);out.mkdir(exist_ok=False)
    config=spec['parameters'];slots=len(spec['natural_shifts']);deltas=2-np.asarray(spec['natural_shifts'])
    initial=np.repeat(spec['initial'][None],slots,axis=0);walkers=np.arange(slots,dtype=np.int64)
    seed=202611120000+(0 if spec['method']=='plain' else 1000)+spec['chain']
    streams=np.random.SeedSequence(seed).spawn(slots+1)
    rngs=[np.random.default_rng(s) for s in streams[:-1]];swap_rng=np.random.default_rng(streams[-1])
    jit_start=time.perf_counter()
    advance(circle(16),.1,.2,2.,.0015,*proposals(np.random.default_rng(1),16,2),record_stride=1,max_depth=6)
    jit_seconds=time.perf_counter()-jit_start
    last={}
    def persist(warm,prod,phase):
        arrays=dict(draws=prod['draws'][0],steps=prod['steps'],
                    warmup=warm['draws'][0],warmup_steps=warm['steps'],
                    circle=spec['circle'],dispersed=initial[0],postwarm=warm['states'][0],
                    final=prod['states'][0],frames=prod['frames'][:,0],frame_steps=prod['frame_steps'],
                    slot_initial=initial,slot_postwarm=warm['states'],slot_final=prod['states'],
                    slot_draws=prod['draws'],slot_warmup=warm['draws'],slot_frames=prod['frames'],
                    slot_warmup_frames=warm['frames'],warmup_frame_steps=warm['frame_steps'],
                    walker_draws=prod['walker_draws'],warmup_walker_draws=warm['walker_draws'],
                    warmup_final_walkers=warm['walkers'],final_walkers=prod['walkers'],
                    slot_deltas=deltas,**event_arrays(warm,prod))
        p=prod['states'][0];lengths=polygon(spec['circle'])[2];L=float(lengths.sum())
        wr=writhe(p);bend=bending_energy_kbt(p,.1);energy=bend+2*np.pi**2*.2/L*(2-wr)**2
        geometries=[]
        for q in prod['states']:
            geometries.append(dict(max_bond_error=float(np.max(np.abs(polygon(q)[2]-lengths))),
                                   final_clearance=float(minimum_clearance(q))))
        valid=all(g['max_bond_error']<1e-10 and g['final_clearance']>.003 for g in geometries)
        geometry=dict(**geometries[0],final_reference_writhe=wr,final_reference_energy=energy)
        if len(arrays['draws']):
            geometry.update(reference_writhe_error=float(abs(arrays['draws'][-1,0]-wr)),
                            reference_energy_error=float(abs(arrays['draws'][-1,1]-energy)))
            valid &= geometry['reference_writhe_error']<1e-9 and geometry['reference_energy_error']<1e-8
        tmp=out/'chain.npz.tmp'
        with tmp.open('wb') as f:np.savez_compressed(f,**arrays)
        tmp.replace(out/'chain.npz')
        done=warm['completed']==config['warmup'] and prod['completed']==config['production']
        row=dict(vertices=96,condition='baseline',chain=spec['chain'],method=spec['method'],
            material=dict(A=.1,C=.2,actual_link=2,natural_shift=0.),initial_preparation_load=None,
            initial_seed=spec['parent_initial_seed'],production_seed=seed,fields=FIELDS,
            prepare_completed=0,warmup_completed=warm['completed'],production_completed=prod['completed'],
            retained_draws=len(prod['steps']),production_counters=prod['counts'][0].tolist(),
            prepare_counters=[0,0],warmup_counters=warm['counts'][0].tolist(),
            counter_order=['accepted','sweep_rejected'],completed=bool(done),invariant_pass=bool(valid),
            geometry=geometry,slot_geometry=geometries,npz_sha256=sha(out/'chain.npz'),
            slots=slots,natural_shifts=spec['natural_shifts'],phase=phase,
            all_slot_warmup_counters=warm['counts'].tolist(),all_slot_production_counters=prod['counts'].tolist(),
            total_local_proposals=slots*(warm['completed']+prod['completed']),
            sampling_compute_seconds=warm['compute_seconds']+prod['compute_seconds'],
            jit_seconds=jit_seconds,wall_seconds=time.monotonic()-started,
            parent_npz_sha256=spec['parent_npz_sha256'],parent_chain_receipt_sha256=spec['parent_chain_receipt_sha256'],
            rng_states=dict(proposals=[rng.bit_generator.state for rng in rngs],swaps=swap_rng.bit_generator.state),
            recording='Fixed local proposal grid after all due swaps; slot 0 only is the baseline target')
        write_json(out/'receipt.json',row);last.clear();last.update(row)
    warm=stage(initial,deltas,rngs,swap_rng,walkers,config['warmup'],exchange=slots>1,
               deadline=spec['deadline'],checkpoint=lambda r:persist(r,empty_result(r['states'],r['walkers']),'warmup'))
    if warm['completed']!=config['warmup']:
        return dict(last)
    prod=stage(warm['states'],deltas,rngs,swap_rng,warm['walkers'],config['production'],exchange=slots>1,
               deadline=spec['deadline'],checkpoint=lambda r:persist(warm,r,'production'))
    persist(warm,prod,'completed' if prod['completed']==config['production'] else 'incomplete')
    return dict(last)


def run_campaign(parent,output,method,*,pilot=False,max_seconds=600):
    output=Path(output)
    if output.exists():raise FileExistsError('Choose a new campaign directory')
    if method not in ['plain','exchange'] or not 1<=max_seconds<=600:raise ValueError('Invalid bounded method/cap')
    old,cases,issues,verified=verify_campaign(parent,Path(parent)/'source_snapshot')
    if (issues or not old.get('all_completed') or not old.get('all_invariants_passed') or
        old['vertices']!=[96] or old['conditions']!=['baseline'] or old['parameters']['chains']!=4):
        raise IntegrityError('Use the completed four-chain 96-vertex baseline parent')
    if old['numpy']!=np.__version__ or old['numba']!=numba.__version__:
        raise IntegrityError('Use recorded NumPy/Numba versions')
    for name in SOURCES[:3]:
        if sha(ROOT/name)!=old['source_sha256'][name]:raise IntegrityError('Frozen local kernel changed: '+name)
    if pilot:warmup,production=0,1000
    else:warmup,production=(25000,100000) if method=='plain' else (5000,20000)
    shifts=[0.] if method=='plain' else [0.,.5,1.,1.5,2.]
    params=dict(chains=4,prepare=0,warmup=warmup,production=production,stride=50,
                chunk=1000,radius=.0015,angle_scale=1.,max_depth=6,workers=4,max_seconds=max_seconds,
                exchange_interval=100)
    started=time.monotonic();output.mkdir(parents=True)
    snap=output/'source_snapshot';snap.mkdir()
    for name in SOURCES:(snap/name).write_bytes((ROOT/name).read_bytes())
    (output/'parent_receipt.json').write_bytes((Path(parent)/'receipt.json').read_bytes())
    record=dict(started_utc=datetime.now(timezone.utc).isoformat(),method=method,pilot=pilot,
        scope='Four independent baseline chains/ensembles; auxiliary slots are not independent chains; no biological clock/GapR calibration',
        base_commit='e28bbdbcb7ef6e204c018a6476e7cb3ba8fd1e02',command=sys.argv,
        python=sys.version,numpy=np.__version__,numba=numba.__version__,platform=platform.platform(),
        source_sha256={name:sha(ROOT/name) for name in SOURCES},parameters=params,
        vertices=[96],conditions=['baseline'],natural_shifts=shifts,slots=len(shifts),runs=[],
        initialization=dict(parent_directory_from_output=Path(os.path.relpath(parent,output)).as_posix(),
            parent_receipt_sha256=sha(Path(parent)/'receipt.json'),
            meaning='All slots clone the corresponding authenticated parent endpoint; methods start paired, their proposal/swap RNG streams differ'),
        requested_local_proposals=4*len(shifts)*(warmup+production))
    write_json(output/'receipt.json',record)
    specs=[]
    for chain in range(4):
        case=cases[(96,'baseline',chain)];row=case['receipt']
        specs.append(dict(chain=chain,method=method,parameters=params,natural_shifts=shifts,
            initial=case['arrays']['final'],circle=case['arrays']['circle'],
            parent_initial_seed=row['initial_seed'],parent_npz_sha256=row['npz_sha256'],
            parent_chain_receipt_sha256=sha(Path(parent)/f'n96_baseline_chain{chain}/receipt.json'),
            deadline=started+max_seconds,output=str((output/f'n96_baseline_chain{chain}').resolve())))
    with ProcessPoolExecutor(max_workers=4) as pool:
        pending={pool.submit(run_case,spec):spec for spec in specs}
        for future in as_completed(pending):
            try:row=future.result()
            except Exception as exc:row=dict(chain=pending[future]['chain'],completed=False,error=repr(exc))
            record['runs'].append(row);record['wall_seconds']=time.monotonic()-started
            write_json(output/'receipt.json',record)
            print(json.dumps({k:row.get(k) for k in ['method','chain','completed','invariant_pass','wall_seconds','sampling_compute_seconds','total_local_proposals','error']}),flush=True)
    record.update(all_completed=len(record['runs'])==4 and all(r.get('completed') for r in record['runs']),
                  all_invariants_passed=len(record['runs'])==4 and all(r.get('invariant_pass') for r in record['runs']),
                  wall_seconds=time.monotonic()-started)
    write_json(output/'receipt.json',record)
    if not record['all_completed'] or not record['all_invariants_passed']:
        raise RuntimeError('Incomplete/invalid campaign retained; no success claim')
    return record


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--parent',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--pilot',action='store_true');p.add_argument('--cost-gate',type=Path)
    a=p.parse_args()
    if a.output.exists():raise FileExistsError('Choose a new comparison directory')
    if not a.pilot:
        if a.cost_gate is None:raise ValueError('A passed pilot receipt is required')
        gate=json.loads(a.cost_gate.read_text())
        if not gate.get('all_cost_gates_pass'):raise ValueError('Pilot cost gate did not pass')
        if gate['source_sha256']!={name:sha(ROOT/name) for name in SOURCES}:
            raise IntegrityError('Code changed after cost pilot')
        if gate['parent_receipt_sha256']!=sha(a.parent/'receipt.json'):
            raise IntegrityError('Pilot parent differs')
    a.output.mkdir(parents=True)
    results={}
    for method in ['plain','exchange']:
        results[method]=run_campaign(a.parent,a.output/method,method,pilot=a.pilot,max_seconds=60 if a.pilot else 600)
    projection={}
    for method,result in results.items():
        rate=max(r['sampling_compute_seconds']/r['total_local_proposals'] for r in result['runs'])
        projection[method]=30+2.5*rate*125000
    summary=dict(generated_utc=datetime.now(timezone.utc).isoformat(),pilot=a.pilot,
        source_sha256={name:sha(ROOT/name) for name in SOURCES},parent_receipt_sha256=sha(a.parent/'receipt.json'),
        campaigns={m:dict(receipt_sha256=sha(a.output/m/'receipt.json'),wall_seconds=r['wall_seconds'],
                         total_local_proposals=r['requested_local_proposals']) for m,r in results.items()},
        projected_production_wall_seconds=projection,all_cost_gates_pass=all(x<=520 for x in projection.values()),
        cost_rule='30 s startup + 2.5 times worst concurrent measured sampling seconds/local proposal * 125000 proposals per independent unit')
    write_json(a.output/'comparison_receipt.json',summary)
    print(json.dumps(summary,indent=2),flush=True)
    if a.pilot and not summary['all_cost_gates_pass']:raise SystemExit('Stop: bounded production projection failed')


if __name__=='__main__':main()
