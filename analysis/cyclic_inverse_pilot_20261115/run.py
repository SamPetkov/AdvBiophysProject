"""Bounded study controller and transactional, restartable pilot recording."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing
from datetime import datetime,timezone
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import time

import numpy as np

from common import HERE,OUT,REPO,CASES,canonical,digest,initial,pack,sha,sources,unpack,write
from kernel import advance,draw,randoms
from localized_reference import observe as reference


def generators(case,method,chain):
    seed=202611150000+10000*case+100*method+chain
    return seed,[np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(2)]


def connection(path,readonly=False):
    if readonly: return sqlite3.connect(Path(path).resolve().as_uri()+'?mode=ro&immutable=1',uri=True)
    db=sqlite3.connect(path,timeout=0)
    db.execute('PRAGMA journal_mode=DELETE'); db.execute('PRAGMA synchronous=FULL')
    return db


def create(path,p,a,c,natural,config,local,cyclic):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('xb'): pass
    cfg=dict(config,local_rng=local.bit_generator.state,cyclic_rng=cyclic.bit_generator.state)
    meta=canonical(cfg);payload=pack(dict(initial=p,A=a,C=c,natural=natural))
    tail=digest('',meta,payload)
    with closing(connection(path)) as db:
        db.executescript('CREATE TABLE genesis(metadata TEXT,payload BLOB,digest TEXT);'
                         'CREATE TABLE chunks(end_step INTEGER PRIMARY KEY,metadata TEXT,payload BLOB,previous TEXT,digest TEXT);'
                         "CREATE TRIGGER immutable_update BEFORE UPDATE ON chunks BEGIN SELECT RAISE(ABORT,'immutable'); END;"
                         "CREATE TRIGGER immutable_delete BEFORE DELETE ON chunks BEGIN SELECT RAISE(ABORT,'immutable'); END;")
        db.execute('INSERT INTO genesis VALUES(?,?,?)',(meta,payload,tail));db.commit()
    return tail


def block(p,a,c,natural,local,cyclic,hybrid,start,count=1000):
    if count%100: raise ValueError('Canonical 100-crankshaft chunks required')
    before=[local.bit_generator.state,cyclic.bit_generator.state]
    rows=[];qs=[];hs=[];counter=np.zeros(4,dtype=np.int64)
    for offset in range(0,count,100):
        p,scalars,counts=advance(p,a,c,natural,*randoms(local,cyclic,len(p),hybrid))
        row,q,h=draw(p,scalars)
        rows.append(row);qs.append(q);hs.append(h);counter+=counts
    checked=reference(p,a,c,natural,2)
    if (abs(rows[-1][1]-checked['scalars'][1])>1e-9 or abs(rows[-1][0]-checked['scalars'][0])>1e-10
        or checked['clearance']<=.003 or np.max(abs(np.linalg.norm(np.roll(p,-1,axis=0)-p,axis=1)-1/len(p)))>1e-10):
        raise ValueError('Independent energy/geometry gate failed')
    arrays=dict(final=p,draws=np.asarray(rows),quarter=np.asarray(qs),half=np.asarray(hs),
        steps=np.arange(start+100,start+count+1,100,dtype=np.int64),counters=counter,
        frames=p[None,:,:] if (start+count)%1000==0 else np.empty((0,len(p),3)))
    meta=dict(start=start,end=start+count,local_rng_before=before[0],cyclic_rng_before=before[1],
        local_rng_after=local.bit_generator.state,cyclic_rng_after=cyclic.bit_generator.state,
        reference_energy_error=float(abs(rows[-1][1]-checked['scalars'][1])),
        reference_writhe_error=float(abs(rows[-1][0]-checked['scalars'][0])),clearance=float(checked['clearance']))
    return p,meta,arrays


def append(db,previous,meta,arrays):
    encoded=canonical(meta);payload=pack(arrays);tail=digest(previous,encoded,payload)
    with db:
        db.execute('INSERT INTO chunks VALUES(?,?,?,?,?)',(meta['end'],encoded,payload,previous,tail))
    return tail


def read(path):
    with closing(connection(path,True)) as db:
        meta,payload,tail=db.execute('SELECT * FROM genesis').fetchone()
        if digest('',meta,payload)!=tail: raise ValueError('Genesis digest')
        cfg=json.loads(meta);base=unpack(payload);chunks=[];end=0
        local_before=cfg['local_rng'];cy_before=cfg['cyclic_rng']
        for step,meta,payload,previous,new in db.execute('SELECT * FROM chunks ORDER BY end_step'):
            m=json.loads(meta);arrays=unpack(payload)
            if previous!=tail or digest(previous,meta,payload)!=new or m['start']!=end or m['end']!=step:
                raise ValueError('Broken continuation hash chain')
            if m['local_rng_before']!=local_before or m['cyclic_rng_before']!=cy_before:
                raise ValueError('Broken RNG continuation')
            chunks.append((m,arrays));end=step;tail=new
            local_before=m['local_rng_after'];cy_before=m['cyclic_rng_after']
    return cfg,base,chunks,tail


def worker(spec):
    case,method,chain=spec
    freeze=json.loads((OUT/'source_freeze.json').read_text())
    if freeze['sources']!=sources(): raise ValueError('Frozen source changed before worker start')
    name=f'case{case}_method{method}_chain{chain}'
    path=OUT/'chains'/(name+'.sqlite');receipt=OUT/'workers'/(name+'.json')
    if receipt.exists() or path.exists(): raise FileExistsError('No automatic pilot retry')
    tick=time.perf_counter();p,a,c,natural,parent=initial(case,chain)
    seed,(local,cyclic)=generators(case,method,chain)
    config=dict(schema=1,case=case,method=method,chain=chain,vertices=len(p),condition=CASES[case][1],
        seed=seed,parent=parent,target=100000,warmup=20000,record_stride=100,xyz_stride=1000,
        sources=freeze['sources'],source_freeze_sha256=sha(OUT/'source_freeze.json'))
    write(receipt,dict(status='running',pid=os.getpid(),config=config))
    tail=create(path,p,a,c,natural,config,local,cyclic)
    cumulative=np.zeros(4,dtype=np.int64)
    with closing(connection(path)) as db:
        for start in range(0,100000,1000):
            p,meta,arrays=block(p,a,c,natural,local,cyclic,bool(method),start)
            cumulative+=arrays['counters'];meta['cumulative_counters']=cumulative.tolist()
            tail=append(db,tail,meta,arrays)
    if sources()!=freeze['sources']: raise ValueError('Frozen source changed during worker')
    result=dict(status='completed_fixed_count',config=config,wall_seconds=time.perf_counter()-tick,
        crankshaft_attempts=100000,cyclic_attempts=25000 if method else 0,counters=cumulative.tolist(),
        database_sha256=sha(path),tail_digest=tail,local_rng=local.bit_generator.state,cyclic_rng=cyclic.bit_generator.state)
    write(receipt,result)
    return dict(case=case,method=method,chain=chain,wall_seconds=result['wall_seconds'])


def bounded(command,cap,env,log):
    with Path(log).open('w',encoding='utf-8') as stream:
        child=subprocess.Popen(command,cwd=REPO,env=env,stdout=stream,stderr=subprocess.STDOUT)
        timed_out=False
        try: code=child.wait(timeout=cap)
        except subprocess.TimeoutExpired:
            timed_out=True
            if os.name=='nt':
                subprocess.run(['taskkill.exe','/PID',str(child.pid),'/T','/F'],capture_output=True,timeout=5)
            child.kill();code=child.wait()
    return code,timed_out


def main():
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['validate','freeze','pilot','analyze','inverse'])
    parser.add_argument('--index',type=int,default=0);parser.add_argument('--child',action='store_true')
    args=parser.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    if args.child:
        if args.stage!='pilot': raise ValueError('Only pilot dispatch uses --child')
        case,method=divmod(args.index,2)
        with ProcessPoolExecutor(max_workers=4) as pool:
            print(json.dumps(list(pool.map(worker,[(case,method,c) for c in range(4)]))))
        return
    commands=OUT/'commands';commands.mkdir(exist_ok=True)
    receipts=[json.loads(p.read_text()) for p in commands.glob('*.json')]
    if args.stage=='freeze':
        passed=[r for r in receipts if r['stage']=='validate' and r['exit_code']==0]
        if not passed or passed[-1]['sources']!=sources(): raise ValueError('Validated current source required')
        if (OUT/'source_freeze.json').exists(): raise FileExistsError('Source freeze already exists')
        write(OUT/'source_freeze.json',dict(sources=sources(),validation_receipts=[r['name'] for r in passed],
            brief_sha256=sha(REPO/'docs/CYCLIC_PILOT_AND_INVERSE_BRIEF_20261115.md'),
            approval_sha256=sha(REPO/'docs/CYCLIC_PILOT_APPROVAL_20261115.md'),
            measure_audit_sha256=sha(REPO/'docs/CRANKSHAFT_MEASURE_AUDIT_20261115.md'),
            targets=CASES,seed_rule='202611150000+10000*case+100*method+chain',
            prepared_parent_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip()))
        print('Validated source frozen; pilot not launched.');return
    limits=dict(validate=120,pilot=600,analyze=120,inverse=120)
    same=[r for r in receipts if r['stage']==args.stage]
    if len(same)>={'validate':3,'pilot':4,'analyze':1,'inverse':1}[args.stage]: raise ValueError('Stage count cap')
    if args.stage=='pilot':
        if not 0<=args.index<4 or len(same)!=args.index or any(r['exit_code'] or r['timed_out'] for r in same):
            raise ValueError('Pilot blocks run once, in fixed order, without retry')
        if sources()!=json.loads((OUT/'source_freeze.json').read_text())['sources']: raise ValueError('Source freeze mismatch')
    name=f'{args.stage}_{args.index}';receipt=commands/(name+'.json');log=commands/(name+'.log.txt')
    if receipt.exists() or log.exists(): raise FileExistsError('Existing attempt retained')
    previous=sum(r['wall_seconds'] for r in receipts)
    cap=min(limits[args.stage],3000-previous)
    if cap<=0: raise ValueError('Aggregate 3000-second cap exhausted')
    command=[sys.executable,str(HERE/(dict(validate='validate.py',analyze='analyze.py',inverse='inverse.py').get(args.stage,'run.py')))]
    if args.stage=='validate': command+=['--index',str(args.index)]
    if args.stage=='pilot': command+=['pilot','--index',str(args.index),'--child']
    env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1',MPLBACKEND='Agg')
    tick=time.perf_counter();code,timeout=bounded(command,cap,env,log)
    result=dict(name=name,stage=args.stage,index=args.index,command=command,cap_seconds=cap,
        wall_seconds=time.perf_counter()-tick,previous_wall_seconds=previous,exit_code=code,timed_out=timeout,
        sources=sources(),log_sha256=sha(log),worker_limit=4 if args.stage=='pilot' else 1)
    write(receipt,result);print(json.dumps({k:v for k,v in result.items() if k not in ('sources','command')}))
    if code or timeout: raise SystemExit(1)


if __name__=='__main__':main()
