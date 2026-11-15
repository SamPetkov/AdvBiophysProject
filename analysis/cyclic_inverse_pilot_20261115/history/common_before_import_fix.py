"""Shared paths, immutable inputs, source hashes and accounting for this pilot."""
from contextlib import closing
import hashlib
import io
import json
from pathlib import Path
import sqlite3
import struct
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[1]
sys.path.insert(0,str(REPO/'Supercoiling'))
OUT=HERE/'results'
PARENT=REPO/'Supercoiling/results/localized_production_20261113'
CASES=[(48,'patch_fixed'),(96,'bare_fixed')]
FIELDS=['writhe','energy_kbt','bending_energy_kbt','rg','mean_chord_quarter',
        'mean_chord_half','quarter_patch','quarter_opposite']


def canonical(value):
    return json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False)


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for part in iter(lambda:stream.read(1024*1024),b''): h.update(part)
    return h.hexdigest()


def write(path,value):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')


def pack(value):
    stream=io.BytesIO(); np.savez_compressed(stream,**value); return stream.getvalue()


def unpack(value):
    with np.load(io.BytesIO(value),allow_pickle=False) as source:
        arrays={k:source[k].copy() for k in source.files}
    if any(x.dtype.kind not in 'fiu' or not np.isfinite(x).all() for x in arrays.values()):
        raise ValueError('Only finite numeric native arrays are accepted')
    return arrays


def digest(previous,metadata,payload):
    encoded=metadata.encode('utf-8')
    return hashlib.sha256(previous.encode('ascii')+struct.pack('>Q',len(encoded))+encoded+payload).hexdigest()


def sources():
    paths=[HERE/x for x in ('common.py','kernel.py','validate.py','run.py')]
    paths += [REPO/'Supercoiling'/x for x in ('localized_domain.py','localized_reference.py',
        'fast_closed_domain.py','closed_domain.py','run_sampling_campaign.py','sampling_diagnostics.py')]
    return {str(x.relative_to(REPO)).replace('\\','/'):sha(x) for x in paths}


def initial(case,chain):
    n,condition=CASES[case]
    name=f'chains/n{n}_{condition}_chain{chain}.sqlite'
    expected=next(r['database_sha256'] for r in json.loads((PARENT/'analysis.json').read_text())['native_inputs'] if r['file']==name)
    path=PARENT/name
    if sha(path)!=expected: raise ValueError('Parent native hash mismatch')
    with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)) as db:
        genesis_meta,genesis_payload=db.execute('SELECT metadata,payload FROM genesis').fetchone()
        meta,payload,previous,expected_tail=db.execute('SELECT metadata,payload,previous,digest FROM chunks WHERE end_step=450000').fetchone()
    if digest(previous,meta,payload)!=expected_tail: raise ValueError('Parent endpoint digest mismatch')
    cfg=json.loads(genesis_meta); base=unpack(genesis_payload); state=unpack(payload)
    if cfg['actual_link']!=2 or cfg['vertices']!=n or not np.array_equal(state['final'],state['frames'][-1]):
        raise ValueError('Unexpected parent target or endpoint')
    return state['final'],base['A'],base['C'],base['natural'],dict(file=name,sha256=expected,endpoint_digest=expected_tail)


def fixture_budget(count,label):
    path=OUT/'validation_attempts.jsonl'; path.parent.mkdir(parents=True,exist_ok=True)
    previous=sum(json.loads(s)['count'] for s in path.read_text().splitlines()) if path.exists() else 0
    if previous+count>2000: raise ValueError('2000 fixture-attempt cap exhausted')
    with path.open('a',encoding='utf-8',newline='\n') as f:
        f.write(canonical(dict(label=label,count=count,cumulative=previous+count))+'\n')
