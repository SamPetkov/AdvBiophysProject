"""Materialize pinned author Git blobs at short, byte-authenticated cache paths."""
from pathlib import Path
import hashlib
import json
import subprocess

ROOT=Path(__file__).resolve().parents[1]
PIN='65451b795a580943b25b64ca4b839de5ad0ebd6e'
REPO=ROOT/'.cache/4D_MaxEnt_analysis'

def acquire():
    if not (REPO/'.git').exists():
        REPO.parent.mkdir(parents=True,exist_ok=True)
        subprocess.run(['git','clone','--no-checkout','https://github.com/PLSysGitHub/4D_MaxEnt_analysis.git',str(REPO)],check=True)
    dest=ROOT/'.cache/author_inputs';dest.mkdir(parents=True,exist_ok=True)
    tree=subprocess.check_output(['git','ls-tree','-r',PIN],cwd=REPO).decode().splitlines()
    entries=[]
    for line in tree:
        metadata,path=line.split('\t',1)
        _,kind,sha=metadata.split()
        if kind!='blob' or not path.startswith(('Stats/','Validation_stats/','Experimental_validation_data/','src/')):continue
        payload=subprocess.check_output(['git','cat-file','blob',sha],cwd=REPO)
        if hashlib.sha1(b'blob '+str(len(payload)).encode()+b'\0'+payload).hexdigest()!=sha:raise ValueError(path)
        suffix=Path(path).suffix
        cached=dest/(sha+suffix);cached.write_bytes(payload)
        entries.append(dict(source_path=path,git_blob_sha1=sha,sha256=hashlib.sha256(payload).hexdigest(),size_bytes=len(payload),cache_path=cached.relative_to(ROOT).as_posix()))
    record=dict(repository='https://github.com/PLSysGitHub/4D_MaxEnt_analysis',commit=PIN,files=entries)
    out=ROOT/'Reproduction/results/20261109/author_inputs.json';out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
    return record

def load_manifest():
    return json.loads((ROOT/'Reproduction/results/20261109/author_inputs.json').read_text(encoding='utf-8'))

if __name__=='__main__':
    manifest=acquire()
    print('Authenticated',len(manifest['files']),'author source/statistics/validation blobs')
