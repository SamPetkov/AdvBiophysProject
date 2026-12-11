"""Run retained baselines with command, environment, timing and log receipts."""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--output', type=Path, default=ROOT/'Reproduction/results/20261109')
    a = p.parse_args()
    a.output.mkdir(parents=True, exist_ok=True)
    commands = [
        ['-W','error::RuntimeWarning','-m','unittest','discover','-s','Supercoiling','-p','test*.py','-q'],
        ['-W','error::RuntimeWarning','-m','unittest','discover','-s','Supercoiling/author_baseline','-p','test*.py','-q'],
        ['-W','error::RuntimeWarning','-m','unittest','discover','-s','analysis/reproduction_bridge_tests','-p','test*.py','-q'],
        ['Reproduction/Figure4C/run.py'], ['Reproduction/Figure4D/run.py'],
        ['Reproduction/SupplementaryTableS2/run.py'],
    ]
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', PYTHONUTF8='1')
    record = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                  git_head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
                  python=sys.version, platform=platform.platform(),
                  packages={n:importlib.metadata.version(n) for n in ['numpy','scipy','pandas','matplotlib','h5py']},
                  source_level='Retained inferred-model exports and pinned source fixtures; not fresh MaxEnt inference',
                  commands=[])
    for i, cmd in enumerate(commands):
        start=time.perf_counter()
        log=a.output/f'check_{i+1}.txt'
        with log.open('w',encoding='utf-8') as f:
            result=subprocess.run([sys.executable,*cmd],cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT)
        item=dict(command=['python',*cmd],returncode=result.returncode,wall_seconds=time.perf_counter()-start,log=log.name)
        record['commands'].append(item)
        print(json.dumps(item),flush=True)
    record['all_passed']=all(x['returncode']==0 for x in record['commands'])
    (a.output/'receipt.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
    if not record['all_passed']: raise SystemExit(1)

if __name__=='__main__': main()
