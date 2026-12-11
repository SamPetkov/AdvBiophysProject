"""Replay each repository test directory in an isolated interpreter.

Separate interpreters prevent older research modules named 'model' from
shadowing each other. This checks retained tests, not every historical run
or scientific assumption. Runtime warnings are errors, as in the baseline.
"""
from datetime import datetime, timezone
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parents[1]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'Reproduction/results/20261109/project_tests')
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    directories=sorted({p.parent for parent in [ROOT/'analysis',ROOT/'Supercoiling'] for p in parent.rglob('test*.py') if '.cache' not in p.relative_to(ROOT).parts and 'upstream' not in p.relative_to(ROOT).parts})
    if not directories:raise ValueError('No research test directories found')
    record=dict(started_utc=datetime.now(timezone.utc).isoformat(),git_head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
                python=sys.version,packages={n:importlib.metadata.version(n) for n in ['numpy','scipy','pandas','matplotlib','h5py','numba']},
                scope='All retained research test directories; no new full inference/production or statistical validation claim',directories=[])
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONUTF8='1')
    for folder in directories:
        relative=folder.relative_to(ROOT).as_posix();log=args.output/(relative.replace('/','__')+'.txt')
        command=[sys.executable,'-W','error::RuntimeWarning','-m','unittest','discover','-s',relative,'-p','test*.py','-q']
        start=time.perf_counter()
        with log.open('w',encoding='utf-8',newline='\n') as out:
            result=subprocess.run(command,cwd=ROOT,env=env,stdout=out,stderr=subprocess.STDOUT)
        raw=log.read_bytes();raw_hash=hashlib.sha256(raw).hexdigest()
        log.write_bytes(raw.replace(b'\r\n',b'\n'))
        matches=re.findall(r'Ran (\d+) tests?',log.read_text(encoding='utf-8'))
        skipped=re.findall(r'skipped=(\d+)',log.read_text(encoding='utf-8'))
        item=dict(directory=relative,command=['python',*command[1:]],returncode=result.returncode,tests=int(matches[-1]) if matches else None,
                  skipped=int(skipped[-1]) if skipped else 0,wall_seconds=time.perf_counter()-start,log=log.name,
                  raw_stdout_sha256=raw_hash,log_normalisation='CRLF to LF only, before committed log hash',log_sha256=hashlib.sha256(log.read_bytes()).hexdigest())
        record['directories'].append(item);print(json.dumps(item),flush=True)
        record['all_passed']=all(x['returncode']==0 for x in record['directories'])
        record['total_tests_reported']=sum(x['tests'] or 0 for x in record['directories'])
        record['total_skipped']=sum(x['skipped'] for x in record['directories'])
        (args.output/'receipt.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8',newline='\n')
    if not record['all_passed']:raise SystemExit(1)

if __name__=='__main__':main()
