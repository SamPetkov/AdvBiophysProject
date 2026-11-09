"""One bounded remote replay of the previously approved closed-domain model."""
from datetime import datetime,timezone
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import socket
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parents[2]


def main():
    out=ROOT/'remote_results';out.mkdir(exist_ok=False)
    manifest=json.loads((ROOT/'deployment_manifest.json').read_text())
    for name,sha in manifest['sha256'].items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=sha:raise ValueError('Uploaded bytes differ: '+name)
    record=dict(started_utc=datetime.now(timezone.utc).isoformat(),hostname=socket.gethostname(),platform=platform.platform(),python=sys.version,
                numpy=importlib.metadata.version('numpy'),git_source_commit=manifest['git_source_commit'],
                slurm={k:os.environ.get(k) for k in ['SLURM_JOB_ID','SLURM_JOB_NODELIST','SLURM_CPUS_PER_TASK']},commands=[])
    commands=[['-W','error::RuntimeWarning','-m','unittest','discover','-s','Supercoiling','-p','test_closed_domain.py','-v'],
              ['-W','error::RuntimeWarning','Supercoiling/run_closed_domain.py','--sample','--steps','2000','--vertices','96','--links','-2','2',
               '--proposal-angle','.25','--max-seconds','540','--output',str(out/'closed_domain')]]
    for i,cmd in enumerate(commands):
        start=time.perf_counter();log=out/f'command_{i+1}.txt'
        with log.open('w',encoding='utf-8') as f:r=subprocess.run([sys.executable,*cmd],cwd=ROOT,stdout=f,stderr=subprocess.STDOUT)
        record['commands'].append(dict(command=['python',*cmd],returncode=r.returncode,wall_seconds=time.perf_counter()-start,log=log.name))
        record['status']='running' if r.returncode==0 else 'failed'
        (out/'receipt.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
        if r.returncode:raise SystemExit(r.returncode)
    scientific=json.loads((out/'closed_domain/receipt.json').read_text())
    record['status']='completed_bounded_execution_not_equilibrium' if scientific['geometry']['all_passed'] and scientific['all_requested_pilots_completed'] else 'incomplete'
    record['source_level']='Existing achiral rod geometry/energy and short seeded execution; no biological or GapR fit'
    (out/'receipt.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(record,indent=2))

if __name__=='__main__':main()
